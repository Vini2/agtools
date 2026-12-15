"""Infer exact terminal overlaps without splitting contigs or an all-pairs search."""

import mmap
import os
import re
import shutil
import sqlite3
from array import array
from contextlib import closing
from pathlib import Path
from tempfile import TemporaryDirectory, TemporaryFile

import numpy as np
import pandas as pd

from agtools import __version__
from agtools.commands._output import open_output_file
from agtools.core._io import open_text
from agtools.log_config import logger

__author__ = "Vijini Mallawaarachchi"
__copyright__ = "Copyright 2025, agtools Project"
__credits__ = ["Vijini Mallawaarachchi"]
__license__ = "MIT"
__version__ = __version__
__maintainer__ = "Vijini Mallawaarachchi"
__email__ = "viji.mallawaarachchi@gmail.com"
__status__ = "Production"


_INVALID_DNA = re.compile("[^ACGTRYSWKMBDHVN]")


# The parser below bounds reads even for a FASTA with one enormous sequence line.
_READ_CHUNK = 64 * 1024
_HASH_CHUNK = 65536
_HASH_BASE = 1000003
_MASK64 = (1 << 64) - 1
_INDEX_TARGETS = 1000000
# Conservative allowance for all per-contig numeric scratch arrays, not sequence
# length. Refuse before allocating an oversized join rather than exceed 4 GB.
_METADATA_ALLOWANCE = 3000000000
_BYTES_COMPLEMENT = bytes.maketrans(b"ACGT", b"TGCA")
_AMBIGUOUS = re.compile(b"[^ACGT]")
_CODES = np.zeros(256, dtype=np.uint64)
for _code, _base in enumerate(b"ACGT", 1):
    _CODES[_base] = _code


class _DiskBytes:
    """Small random reads without mapping the entire endpoint/name files."""

    def __init__(self, handle):
        self.fd = handle.fileno()
        self.handle = handle

    def __getitem__(self, region):
        if hasattr(os, "pread"):
            return os.pread(self.fd, region.stop - region.start, region.start)
        self.handle.seek(region.start)
        return self.handle.read(region.stop - region.start)


def _end_codes(handle, begin, stop, maximum, overlap):
    """Map a bounded row window, close it, and return copied numeric codes."""
    offset = begin * 2 * maximum
    aligned = offset - offset % mmap.ALLOCATIONGRANULARITY
    skip = offset - aligned
    size = (stop - begin) * 2 * maximum
    with mmap.mmap(
        handle.fileno(), skip + size, access=mmap.ACCESS_READ, offset=aligned
    ) as window:
        rows = np.frombuffer(window, dtype=np.uint8, count=size, offset=skip).reshape(
            stop - begin, 2, maximum
        )
        try:
            return (
                _CODES[rows[:, 0, overlap - 1]],
                _CODES[rows[:, 1, maximum - overlap]],
            )
        finally:
            del rows


def _spool_ends(fasta_path, maximum, segments, ends, names, database):
    offsets = array("Q", [0])
    prefix_valid, suffix_valid = array("I"), array("I")
    database.execute("PRAGMA journal_mode=OFF")
    database.execute("PRAGMA synchronous=OFF")
    database.execute("PRAGMA cache_size=-8192")
    database.execute("PRAGMA temp_store=FILE")
    database.execute("CREATE TABLE names (name TEXT PRIMARY KEY) WITHOUT ROWID")
    name, prefix, suffix, length = None, b"", b"", 0

    def finish():
        if not length:
            raise ValueError(f"Empty sequence for contig {name}")
        cap = min(maximum, length - 1)
        left, right = prefix[:cap], suffix[-cap:] if cap else b""
        ends.write(left.ljust(maximum, b"\0"))
        ends.write(right.rjust(maximum, b"\0"))
        match = _AMBIGUOUS.search(left)
        prefix_valid.append(match.start() if match else cap)
        match = _AMBIGUOUS.search(right[::-1])
        suffix_valid.append(match.start() if match else cap)
        segments.write("\n")

    with open_text(fasta_path) as handle:
        line_start = True
        for part in iter(lambda: handle.readline(_READ_CHUNK), ""):
            if line_start and part.startswith(">"):
                if name is not None:
                    finish()
                header = part
                while not header.endswith("\n"):
                    continuation = handle.readline(_READ_CHUNK)
                    if not continuation:
                        break
                    header += continuation
                    if len(header) > 1024 * 1024:
                        raise ValueError("FASTA header exceeds 1 MiB")
                fields = header[1:].split()
                if not fields:
                    raise ValueError("FASTA header has no identifier")
                name = fields[0]
                if name[0] in "*=" or any(not 33 <= ord(c) <= 126 for c in name):
                    raise ValueError(f"Invalid GFA segment identifier: {name}")
                try:
                    database.execute("INSERT INTO names VALUES (?)", (name,))
                except sqlite3.IntegrityError as exc:
                    raise ValueError(f"Duplicate FASTA identifier: {name}") from exc
                names.write(name.encode("ascii"))
                offsets.append(names.tell())
                if (len(offsets) - 1) * 512 > _METADATA_ALLOWANCE:
                    raise ValueError("Contig metadata exceeds the 4 GB memory budget")
                segments.write(f"S\t{name}\t")
                prefix, suffix, length = b"", b"", 0
                line_start = True
                continue
            line_start = part.endswith("\n")
            sequence = part.strip().upper()
            if not sequence:
                continue
            if name is None:
                raise ValueError("Expected a FASTA header before sequence")
            if _INVALID_DNA.search(sequence):
                raise ValueError(f"Invalid DNA sequence in contig {name}")
            segments.write(sequence)
            chunk = sequence.encode("ascii")
            prefix += chunk[: max(0, maximum - len(prefix))]
            suffix = (suffix + chunk)[-maximum:]
            length += len(chunk)
    if name is None:
        raise ValueError("FASTA contains no contigs")
    finish()
    return offsets, prefix_valid, suffix_valid


def _candidate_pairs(
    prefix_hash, suffix_hash, prefix_valid, suffix_valid, overlap, resolved=None
):
    """Join one length at a time, partitioning fingerprints to bound the index.

    Hashes select candidates only. Every emitted link is subsequently checked
    against its complete terminal sequence, so collisions cannot create links.
    Posting lists are numeric arrays, never a materialized Cartesian product.
    """
    size = len(prefix_hash)
    partitions = 1
    while size > partitions * _INDEX_TARGETS:
        partitions *= 2
    shift = 64 - (partitions.bit_length() - 1)

    def partition_ids(hashes, valid, skip_resolved=False):
        eligible = valid >= overlap
        if skip_resolved and resolved is not None:
            eligible &= ~resolved
        identifiers = np.flatnonzero(eligible)
        if partitions == 1:
            return identifiers, np.array([0, len(identifiers)], dtype=np.intp)
        buckets = (hashes[identifiers] >> shift).astype(np.uint32)
        counts = np.bincount(buckets, minlength=partitions)
        order = np.argsort(buckets, kind="stable")
        identifiers = identifiers[order]
        return identifiers, np.concatenate(([0], np.cumsum(counts)))

    target_ids, target_starts = partition_ids(prefix_hash, prefix_valid)
    source_ids, source_starts = partition_ids(suffix_hash, suffix_valid, True)
    for bucket in range(partitions):
        targets = target_ids[target_starts[bucket] : target_starts[bucket + 1]]
        sources = source_ids[source_starts[bucket] : source_starts[bucket + 1]]
        if not len(targets) or not len(sources):
            continue
        codes, unique = pd.factorize(prefix_hash[targets], sort=False)
        counts = np.bincount(codes)
        # Any member is sufficient for a singleton; repeated members are handled
        # by a separately grouped, compact posting array below.
        representative = np.empty(len(unique), dtype=np.intp)
        representative[codes] = np.arange(len(targets))
        repeated = np.flatnonzero(counts[codes] > 1)
        repeated = repeated[np.argsort(codes[repeated], kind="stable")]
        repeated_counts = np.where(counts > 1, counts, 0)
        starts = np.cumsum(repeated_counts) - repeated_counts
        lookup = pd.Index(unique).get_indexer(suffix_hash[sources])
        for position in np.flatnonzero(lookup >= 0):
            source = int(sources[position])
            if resolved is not None and resolved[source]:
                continue
            code = lookup[position]
            if counts[code] == 1:
                yield source, int(targets[representative[code]])
            else:
                for member in repeated[starts[code] : starts[code] + counts[code]]:
                    if resolved is not None and resolved[source]:
                        break
                    yield source, int(targets[member])


def _terminal(mapping, identifier, maximum, overlap, prefix):
    offset = (identifier // 2) * 2 * maximum
    reverse = bool(identifier & 1)
    if prefix != reverse:
        result = mapping[offset : offset + overlap]
    else:
        offset += 2 * maximum
        result = mapping[offset - overlap : offset]
    return result.translate(_BYTES_COMPLEMENT)[::-1] if reverse else result


class _EndpointHashes:
    """Move rolling endpoint fingerprints forward or backward in length."""

    def __init__(self, ends_file, prefix_valid, suffix_valid, maximum):
        self.ends_file = ends_file
        self.maximum = maximum
        self.count = len(prefix_valid)
        left = np.frombuffer(prefix_valid, dtype=np.uint32)
        right = np.frombuffer(suffix_valid, dtype=np.uint32)
        self.pvalid = np.empty(2 * self.count, dtype=np.uint32)
        self.svalid = np.empty(2 * self.count, dtype=np.uint32)
        self.pvalid[::2], self.pvalid[1::2] = left, right
        self.svalid[::2], self.svalid[1::2] = right, left
        self.phash = np.zeros(2 * self.count, dtype=np.uint64)
        self.shash = np.zeros(2 * self.count, dtype=np.uint64)
        self.length = 0
        self.power = 1
        self.inverse = pow(_HASH_BASE, -1, 1 << 64)
        self.chunk_size = max(1, min(_HASH_CHUNK, (64 * 1024 * 1024) // (2 * maximum)))

    def move_to(self, length):
        while self.length != length:
            growing = self.length < length
            overlap = self.length + 1 if growing else self.length
            if not growing:
                self.power = self.power * self.inverse & _MASK64
            for begin in range(0, self.count, self.chunk_size):
                stop = min(self.count, begin + self.chunk_size)
                left, right = _end_codes(
                    self.ends_file, begin, stop, self.maximum, overlap
                )
                fwd = slice(2 * begin, 2 * stop, 2)
                rev = slice(2 * begin + 1, 2 * stop, 2)
                if growing:
                    self.phash[fwd] = self.phash[fwd] * _HASH_BASE + left
                    self.phash[rev] = self.phash[rev] * _HASH_BASE + (5 - right)
                    self.shash[fwd] += right * np.uint64(self.power)
                    self.shash[rev] += (5 - left) * np.uint64(self.power)
                else:
                    inverse = np.uint64(self.inverse)
                    self.phash[fwd] = (self.phash[fwd] - left) * inverse
                    self.phash[rev] = (self.phash[rev] - (5 - right)) * inverse
                    self.shash[fwd] -= right * np.uint64(self.power)
                    self.shash[rev] -= (5 - left) * np.uint64(self.power)
            if growing:
                self.power = self.power * _HASH_BASE & _MASK64
                self.length += 1
            else:
                self.length -= 1

    def candidates(self, resolved=None):
        return _candidate_pairs(
            self.phash, self.shash, self.pvalid, self.svalid, self.length, resolved
        )


def _select_overlap(hashes, minimum, maximum):
    """Choose each end's longest odd overlap, then its mode with longer ties.

    Each oriented contig end votes once. Repeated matching partners cannot
    inflate its vote. Descending search resolves an end after its first exact
    match, avoiding enumeration of its shorter overlaps during selection.
    """
    ends = _DiskBytes(hashes.ends_file)
    minimum |= 1
    resolved = np.zeros(2 * hashes.count, dtype=np.bool_)
    remaining = int(np.count_nonzero(hashes.svalid >= minimum))
    if not remaining:
        return None
    # Lengths above every valid terminal run cannot have any matches.
    maximum = min(maximum, int(hashes.svalid.max()))
    if maximum % 2 == 0:
        maximum -= 1
    if maximum < minimum:
        return None
    hashes.move_to(maximum)
    selected, best_support, selected_hashes = None, 0, None
    for overlap in range(maximum, minimum - 1, -2):
        hashes.move_to(overlap)
        support = 0
        for source, target in hashes.candidates(resolved):
            if _terminal(ends, source, hashes.maximum, overlap, False) != _terminal(
                ends, target, hashes.maximum, overlap, True
            ):
                continue
            resolved[source] = True
            support += 1
            other_end = target ^ 1
            if not resolved[other_end]:
                resolved[other_end] = True
                support += 1
        remaining -= support
        if support > best_support:
            selected, best_support = overlap, support
            selected_hashes = (hashes.phash.copy(), hashes.shash.copy())
        # All remaining ends together cannot beat the current best. A tied
        # shorter length would lose the deterministic longer-length tie break.
        if selected is not None and remaining <= best_support:
            break
    if selected is not None:
        hashes.phash, hashes.shash = selected_hashes
        hashes.length = selected
        hashes.power = pow(_HASH_BASE, selected, 1 << 64)
        logger.info(
            f"Selected terminal overlap length {selected} bp "
            f"(longest exact overlap supported by {best_support} distinct contig ends)"
        )
    return selected


def _write_links(hashes, names_file, offsets, handle):
    ends, names = _DiskBytes(hashes.ends_file), _DiskBytes(names_file)
    overlap = hashes.length
    for source, target in hashes.candidates():
        if (source, target) > (target ^ 1, source ^ 1):
            continue
        if _terminal(ends, source, hashes.maximum, overlap, False) != _terminal(
            ends, target, hashes.maximum, overlap, True
        ):
            continue
        a, b = source // 2, target // 2
        from_name = names[offsets[a] : offsets[a + 1]].decode("ascii")
        to_name = names[offsets[b] : offsets[b + 1]].decode("ascii")
        handle.write(
            f"L\t{from_name}\t{'+-'[source & 1]}\t"
            f"{to_name}\t{'+-'[target & 1]}\t{overlap}M\n"
        )


def contigs2gfa(fasta_path, output_path, ksize=None, min_overlap=21, max_overlap=255):
    """Write exact proper terminal overlaps; known k means exactly k bases.

    Only max_overlap bases from each end are indexed. Full sequences and end
    strings are spooled to disk, not retained in RAM. One length and one hash
    partition are joined at a time; candidates are verified with exact ends.
    Unknown k selects one global odd length from longest-overlap end support,
    then emits only exact links of that selected length.
    """
    if ksize is not None:
        if not isinstance(ksize, int) or ksize < 1:
            raise ValueError("ksize must be an integer >= 1")
        min_overlap = max_overlap = ksize
    if not (isinstance(min_overlap, int) and isinstance(max_overlap, int)):
        raise ValueError("Overlap bounds must be integers")
    if min_overlap < 1 or max_overlap < min_overlap:
        raise ValueError("Require 1 <= min_overlap <= max_overlap")
    if max_overlap > 1024 * 1024:
        raise ValueError(
            "Maximum overlap exceeds the bounded endpoint buffer limit (1 MiB)"
        )
    with TemporaryDirectory(prefix="agtools-ends-") as temporary:
        with (
            TemporaryFile(mode="w+t") as segments,
            TemporaryFile() as ends,
            TemporaryFile() as names,
            closing(sqlite3.connect(str(Path(temporary) / "names.sqlite"))) as database,
        ):
            offsets, left, right = _spool_ends(
                fasta_path, max_overlap, segments, ends, names, database
            )
            ends.flush()
            names.flush()
            hashes = _EndpointHashes(ends, left, right, max_overlap)
            if ksize is not None:
                hashes.move_to(min_overlap)
                selected = min_overlap
            else:
                selected = _select_overlap(hashes, min_overlap, max_overlap)
                if selected is None:
                    logger.warning(
                        f"No supported terminal overlap length in "
                        f"{min_overlap}–{max_overlap} bp; writing isolated segments"
                    )
            with open_output_file(output_path) as (output_file, handle):
                handle.write("H\tVN:Z:1.0\tCO:Z:Inferred exact contig overlaps\n")
                segments.seek(0)
                shutil.copyfileobj(segments, handle, length=_READ_CHUNK)
                if selected is not None:
                    _write_links(hashes, names, offsets, handle)
    return output_file
