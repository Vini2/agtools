#!/usr/bin/env python3
"""Run the agtools CLI on MEGAHIT inputs and compare normalized GFA records.

Reference overlap is explicitly 119 bp (MEGAHIT k119 contig headers/exporter).
Graph identity is assessed after mapping input FASTA order to FASTG NODE order,
checking sequence SHA256 hashes, and canonicalizing reciprocal links. Duplicate
records are counted separately from unique biological links. Only exact record
sets are compared; no all-pairs sequence comparison is used.
"""
import argparse
import ctypes
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import time
import threading

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from agtools.core._io import open_text

_INVALID_DNA = re.compile("[^ACGTRYSWKMBDHVN]")


def _records(path):
    """Stream FASTA records, keeping only one full contig in memory."""
    name, chunks = None, []
    with open_text(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                fields = line[1:].split()
                if not fields:
                    raise ValueError("FASTA header has no identifier")
                name, chunks = fields[0], []
            else:
                if name is None:
                    raise ValueError("Expected a FASTA header before sequence")
                sequence = line.upper()
                if _INVALID_DNA.search(sequence):
                    raise ValueError(f"Invalid DNA sequence in contig {name}")
                chunks.append(sequence)
    if name is not None:
        yield name, "".join(chunks)


ENV = dict(os.environ, PYTHONPATH=str(ROOT / "src"), LC_ALL="C")
CLI = [sys.executable, "-c", "from agtools.cli import main; main()"]


class _MacUsage(ctypes.Structure):
    _fields_ = [("uuid", ctypes.c_char * 16)] + [
        (field, ctypes.c_uint64)
        for field in (
            "user",
            "system",
            "pkg_idle_wkups",
            "interrupt_wkups",
            "pageins",
            "wired_size",
            "resident_size",
            "phys_footprint",
            "start",
            "exit",
        )
    ]


def memory_usage(pid):
    usage = _MacUsage()
    lib = ctypes.CDLL("/usr/lib/libproc.dylib")
    if lib.proc_pid_rusage(pid, 0, ctypes.byref(usage)) == 0:
        return usage.resident_size, usage.phys_footprint
    return 0, 0


def run_cli(args, destination, limit_bytes=4000000000):
    started = time.monotonic()
    log = destination.with_suffix(destination.suffix + ".log")
    # macOS rejects resource limits in this sandbox; monitor resident memory.
    peak_rss = [0]
    peak_footprint = [0]
    exceeded = [False]
    finished = threading.Event()
    with log.open("w") as err, gzip.open(destination, "wb", compresslevel=1) as out:
        proc = subprocess.Popen(
            CLI + args + ["-o", "-"], env=ENV, stdout=subprocess.PIPE, stderr=err
        )

        def monitor():
            while not finished.wait(1):
                rss, footprint = memory_usage(proc.pid)
                peak_rss[0] = max(peak_rss[0], rss)
                peak_footprint[0] = max(peak_footprint[0], footprint)
                if max(rss, footprint) > limit_bytes:
                    exceeded[0] = True
                    proc.terminate()
                    return

        watcher = threading.Thread(target=monitor, daemon=True)
        watcher.start()
        try:
            shutil.copyfileobj(proc.stdout, out, length=1024 * 1024)
            proc.stdout.close()
            code = proc.wait()
        finally:
            finished.set()
            watcher.join()
    result = dict(
        exit_code=code,
        seconds=round(time.monotonic() - started, 2),
        log=str(log),
        peak_rss_gb=round(peak_rss[0] / 1024**3, 3),
        memory_limit_exceeded=exceeded[0],
        peak_footprint_gb=round(peak_footprint[0] / 1024**3, 3),
        peak_rss_bytes=peak_rss[0],
        peak_footprint_bytes=peak_footprint[0],
        memory_limit_bytes=limit_bytes,
    )
    if code:
        result["error_tail"] = log.read_text()[-2000:]
        destination.unlink(missing_ok=True)
    return result


def normalize(gfa, fasta_ids, prefix, reference=False, fasta_hashes=None):
    raw = Path(str(prefix) + ".raw.tsv")
    sorted_path = Path(str(prefix) + ".sorted.tsv")
    count = segments = bad_sequences = 0
    seen_ordinals = set()
    with gzip.open(gfa, "rt") as handle, raw.open("w") as edges:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if fields[0] == "S":
                segments += 1
                if reference:
                    number = int(re.match(r"NODE_(\d+)_", fields[1])[1]) - 1
                else:
                    number = fasta_ids[fields[1]]
                seen_ordinals.add(number)
                if hashlib.sha256(fields[2].encode()).digest() != fasta_hashes[number]:
                    bad_sequences += 1
            elif fields[0] == "L":
                count += 1
                if reference:
                    a = int(re.match(r"NODE_(\d+)_", fields[1])[1]) - 1
                    b = int(re.match(r"NODE_(\d+)_", fields[3])[1]) - 1
                else:
                    a, b = fasta_ids[fields[1]], fasta_ids[fields[3]]
                a = 2 * a + (fields[2] == "-")
                b = 2 * b + (fields[4] == "-")
                a, b = min((a, b), (b ^ 1, a ^ 1))
                edges.write(f"{a}\t{b}\t{fields[5]}\n")
    with sorted_path.open("wb") as output:
        subprocess.run(
            ["sort", "-u", "-T", str(prefix.parent), str(raw)],
            stdout=output,
            env=ENV,
            check=True,
        )
    raw.unlink()
    with sorted_path.open() as handle:
        unique = sum(1 for _ in handle)
    return sorted_path, dict(
        segments=segments,
        unique_segments=len(seen_ordinals),
        sequence_mismatches=bad_sequences,
        input_segments_missing=len(fasta_hashes) - len(seen_ordinals),
        link_records=count,
        unique_links=unique,
    )


def compare(reference, inferred):
    shared = missing = extra = 0
    missing_examples, extra_examples = [], []
    with reference.open() as left, inferred.open() as right:
        a, b = next(left, None), next(right, None)
        while a is not None or b is not None:
            if a is not None and a == b:
                shared += 1
                a, b = next(left, None), next(right, None)
            elif a is not None and (b is None or a < b):
                missing += 1
                if len(missing_examples) < 5:
                    missing_examples.append(a.strip())
                a = next(left, None)
            else:
                extra += 1
                if len(extra_examples) < 5:
                    extra_examples.append(b.strip())
                b = next(right, None)
    return dict(
        shared_links=shared,
        missing_links=missing,
        extra_links=extra,
        links_match=not (missing or extra),
        missing_examples=missing_examples,
        extra_examples=extra_examples,
    )


def topology(path):
    raw = path.with_suffix(".topology.raw")
    output = path.with_suffix(".topology.tsv")
    with path.open() as source, raw.open("w") as target:
        for line in source:
            target.write(line.rsplit("\t", 1)[0] + "\n")
    with output.open("wb") as target:
        subprocess.run(
            ["sort", "-u", "-T", str(path.parent), str(raw)],
            stdout=target,
            env=ENV,
            check=True,
        )
    raw.unlink()
    return output


def subset_test(fasta, reference, folder, limit=20000):
    subset = folder / "subset.20000.fa"
    ids, hashes = {}, []
    with subset.open("w") as handle:
        for name, sequence in _records(fasta):
            ids[name] = len(hashes)
            hashes.append(hashlib.sha256(sequence.encode()).digest())
            handle.write(f">{name}\n{sequence}\n")
            if len(hashes) == limit:
                break
    ref = folder / "subset.reference.gfa.gz"
    with (
        gzip.open(reference, "rt") as source,
        gzip.open(ref, "wt", compresslevel=1) as target,
    ):
        for line in source:
            fields = line.split("\t")
            if fields[0] == "H":
                target.write(line)
            elif (
                fields[0] == "S"
                and int(re.match(r"NODE_(\d+)_", fields[1])[1]) <= limit
            ):
                target.write(line)
            elif fields[0] == "L" and all(
                int(re.match(r"NODE_(\d+)_", fields[i])[1]) <= limit for i in (1, 3)
            ):
                target.write(line)
    dest = folder / "subset.inferred.unknown.gfa.gz"
    run = run_cli(["contigs2gfa", "-f", str(subset)], dest)
    run["scope"] = f"first {len(hashes)} contigs; reference induced subgraph"
    if run["exit_code"]:
        return run
    a, ref_counts = normalize(ref, ids, folder / "subset.reference", True, hashes)
    b, counts = normalize(dest, ids, folder / "subset.unknown", False, hashes)
    run.update(counts)
    run["reference"] = ref_counts
    run.update(compare(a, b))
    at, bt = topology(a), topology(b)
    top = compare(at, bt)
    run["topology_matches"] = top["links_match"]
    run["topology_shared"] = top["shared_links"]
    run["topology_missing"] = top["missing_links"]
    run["topology_extra"] = top["extra_links"]
    run["topology_extra_examples"] = top["extra_examples"]
    run["segments_match"] = (
        counts["sequence_mismatches"] == 0
        and counts["segments"] == ref_counts["segments"]
    )
    run["graph_matches"] = run["segments_match"] and run["links_match"]
    for path in (a, b, at, bt):
        path.unlink()
    return run


def export_csv(summary, destination):
    fields = [
        "sample",
        "contigs",
        "reference_unique_links",
        "overlap119_matches",
        "overlap119_missing_links",
        "overlap119_extra_links",
        "k119_matches",
        "k119_unique_links",
        "k119_topology_missing",
        "k119_topology_extra",
        "unknown_subset_contigs",
        "unknown_subset_reference_links",
        "unknown_subset_shared_links",
        "unknown_subset_missing_links",
        "unknown_subset_extra_links",
        "unknown_subset_topology_extra",
        "unknown_full_shared_links",
        "unknown_full_missing_links",
        "unknown_full_extra_links",
        "unknown_full_peak_rss_bytes",
        "unknown_full_peak_footprint_bytes",
        "known_k_peak_rss_bytes",
        "known_k_peak_footprint_bytes",
        "memory_limit_bytes",
        "unknown_full_status",
        "reference_gfa",
    ]
    with destination.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for sample, row in sorted(summary.items()):
            ref, fixed, known, subset = (
                row.get(key, {})
                for key in ("reference", "overlap119", "k119", "unknown_subset")
            )
            unknown = row.get("unknown")
            writer.writerow(
                {
                    "sample": sample,
                    "contigs": row.get("input_contigs"),
                    "reference_unique_links": ref.get("unique_links"),
                    "overlap119_matches": fixed.get("graph_matches"),
                    "overlap119_missing_links": fixed.get("missing_links"),
                    "overlap119_extra_links": fixed.get("extra_links"),
                    "k119_matches": known.get("graph_matches"),
                    "k119_unique_links": known.get("unique_links"),
                    "k119_topology_missing": known.get("topology_missing"),
                    "k119_topology_extra": known.get("topology_extra"),
                    "unknown_subset_contigs": subset.get("segments"),
                    "unknown_subset_reference_links": subset.get("reference", {}).get(
                        "unique_links"
                    ),
                    "unknown_subset_shared_links": subset.get("shared_links"),
                    "unknown_subset_missing_links": subset.get("missing_links"),
                    "unknown_subset_extra_links": subset.get("extra_links"),
                    "unknown_subset_topology_extra": subset.get("topology_extra"),
                    "unknown_full_shared_links": (unknown or {}).get("shared_links"),
                    "unknown_full_missing_links": (unknown or {}).get("missing_links"),
                    "unknown_full_extra_links": (unknown or {}).get("extra_links"),
                    "unknown_full_peak_rss_bytes": (unknown or {}).get(
                        "peak_rss_bytes"
                    ),
                    "unknown_full_peak_footprint_bytes": (unknown or {}).get(
                        "peak_footprint_bytes"
                    ),
                    "known_k_peak_rss_bytes": known.get("peak_rss_bytes"),
                    "known_k_peak_footprint_bytes": known.get("peak_footprint_bytes"),
                    "memory_limit_bytes": known.get("memory_limit_bytes"),
                    "unknown_full_status": (
                        "not run"
                        if unknown is None
                        else (
                            "stopped above recorded validation memory cap"
                            if unknown.get("memory_limit_exceeded")
                            else (
                                "completed"
                                if unknown.get("exit_code") == 0
                                else "failed"
                            )
                        )
                    ),
                    "reference_gfa": str(
                        destination.parent / sample / "reference.k119.gfa.gz"
                    ),
                }
            )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--sample", action="append")
    parser.add_argument("--skip-unknown", action="store_true")
    parser.add_argument("--summary-name", default="summary.json")
    args = parser.parse_args()
    base = ROOT / "profiling/data/MEGAHIT"
    results = base / "contigs2gfa_validation"
    results.mkdir(exist_ok=True)
    summary_path = results / args.summary_name
    summary = json.loads(summary_path.read_text()) if summary_path.exists() else {}
    for sample in sorted(base.glob("ERR*")):
        if not sample.is_dir() or (args.sample and sample.name not in args.sample):
            continue
        folder = results / sample.name
        folder.mkdir(exist_ok=True)
        row = summary.setdefault(sample.name, {})
        print(f"{sample.name}: reading FASTA identifiers/hashes", flush=True)
        fasta = sample / "final.contigs.fa"
        ids, hashes = {}, []
        for name, seq in _records(fasta):
            if not name.startswith("k119_"):
                raise ValueError(f"Unexpected assembly k: {name}")
            ids[name] = len(hashes)
            hashes.append(hashlib.sha256(seq.encode()).digest())
        row["input_contigs"] = len(hashes)
        ref = folder / "reference.k119.gfa.gz"
        if not ref.exists():
            print(f"{sample.name}: fastg2gfa", flush=True)
            row["reference_run"] = run_cli(
                ["fastg2gfa", "-g", str(sample / "final.graph.fastg"), "-k", "119"], ref
            )
            if row["reference_run"]["exit_code"]:
                summary_path.write_text(json.dumps(summary, indent=2))
                continue
        ref_edges, row["reference"] = normalize(
            ref, ids, folder / "reference", True, hashes
        )
        ref_topology = topology(ref_edges)
        summary_path.write_text(json.dumps(summary, indent=2))
        modes = [
            ("k119", ["-k", "119"]),
            ("overlap119", ["--min-overlap", "119", "--max-overlap", "119"]),
        ]
        if not args.skip_unknown:
            modes.insert(0, ("unknown", []))
        for mode, options in modes:
            if mode in row and (
                row[mode].get("exit_code") != 0 or "topology_matches" in row[mode]
            ):
                print(f"{sample.name}: {mode} already attempted", flush=True)
                continue
            print(f"{sample.name}: contigs2gfa {mode}", flush=True)
            dest = folder / f"inferred.{mode}.gfa.gz"
            run = run_cli(["contigs2gfa", "-f", str(fasta)] + options, dest)
            row[mode] = run
            if not run["exit_code"]:
                normalized, counts = normalize(dest, ids, folder / mode, False, hashes)
                run.update(counts)
                run.update(compare(ref_edges, normalized))
                inferred_topology = topology(normalized)
                top = compare(ref_topology, inferred_topology)
                run["topology_matches"] = top["links_match"]
                run["topology_shared"] = top["shared_links"]
                run["topology_missing"] = top["missing_links"]
                run["topology_extra"] = top["extra_links"]
                run["topology_extra_examples"] = top["extra_examples"]
                inferred_topology.unlink()
                run["segments_match"] = (
                    counts["sequence_mismatches"] == 0
                    and counts["input_segments_missing"] == 0
                    and counts["segments"] == row["reference"]["segments"]
                )
                run["graph_matches"] = run["segments_match"] and run["links_match"]
                print(sample.name, mode, json.dumps(run), flush=True)
                normalized.unlink()
                # Keep the reference and unknown-k graph; fixed controls are reproducible
                # from the CLI arguments and summary, without retaining extra sequence copies.
                if mode != "unknown" or sample.name not in {"ERR2752143", "ERR2752163"}:
                    dest.unlink()
            else:
                print(sample.name, mode, "FAILED", run["error_tail"][-300:], flush=True)
            summary_path.write_text(json.dumps(summary, indent=2))
        if "unknown_subset" not in row:
            print(
                f"{sample.name}: testing unknown k on a 20000-contig induced subgraph",
                flush=True,
            )
            row["unknown_subset"] = subset_test(fasta, ref, folder)
            summary_path.write_text(json.dumps(summary, indent=2))
            print(
                sample.name,
                "unknown_subset",
                json.dumps(row["unknown_subset"]),
                flush=True,
            )
        ref_edges.unlink()
        ref_topology.unlink()
        del ids, hashes
        print(f"{sample.name}: complete", flush=True)

    export_csv(summary, summary_path.with_suffix(".csv"))


if __name__ == "__main__":
    main()
