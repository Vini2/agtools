#!/usr/bin/env python3

from collections.abc import Iterable, Iterator
from pathlib import Path

from rsbio_seq import Sequence

from agtools import __version__
from agtools.commands._format_checks import validate_gfa_input
from agtools.commands._output import open_output_file
from agtools.core._io import open_text
from agtools.core.seqops import clean, wrap

__author__ = "Vijini Mallawaarachchi"
__copyright__ = "Copyright 2025, agtools Project"
__credits__ = ["Vijini Mallawaarachchi"]
__license__ = "MIT"
__version__ = __version__
__maintainer__ = "Vijini Mallawaarachchi"
__email__ = "viji.mallawaarachchi@gmail.com"
__status__ = "Production"

LINE_WIDTH = 60


def _get_segment_sequences(gfa_file: str) -> Iterator[Sequence]:
    """
    Extract segment sequences from a GFA (Graphical Fragment Assembly) file.

    This function reads the GFA file and extracts lines starting with 'S'
    (which represent segments), cleaning the sequence strings to include only
    valid nucleotide characters (G, A, T, C). Each ``rsbio_seq.Sequence``
    is yielded as it is read, without retaining earlier segments. The GFA
    file may be plain text or gzip-compressed.

    Parameters
    ----------
    gfa_file : str
        Path to the input GFA file.

    Yields
    -------
    rsbio_seq.Sequence
        A segment with its cleaned sequence.
    """

    with open_text(gfa_file, "rt", buffering=1024 * 1024) as file:
        for line in file:
            if line.startswith("S"):
                strings = line.split("\t")

                yield Sequence(
                    str(strings[1]),
                    "",
                    clean(strings[2].strip(), placeholder=""),
                )


def _write_segment_sequences(sequences: Iterable[Sequence], output_path: str) -> str:
    """
    Write segment sequences to a FASTA file.

    This function saves an iterable of ``rsbio_seq.Sequence`` objects to a FASTA
    file at the specified output path. Sequences are wrapped at
    ``LINE_WIDTH`` characters.

    Parameters
    ----------
    sequences : iterable of rsbio_seq.Sequence
        Sequence objects to consume one at a time and write to the FASTA file.
    output_path : str
        Path where the FASTA file will be saved, or `-` for stdout.

    Returns
    -------
    str
        Path to the output FASTA file.
    """
    with open_output_file(output_path) as (output_file, output_handle):
        for record in sequences:
            output_handle.write(f">{record.id}\n")
            sequence = record.seq
            if sequence:
                output_handle.write(f"{wrap(sequence, LINE_WIDTH)}\n")

    return output_file


def gfa2fasta(gfa_file: str, output_path: str) -> str:
    """
    Convert a GFA file to a FASTA file containing segment sequences.

    This function reads a GFA file, extracts the segment sequences, and writes
    them to a FASTA file at the specified output path.

    Parameters
    ----------
    gfa_file : str
        Path to the input GFA file. May be plain text or gzip-compressed.
    output_path : str
        Path where the output FASTA file should be saved.

    Returns
    -------
    str
        Path to the generated FASTA file.
    """
    validate_gfa_input(gfa_file, "gfa2fasta")
    segment_sequences = _get_segment_sequences(gfa_file)
    # Preserve in-place conversion, including aliases through links: opening
    # the output would otherwise truncate the input before the first yield.
    target = Path(output_path).expanduser()
    if output_path != "-" and target.exists() and target.samefile(gfa_file):
        segment_sequences = list(segment_sequences)
    output_file = _write_segment_sequences(segment_sequences, output_path)

    return output_file
