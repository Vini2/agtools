#!/usr/bin/env python3
"""Lightweight nucleotide sequence operations.

Sequences are handled throughout ``agtools`` as plain :class:`str` objects;
these helpers work directly on them.
"""

import re

__all__ = [
    "complement",
    "reverse_complement",
    "gc_count",
    "gc_content",
    "orient",
    "canonical",
    "clean",
    "wrap",
    "ambiguity_fraction",
]

# Full IUPAC nucleotide complement table, preserving case and passing any
# other character (e.g. gap characters) through unchanged.
_COMPLEMENT = str.maketrans(
    "ACGTUMRWSYKVHDBNacgtumrwsykvhdbn",
    "TGCAAKYWSRMBDHVNtgcaakywsrmbdhvn",
)


def complement(sequence: str) -> str:
    """
    Return the complement of a nucleotide sequence.

    Parameters
    ----------
    sequence : str
        Nucleotide sequence. IUPAC ambiguity codes are supported and case is
        preserved; unrecognised characters pass through unchanged.

    Returns
    -------
    str
        The complement of the input sequence.

    Examples
    --------
    >>> complement("ATGC")
    'TACG'
    """
    return str(sequence).translate(_COMPLEMENT)


def reverse_complement(sequence: str) -> str:
    """
    Return the reverse complement of a nucleotide sequence.

    Parameters
    ----------
    sequence : str
        Nucleotide sequence. IUPAC ambiguity codes are supported and case is
        preserved; unrecognised characters pass through unchanged.

    Returns
    -------
    str
        The reverse complement of the input sequence.

    Examples
    --------
    >>> reverse_complement("ATGC")
    'GCAT'
    """
    return str(sequence).translate(_COMPLEMENT)[::-1]


# G and C in both cases, plus ``S`` (IUPAC "strong", i.e. G or C). Counted with
# ``str.count`` per character rather than upper-casing first, so no copy of the
# sequence is allocated.
_GC_BASES = ("G", "C", "S", "g", "c", "s")


def gc_count(sequence: str) -> int:
    """
    Count the G and C bases in a nucleotide sequence.

    Counting is case-insensitive, so soft-masked sequences are counted the same
    as unmasked ones. The IUPAC code ``S`` (G or C) is counted as a GC base; all
    other ambiguity codes and any unrecognised characters are not counted.

    Parameters
    ----------
    sequence : str
        Nucleotide sequence.

    Returns
    -------
    int
        Number of G, C and S characters in the sequence.

    Examples
    --------
    >>> gc_count("ATGC")
    2
    >>> gc_count("atgc")
    2
    """
    sequence = str(sequence)
    return sum(sequence.count(base) for base in _GC_BASES)


def gc_content(sequence: str) -> float:
    """
    Calculate the GC content of a nucleotide sequence.

    The denominator is the full length of the sequence, so gap characters and
    ambiguity codes such as ``N`` count towards the total but not towards the
    GC count. An empty sequence has a GC content of ``0.0``.

    Parameters
    ----------
    sequence : str
        Nucleotide sequence.

    Returns
    -------
    float
        GC content as a fraction between 0 and 1.

    Examples
    --------
    >>> gc_content("ATGC")
    0.5
    >>> gc_content("")
    0.0
    """
    sequence = str(sequence)

    if not sequence:
        return 0.0

    return gc_count(sequence) / len(sequence)


# A GFA segment with no sequence carries ``*`` in the sequence field.
_PLACEHOLDERS = ("", "*")

# Matches any ambiguous character, i.e. anything other than A, C, G or T.
# Used by ``clean`` and ``ambiguity_fraction``.
_NON_ACGT = re.compile("[^ACGT]")

# Default FASTA output line width.
DEFAULT_LINE_WIDTH = 60


def orient(sequence: str, orientation: str) -> str:
    """
    Return a sequence in the given orientation.

    A ``+`` traversal returns the sequence unchanged and a ``-`` traversal
    returns its reverse complement. A GFA segment with no stored sequence
    carries ``*`` in the sequence field; that placeholder, and an empty
    string, are returned unchanged in either orientation, since there is
    nothing to reverse complement.

    Parameters
    ----------
    sequence : str
        Nucleotide sequence, or a GFA placeholder.
    orientation : str
        Orientation symbol, either ``+`` or ``-``.

    Returns
    -------
    str
        The sequence in the requested orientation.

    Raises
    ------
    ValueError
        If the orientation is not ``+`` or ``-``.

    Examples
    --------
    >>> orient("ATGC", "+")
    'ATGC'
    >>> orient("ATGC", "-")
    'GCAT'
    """
    if orientation not in ("+", "-"):
        raise ValueError(f"Orientation must be '+' or '-', got {orientation!r}")

    sequence = str(sequence)

    if orientation == "+" or sequence in _PLACEHOLDERS:
        return sequence

    return reverse_complement(sequence)


def canonical(sequence: str) -> str:
    """
    Return the canonical orientation of a sequence.

    The canonical form is whichever of the sequence and its reverse complement
    sorts first, giving an orientation-independent key for comparing or
    deduplicating sequences. The comparison ignores case, so a soft-masked
    sequence and its unmasked equivalent choose the same orientation, but the
    returned sequence keeps its original case.

    Parameters
    ----------
    sequence : str
        Nucleotide sequence.

    Returns
    -------
    str
        The sequence or its reverse complement, whichever sorts first.

    Examples
    --------
    >>> canonical("TTTT")
    'AAAA'
    >>> canonical("AAAA")
    'AAAA'
    """
    sequence = str(sequence)
    reverse = reverse_complement(sequence)

    return sequence if sequence.upper() <= reverse.upper() else reverse


def clean(sequence: str, placeholder: str = "N") -> str:
    """
    Upper-case a sequence and replace every ambiguous character.

    Any character that is not ``A``, ``C``, ``G`` or ``T`` is replaced by
    ``placeholder``. The default masks ambiguity codes and gaps to ``N``, which
    preserves the length of the sequence. Passing an empty placeholder deletes
    them instead, which **shortens** the sequence and breaks any coordinates
    derived from it, such as a GFA ``LN:i:`` tag or a link overlap.

    Parameters
    ----------
    sequence : str
        Nucleotide sequence.
    placeholder : str, optional
        Replacement for each non-ACGT character. Must be a single character,
        or the empty string to delete them. Defaults to ``"N"``.

    Returns
    -------
    str
        The upper-cased, masked sequence.

    Raises
    ------
    ValueError
        If the placeholder is longer than one character.

    Examples
    --------
    >>> clean("atgcn-")
    'ATGCNN'
    >>> clean("atgcn-", placeholder="")
    'ATGC'
    """
    if len(placeholder) > 1:
        raise ValueError(
            f"Placeholder must be a single character or empty, got {placeholder!r}"
        )

    return _NON_ACGT.sub(placeholder, str(sequence).upper())


def ambiguity_fraction(sequence: str) -> float:
    """
    Calculate the fraction of a sequence that is ambiguous.

    A character counts as ambiguous when it is anything other than ``A``,
    ``C``, ``G`` or ``T``, which covers ``N``, the other IUPAC codes and gap
    characters. Counting is case-insensitive. An empty sequence has a fraction
    of ``0.0``.

    Parameters
    ----------
    sequence : str
        Nucleotide sequence.

    Returns
    -------
    float
        Fraction of ambiguous characters, between 0 and 1.

    Examples
    --------
    >>> ambiguity_fraction("ATGC")
    0.0
    >>> ambiguity_fraction("ATNN")
    0.5
    """
    sequence = str(sequence)

    if not sequence:
        return 0.0

    return len(_NON_ACGT.findall(sequence.upper())) / len(sequence)


def wrap(sequence: str, width: int = DEFAULT_LINE_WIDTH) -> str:
    """
    Wrap a sequence into fixed-width lines for FASTA output.

    Parameters
    ----------
    sequence : str
        Nucleotide sequence.
    width : int, optional
        Line width. Defaults to :data:`DEFAULT_LINE_WIDTH`.

    Returns
    -------
    str
        The sequence split into lines of at most ``width`` characters, joined
        by newlines and with no trailing newline. An empty sequence returns an
        empty string.

    Raises
    ------
    ValueError
        If the width is not positive.

    Examples
    --------
    >>> wrap("ATGCATGC", width=4)
    'ATGC\\nATGC'
    """
    if width <= 0:
        raise ValueError(f"Line width must be positive, got {width}")

    sequence = str(sequence)

    return "\n".join(
        sequence[start : start + width] for start in range(0, len(sequence), width)
    )
