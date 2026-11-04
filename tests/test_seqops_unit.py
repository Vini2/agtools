#!/usr/bin/env python3

import pytest

from agtools.core.seqops import (
    ambiguity_fraction,
    canonical,
    clean,
    complement,
    gc_content,
    gc_count,
    orient,
    reverse_complement,
    wrap,
)


def test_complement_handles_case_and_ambiguity_codes():
    assert complement("ATGC") == "TACG"
    assert complement("atgc") == "tacg"
    assert complement("RYKMSWN") == "YRMKSWN"


def test_reverse_complement_matches_expected():
    assert reverse_complement("ATGC") == "GCAT"
    assert reverse_complement("AAAACCCGGT") == "ACCGGGTTTT"
    assert reverse_complement("") == ""


def test_reverse_complement_is_an_involution():
    sequence = "ACGTTGCANNRY"
    assert reverse_complement(reverse_complement(sequence)) == sequence


def test_unknown_characters_pass_through():
    assert reverse_complement("AT-GC") == "GC-AT"


def test_gc_count_counts_g_and_c():
    assert gc_count("ATGC") == 2
    assert gc_count("GGCC") == 4
    assert gc_count("ATAT") == 0
    assert gc_count("") == 0


def test_gc_count_is_case_insensitive():
    assert gc_count("atgc") == 2
    assert gc_count("AtGc") == 2
    assert gc_count("atgc") == gc_count("ATGC")


def test_gc_count_counts_strong_ambiguity_code():
    assert gc_count("SS") == 2
    assert gc_count("ss") == 2


def test_gc_count_ignores_other_ambiguity_codes_and_gaps():
    assert gc_count("NNNN") == 0
    assert gc_count("RYKMWN") == 0
    assert gc_count("--GC--") == 2


def test_gc_content_is_a_fraction_of_full_length():
    assert gc_content("ATGC") == 0.5
    assert gc_content("GGGG") == 1.0
    assert gc_content("AATT") == 0.0


def test_gc_content_counts_ambiguity_codes_in_the_denominator():
    # N is not a GC base but still contributes to the sequence length.
    assert gc_content("GCNN") == 0.5


def test_gc_content_of_empty_sequence_is_zero():
    assert gc_content("") == 0.0


def test_orient_returns_sequence_unchanged_on_forward_strand():
    assert orient("ATGC", "+") == "ATGC"


def test_orient_reverse_complements_on_reverse_strand():
    assert orient("ATGC", "-") == "GCAT"
    assert orient("atgc", "-") == "gcat"


def test_orient_leaves_placeholders_alone():
    assert orient("*", "-") == "*"
    assert orient("*", "+") == "*"
    assert orient("", "-") == ""


def test_orient_rejects_an_unknown_orientation():
    with pytest.raises(ValueError, match="must be"):
        orient("ATGC", "?")

    with pytest.raises(ValueError, match="must be"):
        orient("ATGC", "")


def test_orient_round_trips():
    assert orient(orient("ATGCNNRY", "-"), "-") == "ATGCNNRY"


def test_canonical_picks_the_lexicographically_smaller_strand():
    assert canonical("TTTT") == "AAAA"
    assert canonical("AAAA") == "AAAA"


def test_canonical_agrees_for_both_strands():
    sequence = "ATGCCGTA"
    assert canonical(sequence) == canonical(reverse_complement(sequence))


def test_canonical_ignores_case_when_choosing_but_keeps_it():
    # Lowercase sorts after uppercase in ASCII, so a naive comparison would
    # pick a different strand for a soft-masked sequence.
    assert canonical("tttt") == "aaaa"
    assert canonical("TTTT").upper() == canonical("tttt").upper()


def test_canonical_of_a_palindrome_is_itself():
    assert canonical("ATGCAT") == "ATGCAT"


def test_clean_masks_ambiguity_to_n_by_default():
    assert clean("atgcn-") == "ATGCNN"
    assert clean("ATGC") == "ATGC"


def test_clean_preserves_length_when_masking():
    sequence = "atgcnRY-*x"
    assert len(clean(sequence)) == len(sequence)


def test_clean_with_an_empty_placeholder_deletes_instead():
    assert clean("atgcn-", placeholder="") == "ATGC"
    assert clean("atgcnN-*x", placeholder="") == "ATGC"


def test_clean_accepts_a_custom_placeholder():
    assert clean("atgcn", placeholder="X") == "ATGCX"


def test_clean_rejects_a_multi_character_placeholder():
    with pytest.raises(ValueError, match="single character"):
        clean("ATGC", placeholder="NN")


def test_ambiguity_fraction_counts_non_acgt_characters():
    assert ambiguity_fraction("ATGC") == 0.0
    assert ambiguity_fraction("ATNN") == 0.5
    assert ambiguity_fraction("NNNN") == 1.0


def test_ambiguity_fraction_is_case_insensitive():
    assert ambiguity_fraction("atgc") == 0.0
    assert ambiguity_fraction("atnn") == 0.5


def test_ambiguity_fraction_counts_gaps_and_iupac_codes():
    assert ambiguity_fraction("AT-C") == 0.25
    assert ambiguity_fraction("ATRY") == 0.5


def test_ambiguity_fraction_of_empty_sequence_is_zero():
    assert ambiguity_fraction("") == 0.0


def test_wrap_splits_into_fixed_width_lines():
    assert wrap("ATGCATGC", width=4) == "ATGC\nATGC"
    assert wrap("ATGCA", width=4) == "ATGC\nA"


def test_wrap_defaults_to_sixty_characters():
    sequence = "A" * 150
    lines = wrap(sequence).split("\n")
    assert [len(line) for line in lines] == [60, 60, 30]


def test_wrap_leaves_short_sequences_on_one_line():
    assert wrap("ATGC", width=60) == "ATGC"
    assert "\n" not in wrap("ATGC")


def test_wrap_adds_no_trailing_newline():
    assert not wrap("ATGCATGC", width=4).endswith("\n")


def test_wrap_of_empty_sequence_is_empty():
    assert wrap("") == ""


def test_wrap_rejects_a_non_positive_width():
    with pytest.raises(ValueError, match="positive"):
        wrap("ATGC", width=0)

    with pytest.raises(ValueError, match="positive"):
        wrap("ATGC", width=-1)


def test_wrap_is_reversible_by_stripping_newlines():
    sequence = "ACGT" * 37
    assert wrap(sequence, width=60).replace("\n", "") == sequence
