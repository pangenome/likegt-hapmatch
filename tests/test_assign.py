"""Unit tests for the identity metric and the assignment decision (no bcftools needed)."""

import pytest

from hapmatch.assign import (
    AMBIGUOUS,
    ASSIGNED,
    NO_MATCH,
    Assignment,
    Thresholds,
    assign,
)
from hapmatch.identity import count_variant_columns, edit_identity

THRESHOLDS = Thresholds(identity=0.98, margin_min=0.002)


def test_identity_of_identical_sequences_is_one() -> None:
    assert edit_identity("ACGTACGT", "ACGTACGT") == 1.0


def test_identity_counts_substitutions_over_max_length() -> None:
    assert edit_identity("ACGTACGT", "ACGTACGA") == pytest.approx(1 - 1 / 8)


def test_identity_handles_indels_by_edit_distance() -> None:
    assert edit_identity("ACGTACGT", "ACGACGT") == pytest.approx(1 - 1 / 8)


def test_identity_of_empty_sequences() -> None:
    assert edit_identity("", "") == 1.0
    assert edit_identity("", "ACGT") == 0.0


def test_count_variant_columns_counts_substitutions() -> None:
    assert count_variant_columns("ACGTACGT", "ACGTACGT") == 0
    assert count_variant_columns("ACGTACGT", "ACGTACGA") == 1
    assert count_variant_columns("ACGT", "AAAA") == 3


def test_count_variant_columns_counts_an_indel_run_as_one_site() -> None:
    # One indel is one panel variant, whether it is 1 bp or 3 bp long.
    assert count_variant_columns("ACGTACGT", "ACGACGT") == 1
    assert count_variant_columns("ACGTACGT", "ACGTACGTTT") == 1
    assert count_variant_columns("ACGTACGT", "ACGTACG") == 1


def test_count_variant_columns_separates_two_indels() -> None:
    # One inserted base at one end of the alignment, one deleted base at the other.
    assert count_variant_columns("ACGTACGT", "ACGACGTT") == 2


def test_count_variant_columns_of_an_empty_sequence_is_zero() -> None:
    assert count_variant_columns("", "ACGT") == 0
    assert count_variant_columns("", "") == 0


def _flanks(first: str, second: str, panel_first: str, panel_second: str):
    call_left = (first, second)
    call_right = (first, second)
    panel_left = {1: panel_first, 2: panel_second}
    panel_right = {1: panel_first, 2: panel_second}
    return call_left, call_right, panel_left, panel_right


def test_assign_maps_matching_haplotypes() -> None:
    left, right, panel_left, panel_right = _flanks("AAAA", "TTTT", "AAAA", "TTTT")
    result = assign(left, right, panel_left, panel_right, THRESHOLDS)
    assert result.status == ASSIGNED
    assert (result.hap1_panel, result.hap2_panel) == (1, 2)
    assert result.flank_agree is True
    assert result.margin == pytest.approx(4.0)


def test_assign_swaps_when_the_call_haplotypes_are_reversed() -> None:
    left, right, panel_left, panel_right = _flanks("TTTT", "AAAA", "AAAA", "TTTT")
    result = assign(left, right, panel_left, panel_right, THRESHOLDS)
    assert result.status == ASSIGNED
    assert (result.hap1_panel, result.hap2_panel) == (2, 1)
    assert result.panel_haplotype_for_call_haplotype(1) == 2
    assert result.panel_haplotype_for_call_haplotype(2) == 1


def test_assign_is_ambiguous_when_both_haplotypes_are_alike() -> None:
    left, right, panel_left, panel_right = _flanks("AAAA", "AAAA", "AAAA", "AAAA")
    result = assign(left, right, panel_left, panel_right, THRESHOLDS)
    assert result.status == AMBIGUOUS
    assert result.margin == pytest.approx(0.0)
    assert "margin_below_min" in result.note


def test_assign_is_ambiguous_when_the_flanks_disagree() -> None:
    # A recombinant call haplotype: call haplotype 1 matches panel haplotype 1 across the left
    # flank but panel haplotype 2 across the right flank, with haplotype 2 the mirror image.
    panel_left = {1: "A" * 1000, 2: "A" * 999 + "C"}
    panel_right = {1: "T" * 1000, 2: "T" * 997 + "GGG"}
    call_left = (panel_left[1], panel_left[2])
    call_right = (panel_right[2], panel_right[1])
    result = assign(call_left, call_right, panel_left, panel_right, THRESHOLDS)
    assert result.status == AMBIGUOUS
    assert result.flank_agree is False
    assert result.margin >= THRESHOLDS.margin_min
    assert "flank_disagreement" in result.note


def test_assign_reports_no_match_when_nothing_is_similar() -> None:
    left, right, panel_left, panel_right = _flanks("AAAA", "TTTT", "GGGG", "CCCC")
    result = assign(left, right, panel_left, panel_right, THRESHOLDS)
    assert result.status == NO_MATCH
    assert "identity_below_min" in result.note


def test_assignment_maps_sv_haplotype() -> None:
    assignment = Assignment(
        status=ASSIGNED,
        hap1_panel=2,
        hap2_panel=1,
        id_left=1.0,
        id_right=1.0,
        id_total=1.0,
        margin=4.0,
        flank_agree=True,
        note="ok",
    )
    assert assignment.panel_haplotype_for_call_haplotype(1) == 2
