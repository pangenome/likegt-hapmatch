"""Scoring and decision for the one-bit haplotype assignment (SPEC sections 4 and 5).

Two assignments are possible between the call's two haplotype sequences and the sample's two
panel haplotypes. Each is scored as

    score = id_left + id_right,      id_* summed over both call haplotypes

so the score of a perfect assignment is 4.0 and `margin` (best minus second best) lives on that
same scale. Flank identities are reported as means over the two call haplotypes, in [0, 1].
"""

from dataclasses import dataclass

from hapmatch.identity import edit_identity

ASSIGNED = "ASSIGNED"
AMBIGUOUS = "AMBIGUOUS"
NO_MATCH = "NO_MATCH"
OUT_OF_PANEL = "OUT_OF_PANEL"
LOW_MARKERS = "LOW_MARKERS"

STATUSES = (ASSIGNED, AMBIGUOUS, NO_MATCH, OUT_OF_PANEL, LOW_MARKERS)

ASSIGNMENT_12 = "12"
ASSIGNMENT_21 = "21"


@dataclass(frozen=True)
class Thresholds:
    """Decision thresholds from the CLI."""

    identity: float
    margin_min: float


@dataclass(frozen=True)
class Assignment:
    """Decision for one (locus, sample) row."""

    status: str
    hap1_panel: int
    hap2_panel: int
    id_left: float
    id_right: float
    id_total: float
    margin: float
    flank_agree: bool
    note: str

    def panel_haplotype_for_call_haplotype(self, call_haplotype: int) -> int:
        """Panel haplotype (1 or 2) that call haplotype 1 or 2 was assigned to."""
        return self.hap1_panel if call_haplotype == 1 else self.hap2_panel


def assign(
    call_left: tuple[str, str],
    call_right: tuple[str, str],
    panel_left: dict[int, str],
    panel_right: dict[int, str],
    thresholds: Thresholds,
    *,
    require_flank_agreement: bool = True,
) -> Assignment:
    """Score both assignments of two call haplotypes to two panel haplotypes and decide.

    `call_left[i]` / `call_right[i]` are the left- and right-flank sequences of call haplotype
    `i`; `panel_left[h]` / `panel_right[h]` are those flanks for panel haplotype `h`.
    `require_flank_agreement=False` is the diagnostic mode that scores one block (used to
    demonstrate why the SV interval must be masked), where a single score has no flank split.
    """
    identity: dict[tuple[int, int], tuple[float, float]] = {}
    for call_index in (0, 1):
        for panel_haplotype in (1, 2):
            identity[call_index, panel_haplotype] = (
                edit_identity(call_left[call_index], panel_left[panel_haplotype]),
                edit_identity(call_right[call_index], panel_right[panel_haplotype]),
            )

    left_12 = identity[0, 1][0] + identity[1, 2][0]
    right_12 = identity[0, 1][1] + identity[1, 2][1]
    left_21 = identity[0, 2][0] + identity[1, 1][0]
    right_21 = identity[0, 2][1] + identity[1, 1][1]
    total_12 = left_12 + right_12
    total_21 = left_21 + right_21

    if total_21 > total_12:
        best = ASSIGNMENT_21
        total_best, total_second = total_21, total_12
        left_best, right_best = left_21, right_21
    else:
        best = ASSIGNMENT_12
        total_best, total_second = total_12, total_21
        left_best, right_best = left_12, right_12

    hap1_panel, hap2_panel = (1, 2) if best == ASSIGNMENT_12 else (2, 1)
    margin = total_best - total_second
    id_left_best = left_best / 2.0
    id_right_best = right_best / 2.0
    id_total_best = (id_left_best + id_right_best) / 2.0

    flank_agree = True
    if require_flank_agreement:
        left_preference = _preference(left_12, left_21)
        right_preference = _preference(right_12, right_21)
        flank_agree = left_preference == right_preference == best

    reasons: list[str] = []
    if id_total_best < thresholds.identity:
        status = NO_MATCH
        reasons.append(f"identity_below_min({id_total_best:.6f}<{thresholds.identity:.6f})")
    elif margin < thresholds.margin_min:
        status = AMBIGUOUS
        reasons.append(f"margin_below_min({margin:.6f}<{thresholds.margin_min:.6f})")
    elif not flank_agree:
        status = AMBIGUOUS
        reasons.append(
            f"flank_disagreement(left={_label(left_preference)},right={_label(right_preference)})"
        )
    else:
        status = ASSIGNED
        reasons.append("ok")

    return Assignment(
        status=status,
        hap1_panel=hap1_panel,
        hap2_panel=hap2_panel,
        id_left=id_left_best,
        id_right=id_right_best,
        id_total=id_total_best,
        margin=margin,
        flank_agree=flank_agree,
        note=";".join(reasons),
    )


def _preference(score_a: float, score_b: float) -> str | None:
    """Which assignment a single flank alone prefers (None on a tie)."""
    if score_a > score_b:
        return ASSIGNMENT_12
    if score_b > score_a:
        return ASSIGNMENT_21
    return None


def _label(preference: str | None) -> str:
    return "tie" if preference is None else preference
