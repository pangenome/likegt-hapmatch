"""The marker-budget deliverable: accuracy as a function of informative sites per flank.

Runs the curve in tests/marker_budget.py once per session (120 calls per point, 20 kb flanks,
10 kb SV, 0.1% and 1% sequencing error) and asserts the claims the README makes about it. Also
checks that the committed `analysis/marker_budget.csv` is byte-identical to what the code
produces, so the artifact cannot drift.
"""

import itertools
from pathlib import Path

import pytest

from tests.marker_budget import (
    CSV_COLUMNS,
    ERROR_RATES,
    MARKER_TARGETS,
    PANEL_SPECS,
    format_table,
    minimum_markers_at_accuracy,
    run_marker_budget,
    write_csv,
)

REPO_ROOT = Path(__file__).resolve().parent.parent
COMMITTED_CSV = REPO_ROOT / "analysis" / "marker_budget.csv"
ACCURACY_THRESHOLD = 0.95


@pytest.fixture(scope="session")
def marker_budget(tmp_path_factory: pytest.TempPathFactory, bcftools_on_path: None) -> list[dict]:
    records = run_marker_budget(tmp_path_factory.mktemp("marker_budget"))
    print("\n" + format_table(records))
    for error_rate in ERROR_RATES:
        needed = minimum_markers_at_accuracy(records, ACCURACY_THRESHOLD, f"{error_rate:.3f}")
        print(f"error {error_rate:.3%}: accuracy >= {ACCURACY_THRESHOLD:.0%} from {needed} markers/flank")
    return records


def _records(records: list[dict], error_rate: float) -> list[dict]:
    key = f"{error_rate:.3f}"
    return sorted(
        (record for record in records if record["error_rate"] == key),
        key=lambda record: int(record["markers_target"]),
    )


def test_panel_construction_hits_the_marker_targets(marker_budget: list[dict]) -> None:
    """The x axis must be what it says: realized per-flank markers near the target."""
    for record in marker_budget:
        target = int(record["markers_target"])
        for column in ("markers_left_mean", "markers_right_mean"):
            realized = float(record[column])
            assert 0.8 * target <= realized <= 1.25 * target, (target, column, realized)


@pytest.mark.parametrize("error_rate", ERROR_RATES)
def test_accuracy_reaches_95_percent_by_20_markers(marker_budget: list[dict], error_rate: float) -> None:
    needed = minimum_markers_at_accuracy(marker_budget, ACCURACY_THRESHOLD, f"{error_rate:.3f}")
    assert needed is not None, "no marker count reached the accuracy threshold"
    assert needed <= 20, f"needed {needed} markers per flank for >=95% accuracy at {error_rate:.1%} error"

    for record in _records(marker_budget, error_rate):
        if int(record["markers_target"]) >= needed:
            assert float(record["accuracy"]) >= ACCURACY_THRESHOLD
            assert float(record["fraction_assigned"]) >= ACCURACY_THRESHOLD


@pytest.mark.parametrize("error_rate", ERROR_RATES)
def test_marker_poor_flanks_are_refused_not_guessed(marker_budget: list[dict], error_rate: float) -> None:
    """At 5 markers per flank the ranking is still right, but every call is AMBIGUOUS.

    Nothing wrong is reported as ASSIGNED, and the default --min-markers 10 gate would refuse
    these calls outright (fraction_below_default_min_markers == 1.0).
    """
    record = _records(marker_budget, error_rate)[0]
    assert int(record["markers_target"]) == min(MARKER_TARGETS)
    assert float(record["accuracy"]) == 0.0
    assert float(record["fraction_assigned"]) == 0.0
    assert float(record["fraction_ambiguous"]) == 1.0
    assert float(record["rank1_accuracy"]) == 1.0
    assert float(record["fraction_below_default_min_markers"]) == 1.0


@pytest.mark.parametrize("error_rate", ERROR_RATES)
def test_accuracy_does_not_regress_as_markers_accumulate(marker_budget: list[dict], error_rate: float) -> None:
    accuracies = [float(record["accuracy"]) for record in _records(marker_budget, error_rate)]
    for previous, current in itertools.pairwise(accuracies):
        assert current >= previous - 0.01, accuracies


def test_sequencing_error_is_not_the_limiting_factor(marker_budget: list[dict]) -> None:
    """At >= 20 markers, 0.1% and 1% error give the same assignment accuracy.

    Error cancels in the best-vs-second-best margin and keeps identity well above --identity, so
    the marker budget - not the error rate - decides whether a call can be assigned.
    """
    low_error = {record["markers_target"]: record for record in _records(marker_budget, ERROR_RATES[0])}
    high_error = {record["markers_target"]: record for record in _records(marker_budget, ERROR_RATES[1])}
    for target in MARKER_TARGETS:
        if target < 20:
            continue
        assert low_error[str(target)]["accuracy"] == high_error[str(target)]["accuracy"]


def test_committed_csv_matches_the_generated_curve(
    marker_budget: list[dict], tmp_path: Path
) -> None:
    assert COMMITTED_CSV.is_file(), f"{COMMITTED_CSV} is missing (run tests/make_marker_budget.py)"
    generated = write_csv(tmp_path / "marker_budget.csv", marker_budget)
    committed_lines = COMMITTED_CSV.read_text().splitlines()
    generated_lines = generated.read_text().splitlines()
    assert committed_lines[0] == ",".join(CSV_COLUMNS)
    assert committed_lines == generated_lines


def test_panel_specs_are_ordered_and_consistent() -> None:
    """The construction is documented in the CSV; make sure the specs explain the axis."""
    targets = [spec.markers_target for spec in PANEL_SPECS]
    assert tuple(targets) == MARKER_TARGETS
    densities = [spec.informative_per_kb for spec in PANEL_SPECS]
    assert densities == sorted(densities)
