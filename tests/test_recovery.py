"""SPEC section 7.1 - self-recovery on synthetic data at realistic panel density.

Panel and individual density are in the 1000G/HPRC regime (a panel variant every ~400 bp, ~1.5
informative sites per kb per individual), so the 20 kb flanks used here carry ~30 informative
sites each - a real locus, not a dense toy. Flanks of 20 kb are also the CLI default.

For every (sequencing-error rate, SV size) cell: take one panel haplotype of an individual, inject
an SV of the given size inside the masked interval plus substitution error, and present it as call
haplotype 1 next to the individual's unmodified other haplotype as call haplotype 2. The tool must
recover the correct assignment and report it as ASSIGNED.

Gate (SPEC section 7.1): >= 95% correct at 1% error with a 10 kb SV.

The accuracy-vs-marker-count curve in tests/test_marker_budget.py answers the harder question -
how many informative sites a flank needs - and tests/test_plumbing_dense_panel.py keeps the
dense-panel plumbing regression.
"""

from pathlib import Path

import pytest

from tests.harness import (
    ERROR_RATES,
    N_WINDOWS,
    REALISTIC_GRID,
    SV_SIZES,
    assigned_correctly,
    rank1_correctly,
    run_manifest,
    simulate_replicates,
    status_counts,
)
from tests.synthdata import CallSimulator, SyntheticPanel

GATE_ERROR_RATE = 0.01
GATE_SV_SIZE = 10000
GATE_ACCURACY = 0.95
REPLICATES = 9 * N_WINDOWS


@pytest.mark.parametrize("sv_size", SV_SIZES)
@pytest.mark.parametrize("error_rate", ERROR_RATES)
def test_self_recovery(
    tmp_path: Path,
    realistic_panel: SyntheticPanel,
    realistic_simulator: CallSimulator,
    error_rate: float,
    sv_size: int,
) -> None:
    tag = f"rec_e{int(error_rate * 1000)}_s{sv_size}"
    calls = simulate_replicates(
        realistic_simulator,
        REALISTIC_GRID,
        tmp_path / "calls",
        tag=tag,
        error_rate=error_rate,
        sv_size=sv_size,
        replicates=REPLICATES,
    )
    rows = run_manifest(tmp_path, realistic_panel, calls, grid=REALISTIC_GRID)

    correct = assigned_correctly(rows, calls)
    accuracy = correct / REPLICATES
    markers = [int(row.n_markers_left) for row in rows] + [int(row.n_markers_right) for row in rows]
    print(
        f"\nself-recovery error={error_rate:.3%} sv={sv_size}bp: "
        f"{correct}/{REPLICATES} assigned correctly ({accuracy:.1%}), "
        f"rank1 {rank1_correctly(rows, calls)}/{REPLICATES}, "
        f"mean markers/flank {sum(markers) / len(markers):.1f}, statuses {status_counts(rows)}"
    )

    assert accuracy >= GATE_ACCURACY, "SPEC section 7.1 gate"
    # The SV-carrying haplotype is labelled `sv_hap=1` by the simulated caller; where the
    # assignment is confident, that column must name the panel haplotype carrying the SV.
    for row in rows:
        if row.status != "ASSIGNED":
            continue
        assert row.sv_allele_on_panel_hap == str(calls[row.locus].expected_hap1_panel)
