"""Plumbing regression on the deliberately dense panel - NOT evidence of real-data accuracy.

This file keeps the original 2 kb-flank grid on the unrealistically dense panel (a panel variant
every ~8 bp, ~12 informative sites per kb). It is fast, so it stays useful as a plumbing test:
every status, the flank masking, the assignment direction and the per-flank marker counts. The
100% recovery it shows is a property of the test data - a 2 kb flank there carries ~25 informative
sites, i.e. more than a real 20 kb flank. Use tests/test_recovery.py and
tests/test_marker_budget.py for accuracy claims.
"""

from pathlib import Path

import pytest

from tests.harness import (
    DENSE_GRID,
    N_WINDOWS,
    assigned_correctly,
    run_manifest,
    simulate_replicates,
)
from tests.synthdata import CallSimulator, SyntheticPanel

REPLICATES = 2 * N_WINDOWS


@pytest.mark.parametrize(
    ("error_rate", "sv_size"), [(0.0, 100), (0.01, 10000)], ids=["clean_small", "noisy_large"]
)
def test_dense_panel_plumbing_recovery(
    tmp_path: Path,
    dense_panel: SyntheticPanel,
    dense_simulator: CallSimulator,
    error_rate: float,
    sv_size: int,
) -> None:
    calls = simulate_replicates(
        dense_simulator,
        DENSE_GRID,
        tmp_path / "calls",
        tag=f"plumb_e{int(error_rate * 1000)}_s{sv_size}",
        error_rate=error_rate,
        sv_size=sv_size,
        replicates=REPLICATES,
    )
    rows = run_manifest(tmp_path, dense_panel, calls, grid=DENSE_GRID)

    assert assigned_correctly(rows, calls) == REPLICATES
    for row in rows:
        assert int(row.n_markers_left) >= 10
        assert int(row.n_markers_right) >= 10
