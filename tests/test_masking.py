"""SPEC section 7.2 - scoring with the SV interval included is worse than masking it.

At 10 kb SV size the same simulated calls (realistic panel density, 20 kb flanks, as in
tests/test_recovery.py) are scored twice: once as the tool does it (left and right flanks only,
the SV interval masked) and once with the whole region scored as a single block, SV interval
included. Masking is expected to be far more accurate, which is why SPEC section 5 forbids
scoring the interval where the two haplotypes are structurally different.
"""

from pathlib import Path

from tests.harness import (
    N_WINDOWS,
    REALISTIC_GRID,
    assigned_correctly,
    rank1_correctly,
    run_manifest,
    simulate_replicates,
)
from tests.synthdata import CallSimulator, SyntheticPanel

SV_SIZE = 10000
ERROR_RATE = 0.01
REPLICATES = 5 * N_WINDOWS


def test_masking_the_sv_interval_improves_accuracy(
    tmp_path: Path, realistic_panel: SyntheticPanel, realistic_simulator: CallSimulator
) -> None:
    calls = simulate_replicates(
        realistic_simulator,
        REALISTIC_GRID,
        tmp_path / "calls",
        tag="mask",
        error_rate=ERROR_RATE,
        sv_size=SV_SIZE,
        replicates=REPLICATES,
    )
    masked = run_manifest(tmp_path / "masked", realistic_panel, calls, grid=REALISTIC_GRID)
    unmasked = run_manifest(
        tmp_path / "unmasked", realistic_panel, calls, grid=REALISTIC_GRID, include_sv_in_score=True
    )

    masked_accuracy = assigned_correctly(masked, calls) / REPLICATES
    unmasked_accuracy = assigned_correctly(unmasked, calls) / REPLICATES
    masked_identities = [float(row.id_total_best) for row in masked]
    unmasked_identities = [float(row.id_total_best) for row in unmasked]
    print(
        f"\nSV {SV_SIZE}bp, error {ERROR_RATE:.3%}: assigned-correct masked "
        f"{masked_accuracy:.1%} vs unmasked {unmasked_accuracy:.1%}; "
        f"rank1 masked {rank1_correctly(masked, calls)}/{REPLICATES} vs "
        f"unmasked {rank1_correctly(unmasked, calls)}/{REPLICATES}; "
        f"best identity masked {min(masked_identities):.3f}-{max(masked_identities):.3f} vs "
        f"unmasked {min(unmasked_identities):.3f}-{max(unmasked_identities):.3f}"
    )

    assert masked_accuracy > unmasked_accuracy
    assert masked_accuracy >= 0.95
    # Including the interval collapses best identity below the accept threshold, so calls are
    # escalated to a failure status instead of being assigned.
    assert max(unmasked_identities) < 0.98
    assert min(masked_identities) >= 0.98
