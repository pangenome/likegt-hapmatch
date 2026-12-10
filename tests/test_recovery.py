"""SPEC section 7.1 - self-recovery on synthetic data.

For every (sequencing-error rate, SV size) cell: take one panel haplotype of an individual,
inject an SV of the given size inside the masked interval plus substitution error, and present
it as call haplotype 1 next to the individual's unmodified other haplotype as call haplotype 2.
The tool must recover the correct assignment (hap1_panel == the SV-carrying panel haplotype).

Gate: >= 95% correct at 1% error with a 10 kb SV.
"""

from pathlib import Path

import pytest

from tests.conftest import (
    ERROR_RATES,
    REPLICATES,
    SV_SIZES,
    assigned_correctly,
    rank1_correctly,
    run_manifest,
    simulate_replicates,
)
from tests.synthdata import CallSimulator, SyntheticPanel

GATE_ERROR_RATE = 0.01
GATE_SV_SIZE = 10000
GATE_ACCURACY = 0.95


@pytest.mark.parametrize("sv_size", SV_SIZES)
@pytest.mark.parametrize("error_rate", ERROR_RATES)
def test_self_recovery(
    tmp_path: Path,
    synth_panel: SyntheticPanel,
    simulator: CallSimulator,
    error_rate: float,
    sv_size: int,
) -> None:
    tag = f"e{int(error_rate * 1000)}_s{sv_size}"
    calls = simulate_replicates(
        simulator,
        tmp_path / "calls",
        tag=tag,
        error_rate=error_rate,
        sv_size=sv_size,
    )
    rows = run_manifest(tmp_path, synth_panel, calls)

    correct = assigned_correctly(rows, calls)
    accuracy = correct / REPLICATES
    print(
        f"\nself-recovery error={error_rate:.3%} sv={sv_size}bp: "
        f"{correct}/{REPLICATES} assigned correctly ({accuracy:.1%}), "
        f"rank1 {rank1_correctly(rows, calls)}/{REPLICATES}"
    )

    assert accuracy >= GATE_ACCURACY
    if error_rate == GATE_ERROR_RATE and sv_size == GATE_SV_SIZE:
        assert accuracy >= GATE_ACCURACY, "SPEC section 7.1 gate"
    # The SV-carrying haplotype is labelled `sv_hap=1` by the simulated caller; where the
    # assignment is confident, that column must name the panel haplotype carrying the SV.
    for row in rows:
        if row.status != "ASSIGNED":
            continue
        assert row.sv_allele_on_panel_hap == str(calls[row.locus].expected_hap1_panel)
