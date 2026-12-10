"""SPEC section 7.4 - failure honesty on deliberately mismatched inputs.

Call haplotypes simulated from individual A are labelled as individual B: the tool must return
NO_MATCH or AMBIGUOUS for every such row and never ASSIGNED. Call haplotypes drawn from an
unrelated random sequence must come back as NO_MATCH.

The synthetic panel is built with individuals ~4% divergent, far more than real humans, because
that is what makes a wrong individual detectable at all from a single locus (see README limits).
"""

import random
from pathlib import Path

from tests.conftest import (
    N_WINDOWS,
    assigned_correctly,
    run_manifest,
    simulate_replicates,
    window_locus,
)
from tests.synthdata import CallSimulator, SimulatedCall, SyntheticPanel

MISMATCH_REPLICATES = 36
CALL_SEQUENCE_LENGTH = 16000


def test_calls_against_the_wrong_individual_are_never_assigned(
    tmp_path: Path, synth_panel: SyntheticPanel, simulator: CallSimulator
) -> None:
    calls = simulate_replicates(
        simulator,
        tmp_path / "calls",
        tag="mismatch",
        error_rate=0.001,
        sv_size=1000,
        sample=synth_panel.samples[1],
        panel_sample=synth_panel.samples[0],
        replicates=MISMATCH_REPLICATES,
    )
    rows = run_manifest(tmp_path, synth_panel, calls)

    statuses: dict[str, int] = {}
    for row in rows:
        statuses[row.status] = statuses.get(row.status, 0) + 1
    print(f"\nmismatched individual (call haplotypes of A labelled as B): {statuses}")

    assert set(statuses) <= {"NO_MATCH", "AMBIGUOUS"}
    assert assigned_correctly(rows, calls) == 0
    assert statuses.get("NO_MATCH", 0) > 0
    for row in rows:
        if row.status == "NO_MATCH":
            assert "identity_below_min" in row.note


def test_unrelated_sequences_are_no_match(tmp_path: Path, synth_panel: SyntheticPanel) -> None:
    rng = random.Random("hapmatch-unrelated")
    calls_dir = tmp_path / "calls"
    calls_dir.mkdir()
    calls: dict[str, SimulatedCall] = {}
    for index in range(N_WINDOWS):
        locus_window = window_locus(index)
        locus = f"random_{index:02d}"
        paths = []
        for haplotype in (1, 2):
            sequence = "".join(rng.choice("ACGT") for _ in range(CALL_SEQUENCE_LENGTH))
            path = calls_dir / f"{locus}.hap{haplotype}.fa"
            path.write_text(f">{locus} hap{haplotype}\n{sequence}\n")
            paths.append(path)
        calls[locus] = SimulatedCall(
            locus=locus,
            chrom=synth_panel.chrom,
            start=locus_window.start,
            end=locus_window.end,
            sample=synth_panel.samples[0],
            hap1_fasta=paths[0],
            hap2_fasta=paths[1],
            sv_hap=1,
            expected_hap1_panel=0,
            expected_hap2_panel=0,
            sv_size=0,
            sv_kind="none",
            error_rate=0.0,
        )
    rows = run_manifest(tmp_path, synth_panel, calls)

    assert [row.status for row in rows] == ["NO_MATCH"] * N_WINDOWS
