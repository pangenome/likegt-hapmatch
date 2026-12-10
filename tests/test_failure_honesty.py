"""SPEC section 7.4 - failure honesty on deliberately mismatched inputs.

Two situations, deliberately kept apart because they have different answers:

1. Wrong individual, panel where individuals are far more divergent than real humans
   (`dense_panel`, ~4% between-individual sequence divergence): call haplotypes of individual A
   labelled as individual B must come back NO_MATCH or AMBIGUOUS, never ASSIGNED.

2. Wrong individual at realistic divergence (`realistic_panel`, ~0.1% between-individual
   divergence): the flank identity of a mislabelled call stays *above* `--identity`, so identity
   cannot detect the mismatch at all. That is a property of human data, not a bug to be papered
   over: it is why the README says individual identity must come from panel bookkeeping, and why
   the test asserts that NO_MATCH cannot fire there rather than pretending it does.
"""

import random
from pathlib import Path

from tests.harness import (
    DENSE_GRID,
    N_WINDOWS,
    REALISTIC_GRID,
    assigned_correctly,
    run_manifest,
    simulate_replicates,
)
from tests.synthdata import CallSimulator, SimulatedCall, SyntheticPanel

MISMATCH_REPLICATES = 36


def test_wrong_individual_is_never_assigned_on_a_divergent_panel(
    tmp_path: Path, dense_panel: SyntheticPanel, dense_simulator: CallSimulator
) -> None:
    calls = simulate_replicates(
        dense_simulator,
        DENSE_GRID,
        tmp_path / "calls",
        tag="mismatch",
        error_rate=0.001,
        sv_size=1000,
        sample=dense_panel.samples[1],
        panel_sample=dense_panel.samples[0],
        replicates=MISMATCH_REPLICATES,
    )
    rows = run_manifest(tmp_path, dense_panel, calls, grid=DENSE_GRID)

    statuses: dict[str, int] = {}
    for row in rows:
        statuses[row.status] = statuses.get(row.status, 0) + 1
    print(f"\nmismatched individual on the divergent panel (calls of A labelled B): {statuses}")

    assert set(statuses) <= {"NO_MATCH", "AMBIGUOUS"}
    assert assigned_correctly(rows, calls) == 0
    assert statuses.get("NO_MATCH", 0) > 0
    for row in rows:
        if row.status == "NO_MATCH":
            assert "identity_below_min" in row.note


def test_wrong_individual_at_realistic_divergence_cannot_be_detected_by_identity(
    tmp_path: Path, realistic_panel: SyntheticPanel, realistic_simulator: CallSimulator
) -> None:
    """Documented limitation: at ~0.1% between-individual divergence identity stays high."""
    calls = simulate_replicates(
        realistic_simulator,
        REALISTIC_GRID,
        tmp_path / "calls",
        tag="mismatch_realistic",
        error_rate=0.001,
        sv_size=1000,
        sample=realistic_panel.samples[1],
        panel_sample=realistic_panel.samples[0],
        replicates=N_WINDOWS,
    )
    rows = run_manifest(tmp_path, realistic_panel, calls, grid=REALISTIC_GRID)

    identities = [float(row.id_total_best) for row in rows]
    print(
        f"\nmismatched individual at realistic density: best identity "
        f"{min(identities):.4f}-{max(identities):.4f}, statuses "
        f"{sorted({row.status for row in rows})}"
    )
    # The mismatch is invisible to the identity threshold.
    assert min(identities) > 0.98
    assert not any("identity_below_min" in row.note for row in rows)


def test_unrelated_sequences_are_no_match(tmp_path: Path, realistic_panel: SyntheticPanel) -> None:
    rng = random.Random("hapmatch-unrelated")
    calls_dir = tmp_path / "calls"
    calls_dir.mkdir()
    calls: dict[str, SimulatedCall] = {}
    for index in range(N_WINDOWS):
        locus_window = REALISTIC_GRID.window_locus(index)
        locus = f"random_{index:02d}"
        paths = []
        for haplotype in (1, 2):
            sequence = "".join(rng.choice("ACGT") for _ in range(REALISTIC_GRID.window_span))
            path = calls_dir / f"{locus}.hap{haplotype}.fa"
            path.write_text(f">{locus} hap{haplotype}\n{sequence}\n")
            paths.append(path)
        calls[locus] = SimulatedCall(
            locus=locus,
            chrom=realistic_panel.chrom,
            start=locus_window.start,
            end=locus_window.end,
            sample=realistic_panel.samples[0],
            hap1_fasta=paths[0],
            hap2_fasta=paths[1],
            sv_hap=1,
            expected_hap1_panel=0,
            expected_hap2_panel=0,
            sv_size=0,
            sv_kind="none",
            error_rate=0.0,
        )
    rows = run_manifest(tmp_path, realistic_panel, calls, grid=REALISTIC_GRID)

    assert [row.status for row in rows] == ["NO_MATCH"] * N_WINDOWS
