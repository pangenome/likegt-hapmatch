"""Shared fixtures: a session-scoped synthetic panel and the committed example dataset.

The synthetic panel is deliberately small and dense (see tests/synthdata.py). Twelve genomic
windows are reused across simulated replicates: replicates differ in their SV (kind, size),
their sequencing-error draw and which panel haplotype carries the SV, which keeps the panel
extraction cost of a 100+ call grid reasonable.
"""

import random
import shutil
from dataclasses import dataclass
from pathlib import Path

import pytest

from hapmatch.geometry import Window
from hapmatch.pipeline import ResultRow, RunConfig, run
from tests.generate_example_data import EXAMPLE_DIR
from tests.synthdata import (
    CallSimulator,
    SimulatedCall,
    SyntheticPanel,
    build_synthetic_panel,
    write_manifest,
)

CHROM = "syn"
SAMPLES = ("A", "B", "C")
N_WINDOWS = 12
SV_LENGTH = 12000
MARGIN = 2000
WINDOW_SPAN = SV_LENGTH + 2 * MARGIN
CHROM_LENGTH = N_WINDOWS * WINDOW_SPAN
SV_SIZES = (100, 1000, 10000)
ERROR_RATES = (0.0, 0.001, 0.01)
REPLICATES = 108
ASSIGNED = "ASSIGNED"


@dataclass(frozen=True)
class LocusWindow:
    """1-based inclusive locus span plus the 0-based half-open interval to mask."""

    start: int
    end: int
    sv: Window


def window_locus(index: int) -> LocusWindow:
    """The `index`-th of the N_WINDOWS equally sized test loci."""
    region_start = index * WINDOW_SPAN
    start = region_start + MARGIN + 1
    end = start + SV_LENGTH - 1
    return LocusWindow(start=start, end=end, sv=Window(region_start + MARGIN, region_start + MARGIN + SV_LENGTH))


@pytest.fixture(scope="session")
def bcftools_on_path() -> None:
    if shutil.which("bcftools") is None:
        pytest.skip("bcftools is not on PATH (see README installation notes)")


@pytest.fixture(scope="session")
def synth_panel(tmp_path_factory: pytest.TempPathFactory, bcftools_on_path: None) -> SyntheticPanel:
    directory = tmp_path_factory.mktemp("synthetic_panel")
    return build_synthetic_panel(
        directory, chrom=CHROM, length=CHROM_LENGTH, samples=SAMPLES
    )


@pytest.fixture(scope="session")
def simulator(synth_panel: SyntheticPanel, tmp_path_factory: pytest.TempPathFactory) -> CallSimulator:
    calls_dir = tmp_path_factory.mktemp("simulated_calls")
    with CallSimulator(synth_panel, calls_dir, margin=MARGIN) as instance:
        yield instance


@pytest.fixture(scope="session")
def example_dir() -> Path:
    return EXAMPLE_DIR


def simulate_replicates(
    simulator: CallSimulator,
    out_dir: Path,
    *,
    tag: str,
    error_rate: float,
    sv_size: int,
    sample: str = SAMPLES[0],
    panel_sample: str | None = None,
    replicates: int = REPLICATES,
) -> dict[str, SimulatedCall]:
    """Simulate `replicates` calls, alternating SV kind and SV-carrying haplotype."""
    simulator.set_output_directory(out_dir)
    rng = random.Random(f"hapmatch-{tag}")
    calls = {}
    for replicate in range(replicates):
        locus_window = window_locus(replicate % N_WINDOWS)
        call = simulator.simulate(
            locus=f"{tag}_r{replicate:03d}",
            start=locus_window.start,
            end=locus_window.end,
            sv=locus_window.sv,
            sample=sample,
            sv_size=sv_size,
            sv_kind="deletion" if replicate % 2 == 0 else "insertion",
            error_rate=error_rate,
            rng=rng,
            sv_on_haplotype=1 + replicate % 2,
            panel_sample=panel_sample,
        )
        calls[call.locus] = call
    return calls


def run_manifest(
    tmp_path: Path,
    panel: SyntheticPanel,
    calls: dict[str, SimulatedCall],
    *,
    identity: float = 0.98,
    margin_min: float = 0.002,
    min_markers: int = 10,
    include_sv_in_score: bool = False,
) -> list[ResultRow]:
    """Write a manifest for `calls` and run the pipeline over it."""
    manifest = write_manifest(tmp_path / "calls.tsv", list(calls.values()))
    return run(
        RunConfig(
            calls=manifest,
            panel=panel.vcf,
            reference=panel.reference,
            out=tmp_path / "out",
            margin=MARGIN,
            identity=identity,
            margin_min=margin_min,
            min_markers=min_markers,
            include_sv_in_score=include_sv_in_score,
        )
    )


def assigned_correctly(rows: list[ResultRow], calls: dict[str, SimulatedCall]) -> int:
    """Count rows that are ASSIGNED with the expected haplotype assignment."""
    return sum(
        1
        for row in rows
        if row.status == ASSIGNED
        and row.hap1_panel == str(calls[row.locus].expected_hap1_panel)
        and row.hap2_panel == str(calls[row.locus].expected_hap2_panel)
    )


def rank1_correctly(rows: list[ResultRow], calls: dict[str, SimulatedCall]) -> int:
    """Count rows whose best (rank 1) assignment is right, whatever the status."""
    return sum(
        1
        for row in rows
        if row.hap1_panel == str(calls[row.locus].expected_hap1_panel)
        and row.hap2_panel == str(calls[row.locus].expected_hap2_panel)
    )
