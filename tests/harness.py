"""Reusable test harness: locus grids, call simulation, pipeline runs and accuracy helpers.

Two locus grids are used by the suite, deliberately:

* `REALISTIC_GRID` — 20 kb flanks around a 12 kb SV interval, on a panel with ~2.5 panel variants
  per kb and ~1.5 informative sites per kb per individual. That is the regime of real 1000G/HPRC
  data, where a 20 kb flank carries roughly 30 informative sites. All accuracy evidence
  (SPEC section 7.1, 7.2 and the marker-budget curve) is measured on this grid.
* `DENSE_GRID` — 2 kb flanks on a panel with a variant every ~8 bp and unrealistically high
  divergence between individuals. It exists to keep plumbing (statuses, outputs, failure classes)
  fast, and it makes wrong-individual calls decidable. Accuracy measured on it says nothing about
  real data.
"""

import random
from dataclasses import dataclass
from pathlib import Path

from hapmatch.geometry import Window
from hapmatch.pipeline import ResultRow, RunConfig, run
from tests.synthdata import (
    CallSimulator,
    SimulatedCall,
    SyntheticPanel,
    build_synthetic_panel,
    write_manifest,
)

CHROM = "syn"
SAMPLES = ("A", "B", "C")
SV_LENGTH = 12000
SV_SIZES = (100, 1000, 10000)
ERROR_RATES = (0.0, 0.001, 0.01)
N_WINDOWS = 12
ASSIGNED = "ASSIGNED"
STATUSES = ("ASSIGNED", "AMBIGUOUS", "NO_MATCH", "OUT_OF_PANEL", "LOW_MARKERS")


@dataclass(frozen=True)
class LocusWindow:
    """1-based inclusive locus span plus the 0-based half-open interval to mask."""

    start: int
    end: int
    sv: Window


@dataclass(frozen=True)
class LocusGrid:
    """A repeatable row of test loci: equal spans and margins laid end to end."""

    margin: int
    sv_length: int = SV_LENGTH
    n_windows: int = N_WINDOWS

    @property
    def window_span(self) -> int:
        return self.sv_length + 2 * self.margin

    @property
    def chrom_length(self) -> int:
        return self.n_windows * self.window_span

    def window_locus(self, index: int) -> LocusWindow:
        region_start = (index % self.n_windows) * self.window_span
        start = region_start + self.margin + 1
        end = start + self.sv_length - 1
        return LocusWindow(
            start=start,
            end=end,
            sv=Window(region_start + self.margin, region_start + self.margin + self.sv_length),
        )


REALISTIC_GRID = LocusGrid(margin=20000)
DENSE_GRID = LocusGrid(margin=2000)

def build_grid_panel(
    directory: Path, grid: LocusGrid, panel_args: dict, seed: int = 20240501
) -> SyntheticPanel:
    """Build a synthetic panel sized for `grid`, with the genotype parameters in `panel_args`."""
    return build_synthetic_panel(
        directory,
        chrom=CHROM,
        length=grid.chrom_length,
        samples=SAMPLES,
        seed=seed,
        spacing=panel_args["spacing"],
        het_rate=panel_args["het_rate"],
        hom_alt_rate=panel_args["hom_alt_rate"],
    )


def simulate_replicates(
    simulator: CallSimulator,
    grid: LocusGrid,
    out_dir: Path,
    *,
    tag: str,
    error_rate: float,
    sv_size: int,
    sample: str = SAMPLES[0],
    panel_sample: str | None = None,
    replicates: int = N_WINDOWS,
) -> dict[str, SimulatedCall]:
    """Simulate `replicates` calls, alternating SV kind and SV-carrying haplotype."""
    simulator.set_output_directory(out_dir)
    rng = random.Random(f"hapmatch-{tag}")
    calls: dict[str, SimulatedCall] = {}
    for replicate in range(replicates):
        locus_window = grid.window_locus(replicate)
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
    grid: LocusGrid,
    panel_fasta: Path | None = None,
    identity: float = 0.98,
    margin_min: float = 0.002,
    min_markers: int = 10,
    include_sv_in_score: bool = False,
) -> list[ResultRow]:
    """Write a manifest for `calls` and run the pipeline over it.

    Without `panel_fasta` the run uses the VCF panel mode; with it, the panel-fasta mode.
    """
    tmp_path.mkdir(parents=True, exist_ok=True)
    manifest = write_manifest(tmp_path / "calls.tsv", list(calls.values()))
    return run(
        RunConfig(
            calls=manifest,
            panel=None if panel_fasta is not None else panel.vcf,
            panel_fasta=panel_fasta,
            reference=panel.reference,
            out=tmp_path / "out",
            margin=grid.margin,
            identity=identity,
            margin_min=margin_min,
            min_markers=min_markers,
            include_sv_in_score=include_sv_in_score,
        )
    )


def is_correct(row: ResultRow, calls: dict[str, SimulatedCall]) -> bool:
    """True when the row's rank-1 assignment is the expected one."""
    call = calls[row.locus]
    return row.hap1_panel == str(call.expected_hap1_panel) and row.hap2_panel == str(
        call.expected_hap2_panel
    )


def assigned_correctly(rows: list[ResultRow], calls: dict[str, SimulatedCall]) -> int:
    """Count rows that are ASSIGNED with the expected haplotype assignment."""
    return sum(1 for row in rows if row.status == ASSIGNED and is_correct(row, calls))


def rank1_correctly(rows: list[ResultRow], calls: dict[str, SimulatedCall]) -> int:
    """Count rows whose best (rank 1) assignment is right, whatever the status."""
    return sum(1 for row in rows if is_correct(row, calls))


def status_counts(rows: list[ResultRow]) -> dict[str, int]:
    """Counts per status, all five keys present."""
    counts = {status: 0 for status in STATUSES}
    for row in rows:
        counts[row.status] = counts.get(row.status, 0) + 1
    return counts
