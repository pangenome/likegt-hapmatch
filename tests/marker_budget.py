"""Accuracy as a function of the number of informative sites per flank - the marker budget.

The question this answers: how many informative panel sites does a flank need before a
haplotype assignment is worth trusting? Real 1000G/HPRC loci give roughly one informative site
per kb per individual, so a 20 kb flank carries ~20-30 of them; that is the regime the README
advice is written for.

Construction: panels are built so that a fixed 20 kb flank (the CLI default `--margin`) holds a
target number of informative sites, `markers_target` in {5, 10, 20, 40, 80, 160}. Flank length
and SV size are held constant, so the only variable is the informative-site count. The realized
per-flank counts are reported (they are Poisson around the target). 120 calls per point keep the
Clopper-Pearson lower bound of a 120/120 result at 97.5%, so a "100% accurate" cell is a real
statement about >=95%.

Runs are made with `--min-markers 0` so that marker-poor calls are scored instead of being
refused outright; `fraction_below_default_min_markers` reports what the default `--min-markers 10`
gate would have refused, which is the tool's actual behaviour.
"""

from dataclasses import dataclass
from pathlib import Path

from tests.harness import (
    CHROM,
    REALISTIC_GRID,
    SAMPLES,
    assigned_correctly,
    rank1_correctly,
    run_manifest,
    simulate_replicates,
    status_counts,
)
from tests.synthdata import CallSimulator, build_synthetic_panel

MARKER_TARGETS = (5, 10, 20, 40, 80, 160)
ERROR_RATES = (0.001, 0.01)
SV_SIZE = 10000
REPLICATES_PER_POINT = 120
DEFAULT_MIN_MARKERS = 10

CSV_COLUMNS = (
    "error_rate",
    "markers_target",
    "markers_left_mean",
    "markers_right_mean",
    "n_calls",
    "accuracy",
    "fraction_assigned",
    "fraction_ambiguous",
    "fraction_no_match",
    "fraction_below_default_min_markers",
    "rank1_accuracy",
    "mean_margin",
)


@dataclass(frozen=True)
class DensitySpec:
    """One curve point: panel variant spacing and heterozygous fraction for a marker target."""

    markers_target: int
    spacing: tuple[int, int]
    het_rate: float
    hom_alt_rate: float = 0.05

    @property
    def variants_per_kb(self) -> float:
        mean_spacing = sum(self.spacing) / 2
        return 1000.0 / mean_spacing

    @property
    def informative_per_kb(self) -> float:
        return self.variants_per_kb * self.het_rate

    @property
    def expected_markers_per_flank(self) -> float:
        return self.informative_per_kb * REALISTIC_GRID.margin / 1000.0


# Informative density is `het_rate x variants_per_kb`; the pairs below place ~5, 10, 20, 40, 80
# and 160 informative sites into a 20 kb flank. The top two points need panel variant spacing
# (100-200 bp) that is denser than real panels; they are extrapolations that show saturation.
PANEL_SPECS = (
    DensitySpec(markers_target=5, spacing=(700, 900), het_rate=0.20),
    DensitySpec(markers_target=10, spacing=(600, 800), het_rate=0.35),
    DensitySpec(markers_target=20, spacing=(400, 600), het_rate=0.50),
    DensitySpec(markers_target=40, spacing=(300, 500), het_rate=0.80),
    DensitySpec(markers_target=80, spacing=(150, 250), het_rate=0.80),
    DensitySpec(markers_target=160, spacing=(75, 125), het_rate=0.80),
)


def run_marker_budget(workdir: Path, *, replicates: int = REPLICATES_PER_POINT) -> list[dict]:
    """Run every curve point and return one summary record per (density, error rate)."""
    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    records = []
    for spec in PANEL_SPECS:
        panel = build_synthetic_panel(
            workdir / f"panel_{spec.markers_target}",
            chrom=CHROM,
            length=REALISTIC_GRID.chrom_length,
            samples=SAMPLES,
            het_rate=spec.het_rate,
            hom_alt_rate=spec.hom_alt_rate,
            spacing=spec.spacing,
        )
        with CallSimulator(
            panel, workdir / f"calls_{spec.markers_target}", margin=REALISTIC_GRID.margin
        ) as simulator:
            for error_rate in ERROR_RATES:
                tag = f"mb_e{int(error_rate * 1000)}_m{spec.markers_target}"
                calls = simulate_replicates(
                    simulator,
                    REALISTIC_GRID,
                    workdir / "calls" / tag,
                    tag=tag,
                    error_rate=error_rate,
                    sv_size=SV_SIZE,
                    replicates=replicates,
                )
                rows = run_manifest(
                    workdir / "runs" / tag,
                    panel,
                    calls,
                    grid=REALISTIC_GRID,
                    min_markers=0,
                )
                records.append(_summarise(spec, error_rate, rows, calls, replicates))
    return records


def _summarise(spec: DensitySpec, error_rate: float, rows: list, calls: dict, n_calls: int) -> dict:
    markers_left = [int(row.n_markers_left) for row in rows]
    markers_right = [int(row.n_markers_right) for row in rows]
    counts = status_counts(rows)
    below_gate = sum(
        1 for left, right in zip(markers_left, markers_right) if min(left, right) < DEFAULT_MIN_MARKERS
    )
    return {
        "error_rate": f"{error_rate:.3f}",
        "markers_target": str(spec.markers_target),
        "markers_left_mean": f"{sum(markers_left) / len(markers_left):.1f}",
        "markers_right_mean": f"{sum(markers_right) / len(markers_right):.1f}",
        "n_calls": str(n_calls),
        "accuracy": f"{assigned_correctly(rows, calls) / n_calls:.4f}",
        "fraction_assigned": f"{counts['ASSIGNED'] / n_calls:.4f}",
        "fraction_ambiguous": f"{counts['AMBIGUOUS'] / n_calls:.4f}",
        "fraction_no_match": f"{counts['NO_MATCH'] / n_calls:.4f}",
        "fraction_below_default_min_markers": f"{below_gate / n_calls:.4f}",
        "rank1_accuracy": f"{rank1_correctly(rows, calls) / n_calls:.4f}",
        "mean_margin": f"{sum(float(row.margin) for row in rows) / n_calls:.4f}",
    }


def write_csv(path: Path, records: list[dict]) -> Path:
    """Write the curve as CSV, one row per (error rate, marker target)."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        handle.write(",".join(CSV_COLUMNS) + "\n")
        for record in records:
            handle.write(",".join(record[column] for column in CSV_COLUMNS) + "\n")
    return path


def format_table(records: list[dict]) -> str:
    """Human-readable rendering of the curve, one line per (error rate, marker target)."""
    header = (
        f"{'err':>6} {'target':>6} {'markers_L':>9} {'markers_R':>9} {'n':>4} "
        f"{'accuracy':>8} {'assigned':>8} {'ambiguous':>9} {'no_match':>8} {'<gate':>6} "
        f"{'rank1':>6} {'margin':>7}"
    )
    lines = [header, "-" * len(header)]
    for record in records:
        lines.append(
            f"{record['error_rate']:>6} {record['markers_target']:>6} "
            f"{record['markers_left_mean']:>9} {record['markers_right_mean']:>9} "
            f"{record['n_calls']:>4} {record['accuracy']:>8} {record['fraction_assigned']:>8} "
            f"{record['fraction_ambiguous']:>9} {record['fraction_no_match']:>8} "
            f"{record['fraction_below_default_min_markers']:>6} "
            f"{record['rank1_accuracy']:>6} {record['mean_margin']:>7}"
        )
    return "\n".join(lines)


def minimum_markers_at_accuracy(records: list[dict], threshold: float, error_rate: str) -> int | None:
    """Smallest marker target whose accuracy reaches `threshold` at the given error rate."""
    for record in sorted(records, key=lambda item: int(item["markers_target"])):
        if record["error_rate"] == error_rate and float(record["accuracy"]) >= threshold:
            return int(record["markers_target"])
    return None
