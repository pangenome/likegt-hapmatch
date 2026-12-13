"""Output writers: `<out>.tsv` and `<out>.summary.json` (SPEC section 6).

Both files are byte-identical between runs on the same input: rows follow manifest order,
floats are formatted with a fixed precision, and the summary has no timestamps and sorted keys.
"""

import json
from pathlib import Path

import numpy as np

from hapmatch.assign import ASSIGNED, STATUSES
from hapmatch.pipeline import NOT_AVAILABLE, ResultRow, RunConfig

COLUMNS = (
    "locus",
    "chrom",
    "sample",
    "status",
    "hap1_panel",
    "hap2_panel",
    "id_left_best",
    "id_right_best",
    "id_total_best",
    "margin",
    "flank_agree",
    "n_markers_left",
    "n_markers_right",
    "sv_allele_on_panel_hap",
    "note",
)

SUMMARY_SUFFIX = ".summary.json"
TSV_SUFFIX = ".tsv"
VCF_MODE = "panel"
PANEL_FASTA_MODE = "panel-fasta"


def write_tsv(out: Path, rows: list[ResultRow]) -> Path:
    """Write one header line plus one line per (locus, sample)."""
    path = Path(f"{out}{TSV_SUFFIX}")
    with path.open("w", newline="") as handle:
        handle.write("\t".join(COLUMNS) + "\n")
        for row in rows:
            handle.write("\t".join(getattr(row, column) for column in COLUMNS) + "\n")
    return path


def write_summary(out: Path, rows: list[ResultRow], config: RunConfig) -> Path:
    """Write counts by status, the identity distribution and per-locus failure counts."""
    path = Path(f"{out}{SUMMARY_SUFFIX}")
    identities = [float(row.id_total_best) for row in rows if row.id_total_best != NOT_AVAILABLE]
    summary = {
        "n_rows": len(rows),
        "counts_by_status": {status: _count(rows, status) for status in STATUSES},
        "identity_total_best": _distribution(identities),
        "per_locus_failure_counts": _failure_counts(rows),
        "args": {
            "margin": config.margin,
            "identity": config.identity,
            "margin_min": config.margin_min,
            "min_markers": config.min_markers,
            "metric": "edit-distance",
            "panel_mode": PANEL_FASTA_MODE if config.panel_fasta is not None else VCF_MODE,
            "score_sv_interval": config.include_sv_in_score,
        },
    }
    with path.open("w") as handle:
        json.dump(summary, handle, indent=2, sort_keys=True)
        handle.write("\n")
    return path


def _count(rows: list[ResultRow], status: str) -> int:
    return sum(1 for row in rows if row.status == status)


def _distribution(values: list[float]) -> dict[str, float | int | None]:
    if not values:
        return {"n": 0, "min": None, "q05": None, "median": None, "mean": None, "max": None}
    array = np.asarray(values, dtype=float)
    return {
        "n": int(array.size),
        "min": _rounded(float(array.min())),
        "q05": _rounded(float(np.quantile(array, 0.05))),
        "median": _rounded(float(np.median(array))),
        "mean": _rounded(float(array.mean())),
        "max": _rounded(float(array.max())),
    }


def _rounded(value: float) -> float:
    return round(value, 6)


def _failure_counts(rows: list[ResultRow]) -> dict[str, dict[str, int]]:
    """Non-ASSIGNED rows per locus, keyed by status."""
    failures: dict[str, dict[str, int]] = {}
    for row in rows:
        if row.status == ASSIGNED:
            continue
        per_status = failures.setdefault(row.locus, {})
        per_status[row.status] = per_status.get(row.status, 0) + 1
    return failures
