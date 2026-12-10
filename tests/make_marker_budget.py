"""Generate `analysis/marker_budget.csv`, the accuracy-vs-marker-count curve.

Run from the repository root (needs `bcftools` on PATH):

    python tests/make_marker_budget.py            # writes analysis/marker_budget.csv
    python tests/make_marker_budget.py --print    # also show the table

tests/test_marker_budget.py runs the same curve and asserts that the committed CSV is what the
code produces, so the file cannot drift away from the code.
"""

import argparse
import sys
import tempfile
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from tests.marker_budget import (
    ERROR_RATES,
    REPLICATES_PER_POINT,
    format_table,
    minimum_markers_at_accuracy,
    run_marker_budget,
    write_csv,
)

DEFAULT_OUTPUT = REPO_ROOT / "analysis" / "marker_budget.csv"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUTPUT, help=f"CSV path (default: {DEFAULT_OUTPUT})")
    parser.add_argument(
        "--replicates",
        type=int,
        default=REPLICATES_PER_POINT,
        help=f"simulated calls per (density, error rate) point (default: {REPLICATES_PER_POINT})",
    )
    parser.add_argument("--print", action="store_true", dest="show", help="print the table after writing")
    args = parser.parse_args(argv)

    with tempfile.TemporaryDirectory() as scratch:
        records = run_marker_budget(Path(scratch) / "marker_budget", replicates=args.replicates)
    write_csv(args.out, records)
    if args.show:
        print(format_table(records))
    print(f"wrote {args.out} ({len(records)} rows)")
    for error_rate in ERROR_RATES:
        needed = minimum_markers_at_accuracy(records, 0.95, f"{error_rate:.3f}")
        print(f"error {error_rate:.3%}: >=95% accuracy from {needed} informative sites per flank")
    return 0


if __name__ == "__main__":
    sys.exit(main())
