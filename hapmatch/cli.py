"""`hapmatch` command line entry point."""

import argparse
import sys
from pathlib import Path

from hapmatch import __version__
from hapmatch.errors import HapmatchError
from hapmatch.pipeline import RunConfig, run


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="hapmatch",
        description=(
            "Assign LIKE-GT call haplotype sequences to the two phased panel haplotypes of the "
            "same individual (one bit per call haplotype). Refuses instead of guessing."
        ),
    )
    parser.add_argument("--calls", required=True, type=Path, help="TSV manifest, one row per (locus, sample)")
    panel_group = parser.add_mutually_exclusive_group(required=True)
    panel_group.add_argument(
        "--panel",
        type=Path,
        help="phased panel VCF (.vcf.gz, indexed); builds panel haplotypes with bcftools consensus",
    )
    panel_group.add_argument(
        "--panel-fasta",
        type=Path,
        dest="panel_fasta",
        help="TSV 'sample hap fasta' of panel haplotype sequences over the locus region; no VCF needed",
    )
    parser.add_argument("--ref", required=True, type=Path, dest="reference", help="reference FASTA (indexed)")
    parser.add_argument("--out", required=True, type=Path, help="output prefix; writes <out>.tsv and <out>.summary.json")
    parser.add_argument("--sv-bed", type=Path, default=None, help="BED of intervals to mask (default: start..end from --calls)")
    parser.add_argument("--margin", type=int, default=20000, help="flanking bp beyond the locus (default: 20000)")
    parser.add_argument("--identity", type=float, default=0.98, help="minimum identity to accept a match (default: 0.98)")
    parser.add_argument(
        "--margin-min",
        type=float,
        default=0.002,
        help="required margin between best and second-best assignment (default: 0.002)",
    )
    parser.add_argument(
        "--min-markers",
        type=int,
        default=10,
        help="informative panel sites required per flank; widen flanks, else LOW_MARKERS (default: 10)",
    )
    parser.add_argument("--version", action="version", version=f"hapmatch {__version__}")
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    config = RunConfig(
        calls=args.calls,
        panel=args.panel,
        panel_fasta=args.panel_fasta,
        reference=args.reference,
        out=args.out,
        sv_bed=args.sv_bed,
        margin=args.margin,
        identity=args.identity,
        margin_min=args.margin_min,
        min_markers=args.min_markers,
    )
    if not 0.0 <= config.identity <= 1.0:
        parser.error("--identity must be within [0, 1]")
    if config.margin < 0:
        parser.error("--margin must be >= 0")
    if config.margin_min < 0:
        parser.error("--margin-min must be >= 0")
    if config.min_markers < 0:
        parser.error("--min-markers must be >= 0")
    try:
        rows = run(config)
    except HapmatchError as exc:
        print(f"hapmatch: error: {exc}", file=sys.stderr)
        return 2
    print(f"hapmatch: wrote {config.out}.tsv and {config.out}.summary.json ({len(rows)} rows)", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
