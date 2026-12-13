#!/usr/bin/env python3
"""Cut one locus region out of a stream of `vg paths -F` haplotype FASTA records.

The HPRC graphs store each haplotype as its own assembly contigs, named
`SAMPLE#HAP#CONTIG#START` and split into fragments, so a region of the reference is reached by
anchor matching rather than by coordinate: every anchor is a k-mer of the reference region, and
the region's offset inside a haplotype record is the position where the anchors land, minus
where they start in the reference. Anchors covered by a variant in that haplotype simply do not
match; the remaining ones agree, and the record is rejected unless enough of them do.

This is how the panel records for `--panel-fasta` are produced: one FASTA per (sample,
haplotype), holding that haplotype's sequence over the region in its own frame.

    vg paths -F -x hprc-v2.1-mc-grch38.gbz -p paths.txt \\
      | python slice_region.py --reference GRCh38.fa --chrom chr7 \\
            --start 48100000 --end 48800000 --out-dir haplotypes

`--start`/`--end` are 0-based half-open. Writes `<out>/<sample>.hap<hap>.fa` plus
`<out>/slices.tsv` (one row per record: path, anchors matched, offset spread, sequence length).
"""

import argparse
import sys
from pathlib import Path

import pysam

ANCHOR_LENGTH = 60
ANCHOR_SPACING = 10000
MIN_AGREEMENT = 0.5
# A haplotype's own indels shift the reference offsets inside it, so interior anchors are matched
# within this window around where the framing predicts them (700 kb of human sequence drifts by
# a few hundred bp; this is far below any structural difference we would want to mask).
DRIFT_TOLERANCE = 2000
# How many anchors from each end are tried before giving up on that end.
END_PROBES = 5
# A haplotype may carry indels over the region, but not 2% of it; that would be a mis-located
# region (or a fragmentation break) rather than the same region.
MAX_LENGTH_SKEW = 0.02


def read_fasta(handle):
    """Yield (name, sequence) from a FASTA stream, uppercased, without loading the file."""
    name = None
    chunks: list[str] = []
    for line in handle:
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if name is not None:
                yield name, "".join(chunks).upper()
            name = line[1:]
            chunks = []
        else:
            chunks.append(line)
    if name is not None:
        yield name, "".join(chunks).upper()


def anchors(reference: str) -> list[tuple[int, str]]:
    """(offset in region, k-mer) pairs, skipping k-mers with lowercase/ambiguous bases."""
    found = []
    for offset in range(0, len(reference) - ANCHOR_LENGTH + 1, ANCHOR_SPACING):
        kmer = reference[offset : offset + ANCHOR_LENGTH]
        if set(kmer) <= {"A", "C", "G", "T"}:
            found.append((offset, kmer))
    if not found:
        raise SystemExit(f"no unambiguous {ANCHOR_LENGTH}-mer anchors in the reference region")
    return found


def locate(sequence: str, anchor_list: list[tuple[int, str]], region_length: int) -> tuple[int, int, int] | None:
    """The region's [start, end) inside `sequence`, pinned by the anchors at its two ends.

    The start is taken from the first anchor that matches at the top of the region, the end from
    the last one that matches at the bottom, so the framing is exact at both ends and the
    haplotype's own indels live in between. Interior anchors then have to support the framing:
    at least `MIN_AGREEMENT` of them must be found where it predicts them. Returns
    (start, end, anchors_matched) or None.
    """
    start = None
    for offset, kmer in anchor_list[:END_PROBES]:
        position = sequence.find(kmer)
        if position >= 0:
            start = position - offset
            break
    if start is None or start < 0:
        return None
    end = None
    for offset, kmer in reversed(anchor_list[-END_PROBES:]):
        position = sequence.rfind(kmer)
        if position >= 0:
            end = position + region_length - offset
            break
    if end is None:
        return None
    if abs((end - start) - region_length) > MAX_LENGTH_SKEW * region_length:
        return None
    matched = 0
    for offset, kmer in anchor_list:
        centre = start + offset
        window_start = max(0, centre - DRIFT_TOLERANCE)
        if sequence.find(kmer, window_start, centre + DRIFT_TOLERANCE + len(kmer)) >= 0:
            matched += 1
    if matched < MIN_AGREEMENT * len(anchor_list) or matched < 3:
        return None
    return start, end, matched


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="slice_region.py", description=__doc__.splitlines()[0])
    parser.add_argument("--reference", required=True, type=Path, help="reference FASTA (indexed)")
    parser.add_argument("--chrom", required=True, help="contig of the region, e.g. chr7")
    parser.add_argument("--start", required=True, type=int, help="0-based start of the region")
    parser.add_argument("--end", required=True, type=int, help="0-based end of the region (exclusive)")
    parser.add_argument("--out-dir", required=True, type=Path, help="output directory for the records")
    parser.add_argument(
        "--fasta",
        type=Path,
        default=None,
        help="read FASTA records from this file instead of stdin",
    )
    args = parser.parse_args(argv)

    with pysam.FastaFile(str(args.reference)) as reference:
        region = reference.fetch(args.chrom, args.start, args.end).upper()
    if len(region) != args.end - args.start:
        raise SystemExit(f"reference fetch returned {len(region)} bp, expected {args.end - args.start}")
    anchor_list = anchors(region)

    args.out_dir.mkdir(parents=True, exist_ok=True)
    handle = args.fasta.open() if args.fasta is not None else sys.stdin
    rows = []
    try:
        for name, sequence in read_fasta(handle):
            fields = name.split("#")
            if len(fields) < 3:
                print(f"slice_region: skipping {name!r} (not a haplotype path name)", file=sys.stderr)
                continue
            sample, haplotype = fields[0], fields[1]
            located = locate(sequence, anchor_list, len(region))
            if located is None:
                print(f"slice_region: no anchor agreement in {name!r}", file=sys.stderr)
                continue
            start_in_record, end_in_record, matched = located
            if end_in_record > len(sequence):
                print(
                    f"slice_region: {name!r} ends before the region "
                    f"({end_in_record} > {len(sequence)})",
                    file=sys.stderr,
                )
                continue
            sliced = sequence[start_in_record:end_in_record]
            target = args.out_dir / f"{sample}.hap{haplotype}.fa"
            with target.open("w") as out:
                out.write(f">{sample}#{haplotype}#{args.chrom}:{args.start}-{args.end}\n")
                for start in range(0, len(sliced), 60):
                    out.write(sliced[start : start + 60] + "\n")
            rows.append(
                (name, sample, haplotype, start_in_record, end_in_record, matched, len(sliced))
            )
    finally:
        if args.fasta is not None:
            handle.close()

    with (args.out_dir / "slices.tsv").open("w") as out:
        out.write("path\tsample\thap\tstart_in_record\tend_in_record\tanchors_matched\tlength\n")
        for row in rows:
            out.write("\t".join(str(value) for value in row) + "\n")
    print(
        f"slice_region: wrote {len(rows)} haplotype records over {args.chrom}:{args.start}-{args.end} "
        f"to {args.out_dir}",
        file=sys.stderr,
    )
    return 0 if rows else 1


if __name__ == "__main__":
    sys.exit(main())
