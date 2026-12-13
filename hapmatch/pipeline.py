"""Batch pipeline: manifest in, assignment rows out.

Per (locus, sample) row (SPEC section 4): extract the region, build both panel haplotypes (from
the phased VCF via `bcftools consensus`, or straight from `--panel-fasta`), split into left
flank / masked SV interval / right flank, score both assignments, decide, emit one row. Failures
are values (OUT_OF_PANEL, LOW_MARKERS, NO_MATCH, AMBIGUOUS), not exceptions.

The geometry, scoring, decision and output are the same code for both panel modes; only how the
two panel haplotype sequences and their informative sites are obtained differs
(`hapmatch.haplotypes`).
"""

from dataclasses import dataclass
from pathlib import Path

from hapmatch.assign import (
    LOW_MARKERS,
    OUT_OF_PANEL,
    Assignment,
    Thresholds,
    assign,
)
from hapmatch.errors import InputError
from hapmatch.geometry import LocusGeometry, Window, build_geometry, locus_region
from hapmatch.haplotypes import HAPLOTYPES, PanelHaplotypes, PanelSource, open_panel_source
from hapmatch.manifest import Call, read_calls, read_single_sequence
from hapmatch.reference import Reference

NOT_AVAILABLE = "NA"


@dataclass(frozen=True)
class RunConfig:
    """All inputs and thresholds of one hapmatch run.

    Exactly one of `panel` (phased panel VCF) and `panel_fasta` (TSV of panel haplotype FASTAs)
    must be given; `run` refuses anything else (SPEC section 3).
    """

    calls: Path
    reference: Path
    out: Path
    panel: Path | None = None
    panel_fasta: Path | None = None
    sv_bed: Path | None = None
    margin: int = 20000
    identity: float = 0.98
    margin_min: float = 0.002
    min_markers: int = 10
    # Diagnostic only: score the masked SV interval instead of excluding it. Used by the
    # flank-masking-necessity test; the CLI does not expose it.
    include_sv_in_score: bool = False


@dataclass(frozen=True)
class ResultRow:
    """One output row of `<out>.tsv`."""

    locus: str
    chrom: str
    sample: str
    status: str
    hap1_panel: str
    hap2_panel: str
    id_left_best: str
    id_right_best: str
    id_total_best: str
    margin: str
    flank_agree: str
    n_markers_left: str
    n_markers_right: str
    sv_allele_on_panel_hap: str
    note: str


def run(config: RunConfig) -> list[ResultRow]:
    """Execute a whole manifest and write `<out>.tsv` plus `<out>.summary.json`."""
    from hapmatch.report import write_summary, write_tsv

    calls = read_calls(config.calls)
    sv_intervals = SvIntervals.from_bed(config.sv_bed) if config.sv_bed else SvIntervals.empty()
    thresholds = Thresholds(identity=config.identity, margin_min=config.margin_min)

    rows: list[ResultRow] = []
    with Reference(config.reference) as reference, open_panel_source(
        config.panel, config.panel_fasta, reference
    ) as source:
        for call in calls:
            rows.append(_process(call, source, reference, sv_intervals, config, thresholds))

    write_tsv(config.out, rows)
    write_summary(config.out, rows, config)
    return rows


def _process(
    call: Call,
    source: PanelSource,
    reference: Reference,
    sv_intervals: "SvIntervals",
    config: RunConfig,
    thresholds: Thresholds,
) -> ResultRow:
    if not source.has_sample(call.sample):
        return _row(call, OUT_OF_PANEL, assignment=None, note="out_of_panel")

    sv = sv_intervals.locate(call)
    contig_length = reference.contig_length(call.chrom)
    if sv.start < call.start - 1 - config.margin or sv.end > call.end + config.margin:
        raise InputError(
            f"{call.locus}/{call.sample}: masked interval {call.chrom}:{sv.start}-{sv.end} (0-based) "
            f"reaches beyond the extracted region {call.start - config.margin}..{call.end + config.margin}; "
            "the call haplotype is framed by --margin, so a mask outside it cannot be scored"
        )

    region = locus_region(
        start=call.start,
        end=call.end,
        sv=sv,
        contig_length=contig_length,
        margin=config.margin,
    )
    haplotypes = source.locus(call.chrom, region, call.sample)

    def scan(window: Window):
        result = haplotypes.scan(window)
        if result.n_unphased_het > 0:
            raise InputError(
                f"{call.locus}/{call.sample}: {result.n_unphased_het} unphased heterozygous panel "
                f"genotype(s) in {call.chrom}:{window.start + 1}-{window.end}; hapmatch needs "
                "phased panel haplotypes (phase with SHAPEIT/EAGLE, or use a phased panel)"
            )
        return result

    geometry_result = build_geometry(
        region=region,
        sv=sv,
        min_markers=config.min_markers,
        scan=scan,
    )
    n_left, n_right = geometry_result.n_markers_left, geometry_result.n_markers_right
    geometry = geometry_result.geometry
    if geometry is None:
        return _row(
            call,
            LOW_MARKERS,
            assignment=None,
            note=f"low_markers(left={n_left},right={n_right},min={config.min_markers})",
            n_markers=(n_left, n_right),
        )

    call_sequences = (
        read_single_sequence(call.hap1_fasta),
        read_single_sequence(call.hap2_fasta),
    )
    required = geometry.left_length + geometry.right_length
    for index, sequence in enumerate(call_sequences, start=1):
        if len(sequence) < required:
            raise InputError(
                f"{call.locus}/{call.sample}: call haplotype {index} is {len(sequence)} bp but "
                f"must span at least the two flanks ({required} bp) around "
                f"{call.chrom}:{call.start}-{call.end}"
            )

    if config.include_sv_in_score:
        assignment = _score_masked_sv_interval(haplotypes, geometry, call_sequences, thresholds)
    else:
        assignment = _score_flanks(haplotypes, geometry, call_sequences, thresholds)

    return _row(
        call,
        assignment.status,
        assignment=assignment,
        note=assignment.note,
        n_markers=(n_left, n_right),
    )


def _score_flanks(
    haplotypes: PanelHaplotypes,
    geometry: LocusGeometry,
    call_sequences: tuple[str, str],
    thresholds: Thresholds,
) -> Assignment:
    """Normal mode: score left and right flanks only; the SV interval is never scored."""
    left_length = geometry.left_length
    right_length = geometry.right_length
    call_left = tuple(sequence[:left_length] for sequence in call_sequences)
    call_right = tuple(sequence[len(sequence) - right_length :] for sequence in call_sequences)
    return assign(
        call_left,
        call_right,
        haplotypes.sequences(geometry.left),
        haplotypes.sequences(geometry.right),
        thresholds,
    )


def _score_masked_sv_interval(
    haplotypes: PanelHaplotypes,
    geometry: LocusGeometry,
    call_sequences: tuple[str, str],
    thresholds: Thresholds,
) -> Assignment:
    """Diagnostic mode: score the whole region, SV interval included, as a single block.

    The block is passed as both flanks, so the reported flank identities and `id_total_best` are
    the whole-block identities. Only tests use this; the CLI never scores the SV interval.
    """
    whole_region = {
        haplotype: "".join(
            haplotypes.sequences(window)[haplotype]
            for window in (geometry.left, geometry.sv, geometry.right)
        )
        for haplotype in HAPLOTYPES
    }
    return assign(call_sequences, call_sequences, whole_region, whole_region, thresholds)


def _row(
    call: Call,
    status: str,
    *,
    assignment: Assignment | None,
    note: str,
    n_markers: tuple[int, int] | None = None,
) -> ResultRow:
    if assignment is None:
        return ResultRow(
            locus=call.locus,
            chrom=call.chrom,
            sample=call.sample,
            status=status,
            hap1_panel=NOT_AVAILABLE,
            hap2_panel=NOT_AVAILABLE,
            id_left_best=NOT_AVAILABLE,
            id_right_best=NOT_AVAILABLE,
            id_total_best=NOT_AVAILABLE,
            margin=NOT_AVAILABLE,
            flank_agree=NOT_AVAILABLE,
            n_markers_left=NOT_AVAILABLE if n_markers is None else str(n_markers[0]),
            n_markers_right=NOT_AVAILABLE if n_markers is None else str(n_markers[1]),
            sv_allele_on_panel_hap=NOT_AVAILABLE,
            note=note,
        )
    sv_allele_on_panel_hap = NOT_AVAILABLE
    if call.sv_hap is not None:
        sv_allele_on_panel_hap = str(assignment.panel_haplotype_for_call_haplotype(call.sv_hap))
    return ResultRow(
        locus=call.locus,
        chrom=call.chrom,
        sample=call.sample,
        status=status,
        hap1_panel=str(assignment.hap1_panel),
        hap2_panel=str(assignment.hap2_panel),
        id_left_best=f"{assignment.id_left:.6f}",
        id_right_best=f"{assignment.id_right:.6f}",
        id_total_best=f"{assignment.id_total:.6f}",
        margin=f"{assignment.margin:.6f}",
        flank_agree="true" if assignment.flank_agree else "false",
        n_markers_left=str(n_markers[0]),
        n_markers_right=str(n_markers[1]),
        sv_allele_on_panel_hap=sv_allele_on_panel_hap,
        note=note,
    )


class SvIntervals:
    """The `--sv-bed` intervals to mask, or the call spans when no BED is given."""

    def __init__(
        self, intervals: dict[str, tuple[str, Window]], by_locus: dict[str, tuple[str, Window]]
    ) -> None:
        self._intervals = intervals
        self._by_locus = by_locus

    @classmethod
    def empty(cls) -> "SvIntervals":
        return cls({}, {})

    @classmethod
    def from_bed(cls, path: Path) -> "SvIntervals":
        """Read a BED (0-based half-open; name column optional) of intervals to mask."""
        path = Path(path)
        if not path.exists():
            raise InputError(f"{path}: --sv-bed file does not exist")
        by_locus: dict[str, tuple[str, Window]] = {}
        ordered: dict[str, tuple[str, Window]] = {}
        with path.open("r") as handle:
            for line_no, line in enumerate(handle, start=1):
                line = line.strip()
                if not line or line.startswith(("#", "track", "browser")):
                    continue
                fields = line.split("\t")
                if len(fields) < 3:
                    raise InputError(f"{path}:{line_no}: BED row needs at least chrom, start, end")
                chrom, start_text, end_text = fields[0], fields[1], fields[2]
                try:
                    start, end = int(start_text), int(end_text)
                except ValueError:
                    raise InputError(f"{path}:{line_no}: BED start/end must be integers") from None
                window = Window(max(0, start), max(max(0, start), end))
                if len(fields) >= 4 and fields[3]:
                    by_locus.setdefault(fields[3], (chrom, window))
                key = f"{chrom}:{window.start}-{window.end}"
                ordered.setdefault(key, (chrom, window))
        return cls(ordered, by_locus)

    def locate(self, call: Call) -> Window:
        """Masked interval for `call`: BED name match, else first overlapping BED row, else span."""
        named = self._by_locus.get(call.locus)
        if named is not None:
            if named[0] != call.chrom:
                raise InputError(
                    f"--sv-bed locus {call.locus!r} is on {named[0]!r} but the manifest row is on "
                    f"{call.chrom!r}"
                )
            return named[1]
        for chrom, window in self._intervals.values():
            if chrom == call.chrom and window.start < call.end and window.end > call.start - 1:
                return window
        return Window(call.start - 1, call.end)
