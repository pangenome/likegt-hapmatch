"""Input-contract unit tests: manifest validation, FASTA reading, SV BED lookup (no bcftools)."""

from pathlib import Path

import pytest

from hapmatch.errors import InputError
from hapmatch.geometry import Window
from hapmatch.manifest import Call, read_calls, read_single_sequence
from hapmatch.pipeline import SvIntervals


def _write(path: Path, text: str) -> Path:
    path.write_text(text)
    return path


def test_read_calls_parses_rows_and_resolves_relative_paths(tmp_path: Path) -> None:
    _write(tmp_path / "hap1.fa", ">a\nACGT\n")
    _write(tmp_path / "hap2.fa", ">b\nACGT\n")
    manifest = _write(
        tmp_path / "calls.tsv",
        "locus\tchrom\tstart\tend\tsample\thap1_fasta\thap2_fasta\tsv_hap\n"
        "L1\tchr1\t101\t200\tS1\thap1.fa\thap2.fa\t2\n"
        "L2\tchr1\t301\t400\tS1\thap1.fa\thap2.fa\t\n",
    )
    calls = read_calls(manifest)
    assert [call.locus for call in calls] == ["L1", "L2"]
    assert calls[0].hap1_fasta == (tmp_path / "hap1.fa").resolve()
    assert calls[0].sv_hap == 2
    assert calls[1].sv_hap is None


def test_read_calls_rejects_a_missing_manifest(tmp_path: Path) -> None:
    with pytest.raises(InputError, match="does not exist"):
        read_calls(tmp_path / "absent.tsv")


def test_sv_intervals_reject_a_missing_bed(tmp_path: Path) -> None:
    with pytest.raises(InputError, match="does not exist"):
        SvIntervals.from_bed(tmp_path / "absent.bed")


def test_read_calls_rejects_a_missing_column(tmp_path: Path) -> None:
    manifest = _write(tmp_path / "calls.tsv", "locus\tchrom\tstart\tend\nL1\tchr1\t101\t200\n")
    with pytest.raises(InputError, match="missing required column"):
        read_calls(manifest)


def test_read_calls_rejects_an_invalid_span(tmp_path: Path) -> None:
    manifest = _write(
        tmp_path / "calls.tsv",
        "locus\tchrom\tstart\tend\tsample\thap1_fasta\thap2_fasta\nL1\tchr1\t200\t100\tS1\ta.fa\tb.fa\n",
    )
    with pytest.raises(InputError, match="invalid locus span"):
        read_calls(manifest)


def test_read_calls_rejects_unknown_columns(tmp_path: Path) -> None:
    manifest = _write(
        tmp_path / "calls.tsv",
        "locus\tchrom\tstart\tend\tsample\thap1_fasta\thap2_fasta\tcolour\n"
        "L1\tchr1\t101\t200\tS1\ta.fa\tb.fa\tred\n",
    )
    with pytest.raises(InputError, match="unsupported column"):
        read_calls(manifest)


def test_read_single_sequence_ignores_header_and_wrapping(tmp_path: Path) -> None:
    path = _write(tmp_path / "call.fa", ">record\nACGT\nacgtn\n")
    assert read_single_sequence(path) == "ACGTACGTN"


def test_read_single_sequence_rejects_multiple_records(tmp_path: Path) -> None:
    path = _write(tmp_path / "call.fa", ">a\nACGT\n>b\nACGT\n")
    with pytest.raises(InputError, match="exactly one FASTA record"):
        read_single_sequence(path)


def test_read_single_sequence_rejects_unsupported_bases(tmp_path: Path) -> None:
    path = _write(tmp_path / "call.fa", ">a\nACGTX\n")
    with pytest.raises(InputError, match="unsupported base"):
        read_single_sequence(path)


def _call(locus: str, chrom: str = "chr1", start: int = 101, end: int = 200) -> Call:
    return Call(
        locus=locus,
        chrom=chrom,
        start=start,
        end=end,
        sample="S1",
        hap1_fasta=Path("a.fa"),
        hap2_fasta=Path("b.fa"),
        sv_hap=None,
    )


def test_sv_intervals_fall_back_to_the_call_span(tmp_path: Path) -> None:
    intervals = SvIntervals.empty()
    assert intervals.locate(_call("L1", start=101, end=200)) == Window(100, 200)


def test_sv_intervals_prefer_the_named_bed_row(tmp_path: Path) -> None:
    bed = tmp_path / "sv.bed"
    bed.write_text("chr1\t150\t180\tL1\nchr1\t0\t1000\tL2\n")
    intervals = SvIntervals.from_bed(bed)
    assert intervals.locate(_call("L1")) == Window(150, 180)
    # No name match: the first overlapping interval wins.
    assert intervals.locate(_call("L3")) == Window(150, 180)


def test_sv_intervals_rejects_a_bed_row_on_another_contig(tmp_path: Path) -> None:
    bed = tmp_path / "sv.bed"
    bed.write_text("chr2\t150\t180\tL1\n")
    intervals = SvIntervals.from_bed(bed)
    with pytest.raises(InputError, match="is on 'chr2'"):
        intervals.locate(_call("L1"))
