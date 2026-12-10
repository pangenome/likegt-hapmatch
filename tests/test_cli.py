"""CLI tests on the committed `example/` dataset: end-to-end output, statuses, determinism.

Every run here needs `bcftools` on PATH; the missing-bcftools case is checked separately with a
PATH that hides it.
"""

import json
import subprocess
import sys
from pathlib import Path

import pytest

from hapmatch.cli import main
from hapmatch.report import COLUMNS

REPO_ROOT = Path(__file__).resolve().parent.parent
HEADER = "\t".join(COLUMNS)


def run_cli(*args: str, env: dict[str, str] | None = None) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, "-m", "hapmatch", *args],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )


def example_args(out: Path, *extra: str) -> list[str]:
    return [
        "--calls",
        "example/calls.tsv",
        "--panel",
        "example/panel.vcf.gz",
        "--ref",
        "example/ref.fa",
        "--out",
        str(out),
        *extra,
    ]


def read_rows(path: Path) -> list[dict[str, str]]:
    lines = path.read_text().splitlines()
    assert lines[0] == HEADER
    header = lines[0].split("\t")
    return [dict(zip(header, line.split("\t"))) for line in lines[1:]]


def test_example_dataset_runs_out_of_the_box(tmp_path: Path) -> None:
    completed = run_cli(*example_args(tmp_path / "out"))
    assert completed.returncode == 0, completed.stderr

    rows = read_rows(tmp_path / "out.tsv")
    assert [row["locus"] for row in rows] == ["demo_locus1", "demo_locus2", "demo_locus3"]
    by_locus = {row["locus"]: row for row in rows}

    assigned = by_locus["demo_locus1"]
    assert assigned["status"] == "ASSIGNED"
    assert (assigned["hap1_panel"], assigned["hap2_panel"]) == ("2", "1")
    assert assigned["sv_allele_on_panel_hap"] == "2"
    assert assigned["flank_agree"] == "true"
    assert float(assigned["id_total_best"]) > 0.98
    assert int(assigned["n_markers_left"]) >= 10
    assert int(assigned["n_markers_right"]) >= 10

    mismatched = by_locus["demo_locus2"]
    assert mismatched["status"] in {"NO_MATCH", "AMBIGUOUS"}

    absent = by_locus["demo_locus3"]
    assert absent["status"] == "OUT_OF_PANEL"
    assert absent["hap1_panel"] == "NA"
    assert absent["sv_allele_on_panel_hap"] == "NA"

    summary = json.loads((tmp_path / "out.summary.json").read_text())
    assert summary["n_rows"] == 3
    assert summary["counts_by_status"] == {
        "ASSIGNED": 1,
        "AMBIGUOUS": 0,
        "NO_MATCH": 1,
        "OUT_OF_PANEL": 1,
        "LOW_MARKERS": 0,
    }
    assert summary["identity_total_best"]["n"] == 2
    assert summary["per_locus_failure_counts"] == {
        "demo_locus2": {"NO_MATCH": 1},
        "demo_locus3": {"OUT_OF_PANEL": 1},
    }
    assert summary["args"]["metric"] == "edit-distance"


def test_two_runs_are_byte_identical(tmp_path: Path) -> None:
    first = run_cli(*example_args(tmp_path / "first"))
    second = run_cli(*example_args(tmp_path / "second"))
    assert first.returncode == 0, first.stderr
    assert second.returncode == 0, second.stderr
    for suffix in (".tsv", ".summary.json"):
        assert (tmp_path / f"first{suffix}").read_bytes() == (tmp_path / f"second{suffix}").read_bytes()


def test_no_trailing_whitespace_in_output(tmp_path: Path) -> None:
    assert run_cli(*example_args(tmp_path / "out")).returncode == 0
    for line in (tmp_path / "out.tsv").read_text().splitlines():
        assert line == line.rstrip()


def test_missing_bcftools_reports_a_clear_error(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    empty_dir = tmp_path / "empty-bin"
    empty_dir.mkdir()
    monkeypatch.setenv("PATH", str(empty_dir))
    exit_code = main(example_args(tmp_path / "out"))
    captured = capsys.readouterr()
    assert exit_code == 2
    assert "bcftools not found on PATH" in captured.err


def test_identity_threshold_rejects_a_good_call(tmp_path: Path) -> None:
    completed = run_cli(*example_args(tmp_path / "out", "--identity", "0.9999"))
    assert completed.returncode == 0, completed.stderr
    rows = {row["locus"]: row for row in read_rows(tmp_path / "out.tsv")}
    assert rows["demo_locus1"]["status"] == "NO_MATCH"
    assert "identity_below_min" in rows["demo_locus1"]["note"]


def test_min_markers_too_high_reports_low_markers(tmp_path: Path) -> None:
    completed = run_cli(*example_args(tmp_path / "out", "--min-markers", "100000"))
    assert completed.returncode == 0, completed.stderr
    rows = read_rows(tmp_path / "out.tsv")
    for row in rows:
        if row["locus"] == "demo_locus3":
            assert row["status"] == "OUT_OF_PANEL"
        else:
            assert row["status"] == "LOW_MARKERS"
            assert "low_markers(left=" in row["note"]


def test_an_sv_bed_masks_the_interval_it_names(tmp_path: Path) -> None:
    bed = tmp_path / "sv.bed"
    bed.write_text("demo1\t36000\t46000\tdemo_locus1\n")
    completed = run_cli(*example_args(tmp_path / "out", "--sv-bed", str(bed)))
    assert completed.returncode == 0, completed.stderr
    rows = {row["locus"]: row for row in read_rows(tmp_path / "out.tsv")}
    assert rows["demo_locus1"]["status"] == "ASSIGNED"
    # demo_locus2 has no BED row of its own and no overlapping interval beyond the default span.
    assert rows["demo_locus2"]["status"] in {"NO_MATCH", "AMBIGUOUS"}


def test_sv_bed_outside_the_margin_is_rejected(tmp_path: Path) -> None:
    bed = tmp_path / "sv.bed"
    bed.write_text("demo1\t0\t46000\tdemo_locus1\n")
    completed = run_cli(*example_args(tmp_path / "out", "--sv-bed", str(bed), "--margin", "1000"))
    assert completed.returncode == 2
    assert "reaches beyond the extracted region" in completed.stderr


def test_unphased_panel_is_rejected_with_a_clear_error(tmp_path: Path) -> None:
    import pysam

    unphased = tmp_path / "unphased.vcf.gz"
    with pysam.VariantFile(str(REPO_ROOT / "example" / "panel.vcf.gz")) as source, pysam.VariantFile(
        str(unphased), "wz", header=source.header
    ) as sink:
        for record in source:
            for sample in source.header.samples:
                record.samples[sample].phased = False
            sink.write(record)
    pysam.tabix_index(str(unphased), preset="vcf", force=True)

    completed = run_cli(
        "--calls",
        "example/calls.tsv",
        "--panel",
        str(unphased),
        "--ref",
        "example/ref.fa",
        "--out",
        str(tmp_path / "out"),
    )
    assert completed.returncode == 2
    assert "unphased heterozygous panel genotype" in completed.stderr
