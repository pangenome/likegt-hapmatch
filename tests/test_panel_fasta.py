"""SPEC section 3 - the second panel input mode, `--panel-fasta`, and its equivalence to `--panel`.

The VCF mode needs a phased panel VCF dense enough to carry the flanks; the panel-fasta mode takes
the panel haplotype sequences from wherever they were produced (assemblies, graph paths, a phasing
pipeline). Everything downstream must be the same code, so given equivalent inputs the two modes
must produce identical rows. On a SNP-only panel "equivalent" is exact: a site where a sample's two
consensus haplotypes differ is a record the sample is heterozygous at, so the informative-site
counts agree too.

The region a panel-fasta TSV covers is the call's `chrom:(start - margin)..(end + margin)` frame,
which the TSV cannot name (it has no locus column). A manifest that frames two different regions is
therefore refused instead of scored against the wrong frame - that is the two-region test here.
"""

import json
import random
import shutil
from pathlib import Path

import pytest

from hapmatch.cli import main
from hapmatch.errors import InputError
from hapmatch.geometry import Window
from hapmatch.panel_fasta import PanelFasta
from hapmatch.pipeline import RunConfig, run
from tests.harness import CHROM, REALISTIC_GRID, SAMPLES, run_manifest
from tests.synthdata import (
    CallSimulator,
    SimulatedCall,
    SyntheticPanel,
    write_fasta,
    write_manifest,
    write_panel_fasta_tsv,
)

REPO_ROOT = Path(__file__).resolve().parent.parent
ERROR_RATE = 0.001
SV_SIZE = 1000


def _one_region_calls(
    simulator: CallSimulator, directory: Path, samples: tuple[str, ...] = SAMPLES
) -> tuple[dict[str, SimulatedCall], Window]:
    """One simulated call per sample at the same locus window, plus that window's region."""
    window = REALISTIC_GRID.window_locus(0)
    region = Window(window.start - 1 - REALISTIC_GRID.margin, window.end + REALISTIC_GRID.margin)
    simulator.set_output_directory(directory)
    calls: dict[str, SimulatedCall] = {}
    for index, sample in enumerate(samples):
        call = simulator.simulate(
            locus=f"shared_locus_{sample}",
            start=window.start,
            end=window.end,
            sv=window.sv,
            sample=sample,
            sv_size=SV_SIZE,
            sv_kind="deletion" if index % 2 == 0 else "insertion",
            error_rate=ERROR_RATE,
            rng=random.Random(f"panel-fasta-{sample}"),
            sv_on_haplotype=1 + index % 2,
        )
        calls[call.locus] = call
    return calls, region


def _run_both_modes(
    tmp_path: Path,
    panel: SyntheticPanel,
    calls: dict[str, SimulatedCall],
    panel_fasta: Path,
    **kwargs: object,
) -> tuple[Path, Path]:
    """Run the same manifest in both panel modes; return the two output prefixes."""
    run_manifest(tmp_path / "vcf", panel, calls, grid=REALISTIC_GRID, **kwargs)
    run_manifest(
        tmp_path / "fasta",
        panel,
        calls,
        grid=REALISTIC_GRID,
        panel_fasta=panel_fasta,
        **kwargs,
    )
    return tmp_path / "vcf" / "out", tmp_path / "fasta" / "out"


def _replace_fasta(path: Path, row_index: int, fasta: Path) -> None:
    """Point one data row of a panel-fasta TSV at a different FASTA."""
    lines = path.read_text().splitlines()
    sample, haplotype, _ = lines[row_index].split("\t")
    lines[row_index] = f"{sample}\t{haplotype}\t{fasta}"
    path.write_text("\n".join(lines) + "\n")


def test_panel_fasta_reproduces_the_vcf_mode_rows(
    tmp_path: Path, realistic_panel: SyntheticPanel, realistic_simulator: CallSimulator
) -> None:
    calls, region = _one_region_calls(realistic_simulator, tmp_path / "calls")
    panel_fasta = write_panel_fasta_tsv(tmp_path / "panel_fasta.tsv", realistic_panel, region)

    vcf_out, fasta_out = _run_both_modes(tmp_path, realistic_panel, calls, panel_fasta)

    assert fasta_out.with_suffix(".tsv").read_bytes() == vcf_out.with_suffix(".tsv").read_bytes()
    vcf_summary = json.loads(vcf_out.with_suffix(".summary.json").read_text())
    fasta_summary = json.loads(fasta_out.with_suffix(".summary.json").read_text())
    assert (vcf_summary["args"]["panel_mode"], fasta_summary["args"]["panel_mode"]) == (
        "panel",
        "panel-fasta",
    )
    del vcf_summary["args"]["panel_mode"]
    del fasta_summary["args"]["panel_mode"]
    assert fasta_summary == vcf_summary


def test_panel_fasta_reproduces_a_low_markers_row(
    tmp_path: Path, realistic_panel: SyntheticPanel, realistic_simulator: CallSimulator
) -> None:
    calls, region = _one_region_calls(realistic_simulator, tmp_path / "calls", samples=SAMPLES[:1])
    panel_fasta = write_panel_fasta_tsv(tmp_path / "panel_fasta.tsv", realistic_panel, region)

    vcf_out, fasta_out = _run_both_modes(
        tmp_path, realistic_panel, calls, panel_fasta, min_markers=100000
    )

    lines = fasta_out.with_suffix(".tsv").read_text().splitlines()
    assert "LOW_MARKERS" in lines[1]
    assert fasta_out.with_suffix(".tsv").read_bytes() == vcf_out.with_suffix(".tsv").read_bytes()


def test_panel_fasta_sample_absent_from_the_tsv_is_out_of_panel(
    tmp_path: Path, realistic_panel: SyntheticPanel, realistic_simulator: CallSimulator
) -> None:
    calls, region = _one_region_calls(realistic_simulator, tmp_path / "calls", samples=SAMPLES[:2])
    panel_fasta = write_panel_fasta_tsv(
        tmp_path / "panel_fasta.tsv", realistic_panel, region, samples=SAMPLES[:1]
    )
    rows = run_manifest(
        tmp_path / "run",
        realistic_panel,
        calls,
        grid=REALISTIC_GRID,
        panel_fasta=panel_fasta,
    )
    by_sample = {row.sample: row for row in rows}
    assert by_sample[SAMPLES[0]].status == "ASSIGNED"
    assert by_sample[SAMPLES[1]].status == "OUT_OF_PANEL"
    assert by_sample[SAMPLES[1]].note == "out_of_panel"
    assert by_sample[SAMPLES[1]].hap1_panel == "NA"


def test_panel_fasta_mode_needs_no_bcftools(
    tmp_path: Path,
    realistic_panel: SyntheticPanel,
    realistic_simulator: CallSimulator,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    calls, region = _one_region_calls(realistic_simulator, tmp_path / "calls", samples=SAMPLES[:1])
    panel_fasta = write_panel_fasta_tsv(tmp_path / "panel_fasta.tsv", realistic_panel, region)
    manifest = write_manifest(tmp_path / "calls" / "calls.tsv", list(calls.values()))
    (tmp_path / "empty-bin").mkdir()
    monkeypatch.setenv("PATH", str(tmp_path / "empty-bin"))
    assert shutil.which("bcftools") is None

    exit_code = main(
        [
            "--calls",
            str(manifest),
            "--panel-fasta",
            str(panel_fasta),
            "--ref",
            str(realistic_panel.reference),
            "--out",
            str(tmp_path / "out"),
            "--margin",
            str(REALISTIC_GRID.margin),
        ]
    )
    assert exit_code == 0
    assert "ASSIGNED" in (tmp_path / "out.tsv").read_text()


def test_panel_and_panel_fasta_are_mutually_exclusive(tmp_path: Path) -> None:
    common = [
        "--calls",
        str(REPO_ROOT / "example" / "calls.tsv"),
        "--ref",
        str(REPO_ROOT / "example" / "ref.fa"),
        "--out",
        str(tmp_path / "out"),
    ]
    panel = str(REPO_ROOT / "example" / "panel.vcf.gz")
    for arguments in (
        common + ["--panel", panel, "--panel-fasta", str(tmp_path / "panel.tsv")],
        common,
    ):
        with pytest.raises(SystemExit) as raised:
            main(arguments)
        assert raised.value.code == 2


def test_panel_fasta_refuses_a_manifest_that_frames_two_regions(
    tmp_path: Path, realistic_panel: SyntheticPanel, realistic_simulator: CallSimulator
) -> None:
    calls, region = _one_region_calls(realistic_simulator, tmp_path / "calls", samples=SAMPLES[:1])
    panel_fasta = write_panel_fasta_tsv(tmp_path / "panel_fasta.tsv", realistic_panel, region)
    first = calls[f"shared_locus_{SAMPLES[0]}"]
    other = REALISTIC_GRID.window_locus(1)
    calls["second_region"] = SimulatedCall(
        locus="second_region",
        chrom=CHROM,
        start=other.start,
        end=other.end,
        sample=SAMPLES[0],
        hap1_fasta=first.hap1_fasta,
        hap2_fasta=first.hap2_fasta,
        sv_hap=1,
        expected_hap1_panel=1,
        expected_hap2_panel=2,
        sv_size=SV_SIZE,
        sv_kind="deletion",
        error_rate=ERROR_RATE,
    )
    with pytest.raises(InputError, match="one locus region"):
        run_manifest(
            tmp_path / "run",
            realistic_panel,
            calls,
            grid=REALISTIC_GRID,
            panel_fasta=panel_fasta,
        )


def test_panel_fasta_sequence_too_short_for_the_flanks_is_rejected(
    tmp_path: Path, realistic_panel: SyntheticPanel, realistic_simulator: CallSimulator
) -> None:
    calls, region = _one_region_calls(realistic_simulator, tmp_path / "calls", samples=SAMPLES[:1])
    panel_fasta = write_panel_fasta_tsv(tmp_path / "panel_fasta.tsv", realistic_panel, region)
    _replace_fasta(panel_fasta, 1, write_fasta(tmp_path / "short.fa", "short", "ACGT" * 100))
    with pytest.raises(InputError, match="too short to cover"):
        run_manifest(
            tmp_path / "run",
            realistic_panel,
            calls,
            grid=REALISTIC_GRID,
            panel_fasta=panel_fasta,
        )


def test_panel_fasta_rejects_a_multi_record_fasta(
    tmp_path: Path, realistic_panel: SyntheticPanel, realistic_simulator: CallSimulator
) -> None:
    calls, region = _one_region_calls(realistic_simulator, tmp_path / "calls", samples=SAMPLES[:1])
    panel_fasta = write_panel_fasta_tsv(tmp_path / "panel_fasta.tsv", realistic_panel, region)
    two_records = tmp_path / "two.fa"
    two_records.write_text(">a\nACGT\n>b\nACGT\n")
    _replace_fasta(panel_fasta, 1, two_records)
    with pytest.raises(InputError, match="exactly one FASTA record"):
        run_manifest(
            tmp_path / "run",
            realistic_panel,
            calls,
            grid=REALISTIC_GRID,
            panel_fasta=panel_fasta,
        )


@pytest.mark.parametrize(
    ("text", "message"),
    (
        ("sample\thap\tseq\nS1\t1\ta.fa\n", "missing column"),
        ("sample\thap\tfasta\tcolour\nS1\t1\ta.fa\tred\n", "unsupported column"),
        ("sample\thap\tfasta\n", "no data rows"),
        ("sample\thap\tfasta\nS1\t1\ta.fa\nS1\t1\tb.fa\n", "duplicate row"),
        ("sample\thap\tfasta\nS1\t3\ta.fa\n", "must be 1 or 2"),
        ("sample\thap\tfasta\nS1\thap1\ta.fa\n", "must be 1 or 2"),
    ),
)
def test_panel_fasta_tsv_contract_errors(tmp_path: Path, text: str, message: str) -> None:
    path = tmp_path / "panel.tsv"
    path.write_text(text)
    with pytest.raises(InputError, match=message):
        PanelFasta(path)


def test_panel_fasta_tsv_missing_file_is_an_input_error(tmp_path: Path) -> None:
    with pytest.raises(InputError, match="does not exist"):
        PanelFasta(tmp_path / "absent.tsv")


def test_exactly_one_panel_mode_is_enforced_by_the_pipeline(
    tmp_path: Path, realistic_panel: SyntheticPanel, realistic_simulator: CallSimulator
) -> None:
    calls, region = _one_region_calls(realistic_simulator, tmp_path / "calls", samples=SAMPLES[:1])
    panel_fasta = write_panel_fasta_tsv(tmp_path / "panel_fasta.tsv", realistic_panel, region)
    manifest = write_manifest(tmp_path / "calls" / "calls.tsv", list(calls.values()))
    base = {
        "calls": manifest,
        "reference": realistic_panel.reference,
        "out": tmp_path / "out",
        "margin": REALISTIC_GRID.margin,
    }
    with pytest.raises(InputError, match="exactly one of --panel and --panel-fasta"):
        run(RunConfig(**base))
    with pytest.raises(InputError, match="exactly one of --panel and --panel-fasta"):
        run(RunConfig(panel=realistic_panel.vcf, panel_fasta=panel_fasta, **base))
