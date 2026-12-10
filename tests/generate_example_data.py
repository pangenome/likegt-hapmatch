"""Generate the tiny synthetic dataset committed under `example/`.

Run from the repository root:

    python tests/generate_example_data.py

The dataset is small on purpose (reference 90 kb): it exists so `hapmatch` runs out of the box
and so the README can show a real worked example. Contents:

  example/ref.fa            reference, one contig `demo1`, 90 kb
  example/panel.vcf.gz      phased panel VCF, four samples, SNPs only
  example/calls.tsv         three call rows: an honest call, a mismatched call, an absent sample
  example/calls/*.fa        the call haplotype sequences (one record each, 52 kb)
"""

import random
import shutil
import sys
from pathlib import Path

import pysam

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from hapmatch.geometry import Window
from tests.synthdata import (
    CallSimulator,
    build_synthetic_panel,
    write_manifest,
)

EXAMPLE_DIR = REPO_ROOT / "example"
CHROM = "demo1"
LENGTH = 90000
SAMPLES = ("HG00438", "HG00621", "HG02282", "NA18906")
LOCUS_START = 35001
LOCUS_END = 47000
MARGIN = 20000
SV = Window(LOCUS_START - 1 + 1000, LOCUS_END - 1000)
SV_SIZE = 1000
SEED = 20240501


def build(dest: Path = EXAMPLE_DIR) -> Path:
    """(Re)create the example dataset under `dest`."""
    dest = Path(dest)
    if dest.exists():
        shutil.rmtree(dest)
    dest.mkdir(parents=True)

    panel = build_synthetic_panel(
        dest,
        chrom=CHROM,
        length=LENGTH,
        samples=SAMPLES,
        seed=SEED,
        spacing=(6, 10),
    )
    calls_dir = dest / "calls"
    rng = random.Random(SEED + 1)
    calls = []
    with CallSimulator(panel, calls_dir, margin=MARGIN) as simulator:
        calls.append(
            simulator.simulate(
                locus="demo_locus1",
                start=LOCUS_START,
                end=LOCUS_END,
                sv=SV,
                sample=SAMPLES[0],
                sv_size=SV_SIZE,
                sv_kind="deletion",
                error_rate=0.001,
                rng=rng,
                sv_on_haplotype=2,
            )
        )
        # Call haplotypes simulated from HG00438 but labelled HG00621: the tool must refuse.
        calls.append(
            simulator.simulate(
                locus="demo_locus2",
                start=LOCUS_START,
                end=LOCUS_END,
                sv=SV,
                sample=SAMPLES[1],
                sv_size=SV_SIZE,
                sv_kind="deletion",
                error_rate=0.001,
                rng=rng,
                sv_on_haplotype=1,
                panel_sample=SAMPLES[0],
            )
        )
        # A sample that is not in the panel at all: OUT_OF_PANEL, no assignment attempted.
        calls.append(
            simulator.simulate(
                locus="demo_locus3",
                start=LOCUS_START,
                end=LOCUS_END,
                sv=SV,
                sample="HG99999",
                sv_size=SV_SIZE,
                sv_kind="insertion",
                error_rate=0.001,
                rng=rng,
                sv_on_haplotype=1,
                panel_sample=SAMPLES[2],
            )
        )
    write_manifest(dest / "calls.tsv", calls)

    with pysam.FastaFile(str(panel.reference)) as fasta:
        index = Path(f"{panel.reference}.fai")
        assert index.exists(), "reference index missing"
        assert fasta.get_reference_length(CHROM) == LENGTH
    return dest


if __name__ == "__main__":
    path = build()
    print(f"wrote example dataset to {path}")
