"""Generate the tiny synthetic dataset committed under `example/`.

Run from the repository root:

    python tests/generate_example_data.py

The dataset is small on purpose (reference 90 kb) and its panel is at realistic 1000G/HPRC density
(~1.5 informative sites per kb per individual), so the worked example shows the tool in the regime
it is meant for: 20 kb flanks, ~30 informative sites per flank. Contents:

  example/ref.fa            reference, one contig `demo1`, 90 kb
  example/panel.vcf.gz      phased panel VCF, four samples, SNPs only, ~1 variant per 400 bp
  example/calls.tsv         three call rows: honest, distant lineage, absent sample
  example/calls/*.fa        the call haplotype sequences (one record each, 52 kb)

The three rows demonstrate the status vocabulary: an honest call (`ASSIGNED`), haplotype sequences
from a distant unsampled lineage (`NO_MATCH`), and a sample that is not in the panel
(`OUT_OF_PANEL`). A mislabelled *panel* individual is deliberately not used for the NO_MATCH row:
at realistic human divergence (~0.1%) identity cannot separate panel individuals at all, so that
row would come back `AMBIGUOUS` for the wrong reason (see README limits).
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
    SimulatedCall,
    build_synthetic_panel,
    inject_sv,
    mutate_substitutions,
    write_fasta,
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
DISTANT_LINEAGE_DIVERGENCE = 0.05
SEQUENCING_ERROR = 0.001


def build(dest: Path = EXAMPLE_DIR) -> Path:
    """(Re)create the example dataset under `dest`."""
    dest = Path(dest)
    if dest.exists():
        shutil.rmtree(dest)
    dest.mkdir(parents=True)

    panel = build_synthetic_panel(dest, chrom=CHROM, length=LENGTH, samples=SAMPLES, seed=SEED)
    calls_dir = dest / "calls"
    rng = random.Random(SEED + 1)
    calls: list[SimulatedCall] = []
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
                error_rate=SEQUENCING_ERROR,
                rng=rng,
                sv_on_haplotype=2,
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
                error_rate=SEQUENCING_ERROR,
                rng=rng,
                sv_on_haplotype=1,
                panel_sample=SAMPLES[2],
            )
        )
    calls.insert(
        1,
        _distant_lineage_call(panel.reference, calls_dir, locus="demo_locus2", sample=SAMPLES[1], rng=rng),
    )
    write_manifest(dest / "calls.tsv", calls)
    return dest


def _distant_lineage_call(
    reference: Path, calls_dir: Path, *, locus: str, sample: str, rng: random.Random
) -> SimulatedCall:
    """A call whose haplotypes carry an SV but come from a lineage ~5% away from everyone."""
    region = Window(LOCUS_START - 1 - MARGIN, LOCUS_END + MARGIN)
    with pysam.FastaFile(str(reference)) as fasta:
        reference_sequence = fasta.fetch(CHROM, region.start, region.end).upper()
    sv_haplotype = mutate_substitutions(reference_sequence, DISTANT_LINEAGE_DIVERGENCE, rng)
    sv_haplotype = inject_sv(sv_haplotype, SV, region, SV_SIZE, "deletion", rng)
    sv_haplotype = mutate_substitutions(sv_haplotype, SEQUENCING_ERROR, rng)
    other_haplotype = mutate_substitutions(reference_sequence, DISTANT_LINEAGE_DIVERGENCE, rng)
    hap1_path = calls_dir / f"{locus}.hap1.fa"
    hap2_path = calls_dir / f"{locus}.hap2.fa"
    write_fasta(hap1_path, f"{locus} call haplotype 1", sv_haplotype)
    write_fasta(hap2_path, f"{locus} call haplotype 2", other_haplotype)
    return SimulatedCall(
        locus=locus,
        chrom=CHROM,
        start=LOCUS_START,
        end=LOCUS_END,
        sample=sample,
        hap1_fasta=hap1_path,
        hap2_fasta=hap2_path,
        sv_hap=1,
        expected_hap1_panel=0,
        expected_hap2_panel=0,
        sv_size=SV_SIZE,
        sv_kind="deletion",
        error_rate=SEQUENCING_ERROR,
    )


if __name__ == "__main__":
    path = build()
    print(f"wrote example dataset to {path}")
