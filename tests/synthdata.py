"""Synthetic panel, reference and simulated LIKE-GT calls for tests and `example/`.

Everything here is deterministic: given a seed, the reference, the panel VCF and every
simulated call haplotype are reproduced byte for byte. Only `random.Random` (Mersenne Twister)
is used, whose stream is stable across Python versions, so committed example data can be
regenerated and compared.

Panel density and genotype rates are parameters, because they decide what a test can prove:

* `REALISTIC_PANEL_ARGS` — a panel variant every ~400 bp with 60% of them heterozygous per
  individual, i.e. ~1.5 informative sites per kb and ~0.1% sequence divergence between
  individuals. That is the 1000G/HPRC regime: a 20 kb flank carries ~30 informative sites. All
  accuracy claims are measured with these parameters.
* `DENSE_PANEL_ARGS` — a panel variant every ~8 bp with 10% heterozygous and 35% homozygous-alt,
  i.e. ~12 informative sites per kb and ~4% divergence between individuals. Unrealistic on both
  counts; used only for fast plumbing tests and to make a wrong-individual call decidable at all.
  Accuracy on it is not evidence about real data.

The panel contains SNPs only: without length-changing panel variants, consensus coordinates and
reference coordinates coincide, which lets the SV be injected at an exact reference offset.
"""

import math
import random
from dataclasses import dataclass
from pathlib import Path

import pysam

from hapmatch.consensus import PanelConsensus
from hapmatch.geometry import Window
from hapmatch.panel import Panel
from hapmatch.reference import Reference

REALISTIC_PANEL_ARGS = {"spacing": (350, 450), "het_rate": 0.6, "hom_alt_rate": 0.05}
DENSE_PANEL_ARGS = {"spacing": (6, 10), "het_rate": 0.10, "hom_alt_rate": 0.35}
FASTA_WIDTH = 60
SUPPORTED = "ACGT"


@dataclass(frozen=True)
class SyntheticPanel:
    """Paths and parameters of a generated reference + phased panel VCF."""

    chrom: str
    length: int
    samples: tuple[str, ...]
    reference: Path
    vcf: Path


@dataclass(frozen=True)
class SimulatedCall:
    """One simulated call row plus the assignment the tool is expected to recover."""

    locus: str
    chrom: str
    start: int
    end: int
    sample: str
    hap1_fasta: Path
    hap2_fasta: Path
    sv_hap: int
    expected_hap1_panel: int
    expected_hap2_panel: int
    sv_size: int
    sv_kind: str
    error_rate: float


def build_synthetic_panel(
    directory: Path,
    *,
    chrom: str = "syn",
    length: int = 60000,
    samples: tuple[str, ...] = ("S1", "S2", "S3", "S4"),
    het_rate: float = REALISTIC_PANEL_ARGS["het_rate"],
    hom_alt_rate: float = REALISTIC_PANEL_ARGS["hom_alt_rate"],
    seed: int = 20240501,
    spacing: tuple[int, int] = REALISTIC_PANEL_ARGS["spacing"],
) -> SyntheticPanel:
    """Write `ref.fa` (+`.fai`) and `panel.vcf.gz` (+`.tbi`) into `directory`."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    rng = random.Random(seed)
    reference = "".join(rng.choice(SUPPORTED) for _ in range(length))

    reference_path = directory / "ref.fa"
    write_fasta(reference_path, chrom, reference)
    pysam.faidx(str(reference_path))

    variants = _draw_variants(rng, reference, samples, het_rate, hom_alt_rate, spacing)

    header = pysam.VariantHeader()
    header.contigs.add(chrom, length=length)
    header.formats.add("GT", 1, "String", "Genotype")
    for sample in samples:
        header.add_sample(sample)
    vcf_path = directory / "panel.vcf.gz"
    with pysam.VariantFile(str(vcf_path), "wz", header=header) as vcf:
        for position, ref_base, alt_base, genotypes in variants:
            record = vcf.new_record(
                contig=chrom, start=position, stop=position + 1, alleles=(ref_base, alt_base)
            )
            for sample, genotype in genotypes.items():
                record.samples[sample]["GT"] = genotype
                record.samples[sample].phased = True
            vcf.write(record)
    pysam.tabix_index(str(vcf_path), preset="vcf", force=True)

    return SyntheticPanel(
        chrom=chrom, length=length, samples=tuple(samples), reference=reference_path, vcf=vcf_path
    )


def _draw_variants(
    rng: random.Random,
    reference: str,
    samples: tuple[str, ...],
    het_rate: float,
    hom_alt_rate: float,
    spacing: tuple[int, int],
) -> list[tuple[int, str, str, dict[str, tuple[int, int]]]]:
    variants = []
    position = 0
    while True:
        position += rng.randint(*spacing)
        if position >= len(reference):
            return variants
        ref_base = reference[position]
        alt_base = rng.choice([base for base in SUPPORTED if base != ref_base])
        genotypes: dict[str, tuple[int, int]] = {}
        for sample in samples:
            draw = rng.random()
            if draw < hom_alt_rate:
                genotype = (1, 1)
            elif draw < hom_alt_rate + het_rate:
                genotype = (0, 1) if rng.random() < 0.5 else (1, 0)
            else:
                genotype = (0, 0)
            genotypes[sample] = genotype
        if all(genotype == (0, 0) for genotype in genotypes.values()):
            continue
        variants.append((position, ref_base, alt_base, genotypes))


class CallSimulator:
    """Turns panel haplotypes into simulated calls: SV on one haplotype plus sequencing error."""

    def __init__(self, panel: SyntheticPanel, out_dir: Path, *, margin: int) -> None:
        self.panel = panel
        self.out_dir = Path(out_dir)
        self.margin = margin
        self.out_dir.mkdir(parents=True, exist_ok=True)
        self._reference = Reference(panel.reference)
        self._panel = Panel(panel.vcf, self._reference)
        self._consensus = PanelConsensus(self._panel)

    def set_output_directory(self, path: Path) -> None:
        """Redirect subsequent call FASTAs (e.g. one directory per simulated configuration)."""
        self.out_dir = Path(path)
        self.out_dir.mkdir(parents=True, exist_ok=True)

    def close(self) -> None:
        self._panel.close()
        self._reference.close()

    def __enter__(self) -> "CallSimulator":
        return self

    def __exit__(self, *exc_info: object) -> None:
        self.close()

    def simulate(
        self,
        *,
        locus: str,
        start: int,
        end: int,
        sv: Window,
        sample: str,
        sv_size: int,
        sv_kind: str,
        error_rate: float,
        rng: random.Random,
        sv_on_haplotype: int,
        panel_sample: str | None = None,
    ) -> SimulatedCall:
        """Write the two call haplotypes for one row.

        `sample` is the label written to the manifest; `panel_sample` (default: `sample`) is
        the panel individual whose haplotypes the call is simulated from. Passing a different
        `panel_sample` produces the deliberately mismatched input of the failure-honesty test.
        """
        source_sample = panel_sample if panel_sample is not None else sample
        region = Window(max(0, start - 1 - self.margin), min(self.panel.length, end + self.margin))
        haplotypes = {
            haplotype: self._consensus.haplotype(self.panel.chrom, region, source_sample, haplotype)
            for haplotype in (1, 2)
        }
        for haplotype, sequence in haplotypes.items():
            if len(sequence) != region.length:
                raise AssertionError(
                    f"{source_sample} haplotype {haplotype}: consensus length {len(sequence)} != "
                    f"region length {region.length}; the synthetic panel must keep SNPs only"
                )

        sv_haplotype_sequence = inject_sv(haplotypes[sv_on_haplotype], sv, region, sv_size, sv_kind, rng)
        sv_haplotype_sequence = mutate_substitutions(sv_haplotype_sequence, error_rate, rng)
        other_haplotype = 2 if sv_on_haplotype == 1 else 1
        other_sequence = haplotypes[other_haplotype]

        hap1_path = self.out_dir / f"{locus}.hap1.fa"
        hap2_path = self.out_dir / f"{locus}.hap2.fa"
        write_fasta(hap1_path, f"{locus} call haplotype 1", sv_haplotype_sequence)
        write_fasta(hap2_path, f"{locus} call haplotype 2", other_sequence)

        return SimulatedCall(
            locus=locus,
            chrom=self.panel.chrom,
            start=start,
            end=end,
            sample=sample,
            hap1_fasta=hap1_path,
            hap2_fasta=hap2_path,
            sv_hap=1,
            expected_hap1_panel=sv_on_haplotype,
            expected_hap2_panel=other_haplotype,
            sv_size=sv_size,
            sv_kind=sv_kind,
            error_rate=error_rate,
        )


MANIFEST_COLUMNS = ("locus", "chrom", "start", "end", "sample", "hap1_fasta", "hap2_fasta", "sv_hap")


def write_manifest(path: Path, calls: list[SimulatedCall]) -> Path:
    """Write a call manifest; FASTA paths are relative to the manifest's directory."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        handle.write("\t".join(MANIFEST_COLUMNS) + "\n")
        for call in calls:
            handle.write(
                "\t".join(
                    (
                        call.locus,
                        call.chrom,
                        str(call.start),
                        str(call.end),
                        call.sample,
                        _relative(call.hap1_fasta, path.parent),
                        _relative(call.hap2_fasta, path.parent),
                        str(call.sv_hap),
                    )
                )
                + "\n"
            )
    return path


def _relative(target: Path, base: Path) -> str:
    try:
        return str(Path(target).resolve().relative_to(Path(base).resolve()))
    except ValueError:
        return str(Path(target).resolve())


def write_fasta(path: Path, header: str, sequence: str) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        handle.write(f">{header}\n")
        for offset in range(0, len(sequence), FASTA_WIDTH):
            handle.write(sequence[offset : offset + FASTA_WIDTH] + "\n")
    return path


def inject_sv(
    sequence: str, sv: Window, region: Window, sv_size: int, sv_kind: str, rng: random.Random
) -> str:
    """Inject a deletion or an insertion of `sv_size` bp inside the SV interval."""
    offset = sv.start - region.start
    if sv_kind == "insertion":
        inserted = "".join(rng.choice(SUPPORTED) for _ in range(sv_size))
        return sequence[:offset] + inserted + sequence[offset:]
    if sv_kind == "deletion":
        cut = min(sv_size, sv.length - 1)
        cut_start = offset + (sv.length - cut) // 2
        return sequence[:cut_start] + sequence[cut_start + cut :]
    raise ValueError(f"unsupported sv_kind {sv_kind!r} (use 'deletion' or 'insertion')")


def mutate_substitutions(sequence: str, rate: float, rng: random.Random) -> str:
    """Replace each base with a different base with probability `rate`.

    Used both as the simulated sequencing-error model and to build a distant lineage whose
    haplotypes are unrelated to any panel individual.
    """
    if rate <= 0.0:
        return sequence
    log_complement = math.log(1.0 - rate)
    bases = list(sequence)
    position = -1
    while True:
        position += 1 + int(math.log(1.0 - rng.random()) / log_complement)
        if position >= len(bases):
            return "".join(bases)
        bases[position] = rng.choice([base for base in SUPPORTED if base != bases[position]])


PANEL_FASTA_COLUMNS = ("sample", "hap", "fasta")


def write_panel_fasta_tsv(
    path: Path, panel: SyntheticPanel, region: Window, samples: tuple[str, ...] | None = None
) -> Path:
    """Write the panel haplotype FASTAs over `region` plus the `--panel-fasta` TSV naming them.

    This is the panel-fasta input contract (SPEC section 3) built from a VCF panel: one FASTA per
    (sample, haplotype) holding that haplotype's sequence over the locus region, framed like the
    call haplotype. It exists so the two panel modes can be fed equivalent inputs and compared.
    """
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with Reference(panel.reference) as reference, Panel(panel.vcf, reference) as vcf_panel:
        consensus = PanelConsensus(vcf_panel)
        rows = []
        for sample in samples if samples is not None else panel.samples:
            for haplotype in (1, 2):
                sequence = consensus.haplotype(panel.chrom, region, sample, haplotype)
                fasta = write_fasta(
                    path.parent / "panel_fasta" / f"{sample}.hap{haplotype}.fa",
                    f"{sample} haplotype {haplotype} {panel.chrom}:{region.start + 1}-{region.end}",
                    sequence,
                )
                rows.append((sample, haplotype, _relative(fasta, path.parent)))
    with path.open("w") as handle:
        handle.write("\t".join(PANEL_FASTA_COLUMNS) + "\n")
        for sample, haplotype, fasta in rows:
            handle.write(f"{sample}\t{haplotype}\t{fasta}\n")
    return path
