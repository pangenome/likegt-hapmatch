"""Read-only access to the phased panel VCF and the reference FASTA."""

from pathlib import Path

import pysam

from hapmatch.errors import InputError
from hapmatch.geometry import MarkerScan, Window


class Panel:
    """Reference FASTA plus phased panel VCF, opened once per run."""

    def __init__(self, panel_vcf: Path, reference: Path) -> None:
        self.panel_vcf = Path(panel_vcf)
        self.reference_path = Path(reference)
        if not self.panel_vcf.exists():
            raise InputError(f"{self.panel_vcf}: panel VCF does not exist")
        if not any(Path(f"{self.panel_vcf}{suffix}").exists() for suffix in (".tbi", ".csi")):
            raise InputError(
                f"{self.panel_vcf}: panel VCF is not indexed; run "
                f"'bcftools index -t {self.panel_vcf}' first"
            )
        if not self.reference_path.exists():
            raise InputError(f"{self.reference_path}: reference FASTA does not exist")
        self._vcf = pysam.VariantFile(str(self.panel_vcf))
        if not Path(f"{self.reference_path}.fai").exists():
            try:
                pysam.faidx(str(self.reference_path))
            except (OSError, pysam.SamtoolsError) as exc:
                raise InputError(
                    f"{self.reference_path}: cannot index reference FASTA ({exc}); "
                    f"run 'samtools faidx {self.reference_path}' first"
                ) from None
        self._fasta = pysam.FastaFile(str(self.reference_path))
        self.samples = tuple(self._vcf.header.samples)

    def close(self) -> None:
        self._vcf.close()
        self._fasta.close()

    def __enter__(self) -> "Panel":
        return self

    def __exit__(self, *exc_info: object) -> None:
        self.close()

    def has_sample(self, sample: str) -> bool:
        return sample in self.samples

    def contig_length(self, chrom: str) -> int:
        try:
            return self._fasta.get_reference_length(chrom)
        except (KeyError, ValueError):
            raise InputError(f"{self.reference_path}: contig {chrom!r} is not in the reference FASTA") from None

    def reference_sequence(self, chrom: str, window: Window) -> str:
        """Reference bases of `window`, upper-cased."""
        try:
            return self._fasta.fetch(chrom, window.start, window.end).upper()
        except (KeyError, ValueError):
            raise InputError(f"{self.reference_path}: cannot fetch {chrom}:{window.start + 1}-{window.end}") from None

    def scan_markers(self, chrom: str, window: Window, sample: str) -> MarkerScan:
        """Count informative panel sites and unphased hets of `sample` in `window`.

        A site is informative when the sample's two haplotype alleles differ there, i.e. the
        site can distinguish panel haplotype 1 from panel haplotype 2.
        """
        informative = 0
        unphased = 0
        records = self._vcf.fetch(chrom, window.start, window.end) if window.length else ()
        for record in records:
            call = record.samples[sample]
            alleles = call.get("GT")
            if not alleles or len(alleles) < 2:
                continue
            first, second = alleles[0], alleles[1]
            if first is None or second is None or first == second:
                continue
            informative += 1
            if not call.phased:
                unphased += 1
        return MarkerScan(n_informative=informative, n_unphased_het=unphased)
