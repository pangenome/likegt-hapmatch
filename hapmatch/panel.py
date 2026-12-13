"""Read-only access to the phased panel VCF (panel input mode 1, SPEC section 3).

The VCF provides only the *informative-site counts* and the phase check; the panel haplotype
sequences themselves are built by `hapmatch.consensus` from the same VCF.
"""

from pathlib import Path

import pysam

from hapmatch.errors import InputError
from hapmatch.geometry import MarkerScan, Window
from hapmatch.reference import Reference


class Panel:
    """Phased panel VCF opened once per run, on top of a caller-owned `Reference`."""

    def __init__(self, panel_vcf: Path, reference: Reference) -> None:
        self.panel_vcf = Path(panel_vcf)
        self.reference = reference
        if not self.panel_vcf.exists():
            raise InputError(f"{self.panel_vcf}: panel VCF does not exist")
        if not any(Path(f"{self.panel_vcf}{suffix}").exists() for suffix in (".tbi", ".csi")):
            raise InputError(
                f"{self.panel_vcf}: panel VCF is not indexed; run "
                f"'bcftools index -t {self.panel_vcf}' first"
            )
        self._vcf = pysam.VariantFile(str(self.panel_vcf))
        self.samples = tuple(self._vcf.header.samples)

    def close(self) -> None:
        self._vcf.close()

    def __enter__(self) -> "Panel":
        return self

    def __exit__(self, *exc_info: object) -> None:
        self.close()

    def has_sample(self, sample: str) -> bool:
        return sample in self.samples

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
