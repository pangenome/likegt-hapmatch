"""The two panel haplotypes of one individual over one locus region (SPEC section 4.2).

Both panel input modes produce this shape, and the rest of the pipeline cannot tell them apart:

* **VCF mode** (`--panel`): sequences via `bcftools consensus -s SAMPLE -H 1|2`; informative
  sites are the sample's heterozygous panel records in the window.
* **panel-fasta mode** (`--panel-fasta`): sequences read straight from FASTA; informative sites
  are the sites at which the sample's two sequences differ.

The two are equivalent on a SNP-only panel: a site where the consensus haplotypes differ is
exactly a record the sample is heterozygous at, so `tests/test_panel_fasta.py` can assert
byte-identical output for equivalent inputs.
"""

from pathlib import Path
from typing import Protocol

from hapmatch.consensus import PanelConsensus
from hapmatch.errors import InputError
from hapmatch.geometry import MarkerScan, Window
from hapmatch.identity import count_variant_columns
from hapmatch.panel import Panel
from hapmatch.panel_fasta import PanelFasta
from hapmatch.reference import Reference

HAPLOTYPES = (1, 2)


class PanelHaplotypes(Protocol):
    """Panel haplotype 1 and 2 of one individual over one locus region."""

    def sequences(self, window: Window) -> dict[int, str]:
        """The two panel haplotype sequences over `window` (0-based, in the region's frame)."""

    def scan(self, window: Window) -> MarkerScan:
        """Informative panel sites (and unphased hets) in `window`."""


class VcfPanelHaplotypes:
    """`--panel` mode: phased VCF genotypes plus `bcftools consensus`."""

    def __init__(self, panel: Panel, consensus: PanelConsensus, chrom: str, sample: str) -> None:
        self._panel = panel
        self._consensus = consensus
        self._chrom = chrom
        self._sample = sample

    def sequences(self, window: Window) -> dict[int, str]:
        return {
            haplotype: self._consensus.haplotype(self._chrom, window, self._sample, haplotype)
            for haplotype in HAPLOTYPES
        }

    def scan(self, window: Window) -> MarkerScan:
        return self._panel.scan_markers(self._chrom, window, self._sample)


class FastaPanelHaplotypes:
    """`--panel-fasta` mode: the sequences themselves carry the phase and the informative sites.

    Each record covers the locus region in its own frame, exactly like the call haplotype, so a
    window is located by its offset from the region's ends: `region.start` from the front and
    `region.end` from the back. For a record of region length that is the reference frame; a
    haplotype carrying its own indels is sliced by that same rule, which is the framing contract
    of the mode (SPEC section 3).
    """

    def __init__(self, panel: PanelFasta, chrom: str, region: Window, sample: str) -> None:
        self._panel = panel
        self._chrom = chrom
        self._region = region
        self._sample = sample

    def sequences(self, window: Window) -> dict[int, str]:
        return {haplotype: self._slice(haplotype, window) for haplotype in HAPLOTYPES}

    def scan(self, window: Window) -> MarkerScan:
        sequences = self.sequences(window)
        return MarkerScan(
            n_informative=count_variant_columns(sequences[1], sequences[2]),
            n_unphased_het=0,
        )

    def _slice(self, haplotype: int, window: Window) -> str:
        if window.length <= 0:
            return ""
        sequence = self._panel.haplotype(self._sample, haplotype)
        start = max(0, window.start - self._region.start)
        stop = len(sequence) - max(0, self._region.end - window.end)
        if stop <= start:
            raise InputError(
                f"{self._panel.path}: sample {self._sample!r} haplotype {haplotype} is "
                f"{len(sequence)} bp, too short to cover {self._chrom}:{window.start + 1}-"
                f"{window.end}; a panel fasta must hold the haplotype over the locus region "
                f"{self._chrom}:{self._region.start + 1}-{self._region.end}, framed like the "
                "call haplotype"
            )
        return sequence[start:stop]


class PanelSource(Protocol):
    """One panel input mode, opened for a whole run."""

    def has_sample(self, sample: str) -> bool:
        """Is this individual in the panel?"""

    def locus(self, chrom: str, region: Window, sample: str) -> PanelHaplotypes:
        """The two panel haplotypes of `sample` over `region`."""


class VcfPanelSource:
    """`--panel` mode over a whole run; needs `bcftools` on PATH."""

    def __init__(self, panel_vcf: Path, reference: Reference) -> None:
        self._panel = Panel(panel_vcf, reference)
        self._consensus = PanelConsensus(self._panel)

    def close(self) -> None:
        self._panel.close()

    def __enter__(self) -> "VcfPanelSource":
        return self

    def __exit__(self, *exc_info: object) -> None:
        self.close()

    def has_sample(self, sample: str) -> bool:
        return self._panel.has_sample(sample)

    def locus(self, chrom: str, region: Window, sample: str) -> PanelHaplotypes:
        return VcfPanelHaplotypes(self._panel, self._consensus, chrom, sample)


class FastaPanelSource:
    """`--panel-fasta` mode over a whole run; no VCF, no `bcftools`.

    The TSV has no locus column, so it describes exactly one locus region. A manifest that
    frames a second region is refused here instead of being scored against the wrong framing.
    """

    def __init__(self, panel_fasta: Path) -> None:
        self._panel = PanelFasta(panel_fasta)
        self._framing: tuple[str, Window] | None = None

    def close(self) -> None:
        """Nothing to release: the FASTAs are read on demand and closed immediately."""

    def __enter__(self) -> "FastaPanelSource":
        return self

    def __exit__(self, *exc_info: object) -> None:
        self.close()

    def has_sample(self, sample: str) -> bool:
        return self._panel.has_sample(sample)

    def locus(self, chrom: str, region: Window, sample: str) -> PanelHaplotypes:
        framing = (chrom, region)
        if self._framing is None:
            self._framing = framing
        elif self._framing != framing:
            first_chrom, first = self._framing
            raise InputError(
                f"{self._panel.path}: one panel-fasta TSV covers one locus region (it has no "
                f"locus column), but this manifest frames both {first_chrom}:{first.start + 1}-"
                f"{first.end} and {chrom}:{region.start + 1}-{region.end}; run one locus per "
                "invocation, or use --panel with a phased VCF"
            )
        return FastaPanelHaplotypes(self._panel, chrom, region, sample)


def open_panel_source(
    panel: Path | None, panel_fasta: Path | None, reference: Reference
) -> PanelSource:
    """Open the one panel input mode that was requested (SPEC section 3)."""
    if (panel is None) == (panel_fasta is None):
        raise InputError("exactly one of --panel and --panel-fasta is required")
    if panel_fasta is not None:
        return FastaPanelSource(panel_fasta)
    return VcfPanelSource(panel, reference)
