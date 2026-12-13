"""The reference FASTA that the locus coordinates are expressed in (SPEC section 3).

Both panel modes need it: the VCF mode for the bases `bcftools consensus` starts from, the
panel-fasta mode only for contig lengths (which bound the extracted region). It is opened once
per run and owned by the caller — `Panel` and `PanelConsensus` borrow it and never close it, so
one `Reference` serves a whole batch.
"""

from pathlib import Path

import pysam

from hapmatch.errors import InputError
from hapmatch.geometry import Window


class Reference:
    """Indexed reference FASTA (`samtools faidx`-style `.fai` created if missing)."""

    def __init__(self, path: Path) -> None:
        self.path = Path(path)
        if not self.path.exists():
            raise InputError(f"{self.path}: reference FASTA does not exist")
        if not Path(f"{self.path}.fai").exists():
            try:
                pysam.faidx(str(self.path))
            except (OSError, pysam.SamtoolsError) as exc:
                raise InputError(
                    f"{self.path}: cannot index reference FASTA ({exc}); "
                    f"run 'samtools faidx {self.path}' first"
                ) from None
        self._fasta = pysam.FastaFile(str(self.path))

    def close(self) -> None:
        self._fasta.close()

    def __enter__(self) -> "Reference":
        return self

    def __exit__(self, *exc_info: object) -> None:
        self.close()

    def contig_length(self, chrom: str) -> int:
        try:
            return self._fasta.get_reference_length(chrom)
        except (KeyError, ValueError):
            raise InputError(f"{self.path}: contig {chrom!r} is not in the reference FASTA") from None

    def sequence(self, chrom: str, window: Window) -> str:
        """Reference bases of `window`, upper-cased."""
        try:
            return self._fasta.fetch(chrom, window.start, window.end).upper()
        except (KeyError, ValueError):
            raise InputError(f"{self.path}: cannot fetch {chrom}:{window.start + 1}-{window.end}") from None
