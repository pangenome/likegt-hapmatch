"""Panel haplotype sequences via `bcftools consensus` (SPEC section 3).

VCF decoding stays in bcftools. The reference subsequence of the requested window is written
to bcftools' stdin as a one-record FASTA whose header carries `chrom:from-to` (1-based
inclusive); bcftools applies the sample's alleles for that window and prints the consensus
FASTA. bcftools prints the header line twice in this mode, so parsing keeps the sequence
lines and ignores all headers.

`bcftools consensus` has no `--regions` option in current releases; the stdin-FASTA form is
the documented way to restrict it to a window (see `bcftools consensus --help`).
"""

import re
import shutil
import subprocess

from hapmatch.errors import ExternalToolError
from hapmatch.geometry import Window
from hapmatch.panel import Panel

MIN_BCFTOOLS_VERSION = (1, 10)
FASTA_LINE_WIDTH = 60


def require_bcftools() -> str:
    """Return the path of a usable `bcftools` executable or raise ExternalToolError."""
    executable = shutil.which("bcftools")
    if executable is None:
        raise ExternalToolError(
            "bcftools not found on PATH; hapmatch needs bcftools >= 1.10 to build panel "
            "haplotype sequences (see README.md)"
        )
    try:
        completed = subprocess.run(
            [executable, "--version"], capture_output=True, text=True, check=False
        )
    except OSError as exc:
        raise ExternalToolError(f"cannot execute {executable}: {exc}") from None
    if completed.returncode != 0:
        raise ExternalToolError(f"{executable} --version failed: {completed.stderr.strip()}")
    match = re.search(r"bcftools\s+v?(\d+)\.(\d+)", completed.stdout)
    if match is None:
        raise ExternalToolError(f"cannot parse version of {executable}: {completed.stdout.splitlines()[:1]}")
    version = (int(match.group(1)), int(match.group(2)))
    if version < MIN_BCFTOOLS_VERSION:
        raise ExternalToolError(
            f"{executable} is version {version[0]}.{version[1]}; hapmatch needs "
            f"{MIN_BCFTOOLS_VERSION[0]}.{MIN_BCFTOOLS_VERSION[1]} or newer for "
            "`bcftools consensus --haplotype`"
        )
    return executable


class PanelConsensus:
    """Cached `bcftools consensus -s SAMPLE -H {1,2}` results for panel windows."""

    def __init__(self, panel: Panel, bcftools: str | None = None) -> None:
        self._panel = panel
        self._bcftools = bcftools or require_bcftools()
        self._cache: dict[tuple[str, int, int, str, int], str] = {}

    def haplotype(self, chrom: str, window: Window, sample: str, haplotype: int) -> str:
        """Panel haplotype sequence of `sample` over `window`."""
        if haplotype not in (1, 2):
            raise ValueError(f"haplotype must be 1 or 2, got {haplotype}")
        key = (chrom, window.start, window.end, sample, haplotype)
        cached = self._cache.get(key)
        if cached is not None:
            return cached
        sequence = self._run(chrom, window, sample, haplotype)
        self._cache[key] = sequence
        return sequence

    def _run(self, chrom: str, window: Window, sample: str, haplotype: int) -> str:
        if window.length <= 0:
            return ""
        region_fasta = _single_record_fasta(
            chrom, window, self._panel.reference.sequence(chrom, window)
        )
        command = [
            self._bcftools,
            "consensus",
            "-s",
            sample,
            "-H",
            str(haplotype),
            str(self._panel.panel_vcf),
        ]
        completed = subprocess.run(
            command, input=region_fasta, capture_output=True, text=True, check=False
        )
        if completed.returncode != 0:
            raise ExternalToolError(
                f"bcftools consensus failed for {sample} haplotype {haplotype} "
                f"over {chrom}:{window.start + 1}-{window.end}: {completed.stderr.strip()}"
            )
        lines = [line.strip() for line in completed.stdout.splitlines() if not line.startswith(">")]
        sequence = "".join(lines).upper()
        if not sequence:
            raise ExternalToolError(
                f"bcftools consensus returned no sequence for {sample} haplotype {haplotype} "
                f"over {chrom}:{window.start + 1}-{window.end}"
            )
        return sequence


def _single_record_fasta(chrom: str, window: Window, sequence: str) -> str:
    header = f">{chrom}:{window.start + 1}-{window.end}"
    body = "\n".join(
        sequence[offset : offset + FASTA_LINE_WIDTH] for offset in range(0, len(sequence), FASTA_LINE_WIDTH)
    )
    return f"{header}\n{body}\n"
