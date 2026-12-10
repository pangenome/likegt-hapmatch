"""Call manifest parsing and call-haplotype FASTA reading.

Manifest contract (SPEC section 3): one TSV header line plus one row per (locus, sample):

    locus  chrom  start  end  sample  hap1_fasta  hap2_fasta  [sv_hap]

`start`/`end` are 1-based inclusive (the like-GT locus span, VCF convention).
`sv_hap` is optional: the caller's own label (1 or 2) of which of its two haplotype
sequences carries the structural allele; it is only used to fill the
`sv_allele_on_panel_hap` output column.
Relative FASTA paths are resolved against the manifest's directory.
"""

import csv
import gzip
from dataclasses import dataclass
from pathlib import Path

from hapmatch.errors import InputError

REQUIRED_COLUMNS = ("locus", "chrom", "start", "end", "sample", "hap1_fasta", "hap2_fasta")
OPTIONAL_COLUMNS = ("sv_hap",)
SUPPORTED_BASES = frozenset("ACGTN")


@dataclass(frozen=True)
class Call:
    """One manifest row: the two call haplotypes of one individual at one locus."""

    locus: str
    chrom: str
    start: int
    end: int
    sample: str
    hap1_fasta: Path
    hap2_fasta: Path
    sv_hap: int | None


def read_calls(path: Path) -> list[Call]:
    """Read and validate a call manifest."""
    path = Path(path)
    if not path.exists():
        raise InputError(f"{path}: calls manifest does not exist")
    base = path.parent
    with path.open("r", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        columns = tuple(reader.fieldnames or ())
        missing = [name for name in REQUIRED_COLUMNS if name not in columns]
        if missing:
            raise InputError(f"{path}: manifest is missing required column(s): {', '.join(missing)}")
        unknown = [name for name in columns if name not in REQUIRED_COLUMNS + OPTIONAL_COLUMNS]
        if unknown:
            raise InputError(
                f"{path}: manifest has unsupported column(s): {', '.join(unknown)} "
                f"(supported: {', '.join(REQUIRED_COLUMNS + OPTIONAL_COLUMNS)})"
            )
        calls = [_parse_row(row, base, path, line_no) for line_no, row in enumerate(reader, start=2)]
    if not calls:
        raise InputError(f"{path}: manifest has no data rows")
    return calls


def _parse_row(row: dict[str, str], base: Path, path: Path, line_no: int) -> Call:
    def field(name: str) -> str:
        value = (row.get(name) or "").strip()
        if not value:
            raise InputError(f"{path}:{line_no}: empty value for column {name}")
        return value

    start = _parse_int(field("start"), "start", path, line_no)
    end = _parse_int(field("end"), "end", path, line_no)
    if start < 1 or end < start:
        raise InputError(f"{path}:{line_no}: invalid locus span {start}-{end} (need 1 <= start <= end)")

    sv_hap_text = (row.get("sv_hap") or "").strip()
    sv_hap: int | None = None
    if sv_hap_text:
        sv_hap = _parse_int(sv_hap_text, "sv_hap", path, line_no)
        if sv_hap not in (1, 2):
            raise InputError(f"{path}:{line_no}: sv_hap must be 1 or 2, got {sv_hap}")

    def fasta(name: str) -> Path:
        raw = Path(field(name))
        return raw if raw.is_absolute() else (base / raw).resolve()

    return Call(
        locus=field("locus"),
        chrom=field("chrom"),
        start=start,
        end=end,
        sample=field("sample"),
        hap1_fasta=fasta("hap1_fasta"),
        hap2_fasta=fasta("hap2_fasta"),
        sv_hap=sv_hap,
    )


def _parse_int(text: str, name: str, path: Path, line_no: int) -> int:
    try:
        return int(text)
    except ValueError:
        raise InputError(f"{path}:{line_no}: column {name} must be an integer, got {text!r}") from None


def read_single_sequence(path: Path) -> str:
    """Read the single FASTA record of `path` (optionally gzipped), upper-cased."""
    path = Path(path)
    opener = gzip.open if path.suffix == ".gz" else open
    if not path.exists():
        raise InputError(f"{path}: call haplotype FASTA does not exist")
    chunks: list[str] = []
    headers = 0
    with opener(path, "rt") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                headers += 1
                if headers > 1:
                    raise InputError(f"{path}: expected exactly one FASTA record, found more")
                continue
            chunks.append(line)
    sequence = "".join(chunks).upper()
    if not sequence:
        raise InputError(f"{path}: FASTA record has no sequence")
    unsupported = sorted(set(sequence) - SUPPORTED_BASES)
    if unsupported:
        raise InputError(f"{path}: unsupported base(s) {''.join(unsupported)} (supported: ACGTN)")
    return sequence
