"""Panel haplotype sequences supplied directly as FASTA (panel input mode 2, SPEC section 3).

Contract: a TSV whose header is `sample hap fasta`, one row per panel haplotype. `hap` is 1 or
2 and names which of the individual's two panel haplotypes the record is; `fasta` holds exactly
one record — that haplotype's sequence over the locus region, framed like the call haplotype
(`chrom:(start-margin)..(end+margin)`). Relative paths resolve against the TSV's directory.

This mode is upstream-agnostic: the sequences can come from assemblies, from graph paths, from
a phasing pipeline, or from `bcftools consensus` itself. Nothing here decodes a VCF, so this
mode needs neither `bcftools` nor a panel VCF.

Because there is no locus column, one TSV describes one locus region: a run whose manifest
frames more than one region is refused rather than scored against the wrong framing
(`FastaPanelSource` in `hapmatch.haplotypes`).
"""

import csv
from pathlib import Path

from hapmatch.errors import InputError
from hapmatch.manifest import read_single_sequence

COLUMNS = ("sample", "hap", "fasta")
HAPLOTYPES = (1, 2)


class PanelFasta:
    """The `--panel-fasta` TSV: one FASTA path per (sample, haplotype), read on demand."""

    def __init__(self, path: Path) -> None:
        self.path = Path(path)
        if not self.path.exists():
            raise InputError(f"{self.path}: panel-fasta TSV does not exist")
        base = self.path.parent
        self._fastas: dict[tuple[str, int], Path] = {}
        self._lines: dict[tuple[str, int], int] = {}
        samples: list[str] = []
        with self.path.open("r", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            columns = tuple(reader.fieldnames or ())
            missing = [name for name in COLUMNS if name not in columns]
            if missing:
                raise InputError(f"{self.path}: panel-fasta TSV is missing column(s): {', '.join(missing)}")
            unknown = [name for name in columns if name not in COLUMNS]
            if unknown:
                raise InputError(
                    f"{self.path}: panel-fasta TSV has unsupported column(s): {', '.join(unknown)} "
                    f"(supported: {', '.join(COLUMNS)})"
                )
            for line_no, row in enumerate(reader, start=2):
                sample, haplotype, fasta = self._parse_row(row, base, line_no)
                key = (sample, haplotype)
                if key in self._fastas:
                    raise InputError(
                        f"{self.path}:{line_no}: duplicate row for sample {sample!r} haplotype "
                        f"{haplotype} (already given on line {self._lines[key]})"
                    )
                self._fastas[key] = fasta
                self._lines[key] = line_no
                if sample not in samples:
                    samples.append(sample)
        if not self._fastas:
            raise InputError(f"{self.path}: panel-fasta TSV has no data rows")
        self.samples = tuple(samples)
        self._samples = frozenset(samples)
        self._sequences: dict[tuple[str, int], str] = {}

    def has_sample(self, sample: str) -> bool:
        return sample in self._samples

    def haplotype(self, sample: str, haplotype: int) -> str:
        """Panel haplotype sequence of `sample`, upper-cased; cached for the run."""
        key = (sample, haplotype)
        cached = self._sequences.get(key)
        if cached is not None:
            return cached
        path = self._fastas.get(key)
        if path is None:
            raise InputError(f"{self.path}: no row for sample {sample!r} haplotype {haplotype}")
        sequence = read_single_sequence(path)
        self._sequences[key] = sequence
        return sequence

    def _parse_row(self, row: dict[str, str], base: Path, line_no: int) -> tuple[str, int, Path]:
        def field(name: str) -> str:
            value = (row.get(name) or "").strip()
            if not value:
                raise InputError(f"{self.path}:{line_no}: empty value for column {name}")
            return value

        sample = field("sample")
        haplotype_text = field("hap")
        try:
            haplotype = int(haplotype_text)
        except ValueError:
            raise InputError(
                f"{self.path}:{line_no}: column hap must be 1 or 2, got {haplotype_text!r}"
            ) from None
        if haplotype not in HAPLOTYPES:
            raise InputError(f"{self.path}:{line_no}: column hap must be 1 or 2, got {haplotype}")
        fasta = Path(field("fasta"))
        path = fasta if fasta.is_absolute() else (base / fasta).resolve()
        return sample, haplotype, path
