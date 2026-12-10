"""The committed `example/` dataset must be exactly what tests/generate_example_data.py builds.

This keeps the checked-in data honest: it is generated, not hand-edited, and the README's worked
example therefore stays reproducible.
"""

import gzip
from pathlib import Path

from tests.generate_example_data import build

MAX_FILE_BYTES = 1024 * 1024


def _text(path: Path) -> str:
    if path.suffix == ".gz":
        with gzip.open(path, "rt") as handle:
            return handle.read()
    return path.read_text()


def test_example_data_matches_its_generator(tmp_path: Path, example_dir: Path) -> None:
    rebuilt = build(tmp_path / "example")
    committed = sorted(
        path.relative_to(example_dir) for path in example_dir.rglob("*") if path.is_file()
    )
    assert committed, "example/ is empty"
    for name in committed:
        regenerated = rebuilt / name
        assert regenerated.is_file(), f"{name} is missing from the generator output"
        if name.suffix == ".tbi":
            # Tabix index bytes depend on the tabix build; the VCF it indexes is compared below.
            assert regenerated.stat().st_size > 0
            continue
        assert _text(regenerated) == _text(example_dir / name), f"{name} differs from the generator"


def test_example_data_files_are_small(example_dir: Path) -> None:
    for path in example_dir.rglob("*"):
        if path.is_file():
            assert path.stat().st_size < MAX_FILE_BYTES, f"{path} exceeds 1 MB"
