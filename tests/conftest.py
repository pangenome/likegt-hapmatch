"""Session fixtures: the realistic panel, the dense plumbing panel, and `example/`.

See tests/harness.py for what the two grids are for. Panels, simulated calls and example data are
session-scoped because they are the expensive part of the suite; per-test runs write their own
manifests and outputs into `tmp_path`.
"""

import shutil
from pathlib import Path

import pytest

from tests.generate_example_data import EXAMPLE_DIR
from tests.harness import DENSE_GRID, REALISTIC_GRID, build_grid_panel
from tests.synthdata import (
    DENSE_PANEL_ARGS,
    REALISTIC_PANEL_ARGS,
    CallSimulator,
    SyntheticPanel,
)


@pytest.fixture(scope="session")
def bcftools_on_path() -> None:
    if shutil.which("bcftools") is None:
        pytest.skip("bcftools is not on PATH (see README installation notes)")


@pytest.fixture(scope="session")
def realistic_panel(bcftools_on_path: None, tmp_path_factory: pytest.TempPathFactory) -> SyntheticPanel:
    """Panel/individual density and divergence in the 1000G/HPRC regime."""
    return build_grid_panel(
        tmp_path_factory.mktemp("realistic_panel"), REALISTIC_GRID, REALISTIC_PANEL_ARGS
    )


@pytest.fixture(scope="session")
def realistic_simulator(
    realistic_panel: SyntheticPanel, tmp_path_factory: pytest.TempPathFactory
) -> CallSimulator:
    with CallSimulator(
        realistic_panel, tmp_path_factory.mktemp("realistic_calls"), margin=REALISTIC_GRID.margin
    ) as instance:
        yield instance


@pytest.fixture(scope="session")
def dense_panel(bcftools_on_path: None, tmp_path_factory: pytest.TempPathFactory) -> SyntheticPanel:
    """Unrealistically dense and divergent panel: plumbing tests only, never accuracy evidence."""
    return build_grid_panel(tmp_path_factory.mktemp("dense_panel"), DENSE_GRID, DENSE_PANEL_ARGS)


@pytest.fixture(scope="session")
def dense_simulator(dense_panel: SyntheticPanel, tmp_path_factory: pytest.TempPathFactory) -> CallSimulator:
    with CallSimulator(
        dense_panel, tmp_path_factory.mktemp("dense_calls"), margin=DENSE_GRID.margin
    ) as instance:
        yield instance


@pytest.fixture(scope="session")
def example_dir() -> Path:
    return EXAMPLE_DIR
