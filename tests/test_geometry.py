"""Geometry unit tests: the three-part split and the LOW_MARKERS decision (no bcftools)."""

from hapmatch.geometry import MarkerScan, Window, build_geometry


def _scan_from_markers(informative: int, unphased: int = 0):
    """Fake marker scan returning a fixed count for every window."""

    def scan(window: Window) -> MarkerScan:
        return MarkerScan(n_informative=informative, n_unphased_het=unphased)

    return scan


def test_geometry_splits_region_into_flanks_and_masked_sv() -> None:
    sv = Window(1500, 2500)
    result = build_geometry(
        start=1001,
        end=3000,
        sv=sv,
        contig_length=10000,
        margin=1000,
        min_markers=10,
        scan=_scan_from_markers(10),
    )
    geometry = result.geometry
    assert geometry is not None
    assert geometry.region == Window(0, 4000)
    assert geometry.left == Window(0, 1500)
    assert geometry.right == Window(2500, 4000)
    assert geometry.sv == sv
    assert geometry.left_length + geometry.right_length == 3000


def test_geometry_flanks_are_the_two_ends_of_the_region() -> None:
    result = build_geometry(
        start=2001,
        end=4000,
        sv=Window(3000, 3200),
        contig_length=10000,
        margin=2000,
        min_markers=0,
        scan=_scan_from_markers(0),
    )
    geometry = result.geometry
    assert geometry is not None
    assert geometry.left == Window(0, 3000)
    assert geometry.right == Window(3200, 6000)


def test_geometry_reports_low_markers_instead_of_widening() -> None:
    # Flanks are never widened: the caller framed the call haplotype at this margin, so a
    # marker-poor flank is a loud LOW_MARKERS, not a silent reinterpretation of the sequence.
    result = build_geometry(
        start=5001,
        end=6000,
        sv=Window(5000, 6000),
        contig_length=20000,
        margin=10,
        min_markers=5,
        scan=_scan_from_markers(0),
    )
    assert result.geometry is None
    assert result.n_markers_left == 0
    assert result.n_markers_right == 0


def test_geometry_reports_low_markers_when_one_flank_is_below_the_minimum() -> None:
    counts = {Window(0, 5000): 10, Window(6000, 11000): 9}
    calls = []

    def scan(window: Window) -> MarkerScan:
        calls.append(window)
        return MarkerScan(n_informative=counts.get(window, 100), n_unphased_het=0)

    result = build_geometry(
        start=5001,
        end=6000,
        sv=Window(5000, 6000),
        contig_length=20000,
        margin=5000,
        min_markers=10,
        scan=scan,
    )
    assert result.geometry is None
    assert (result.n_markers_left, result.n_markers_right) == (10, 9)
    assert calls == [Window(0, 5000), Window(6000, 11000)]


def test_geometry_clamps_region_to_the_contig() -> None:
    result = build_geometry(
        start=1,
        end=100,
        sv=Window(0, 100),
        contig_length=150,
        margin=1000,
        min_markers=0,
        scan=_scan_from_markers(0),
    )
    geometry = result.geometry
    assert geometry is not None
    assert geometry.region == Window(0, 150)
    assert geometry.left == Window(0, 0)
    assert geometry.right == Window(100, 150)
