"""Three-part locus geometry: LEFT flank, masked SV interval, RIGHT flank.

All coordinates here are 0-based half-open. The SV interval is never scored (SPEC section 5).

The region `[start - margin, end + margin]` is split into exactly three parts, so the two flanks
are the two ends of the region. They are *not* widened when they are marker-poor, even though
SPEC section 4.3 allows widening: the call haplotype sequences are framed by the caller as
`[start - margin, end + margin]`, so extending a flank means reinterpreting which bases of the
call sequence belong to that flank. Measured on synthetic data, that silent reinterpretation
turns correctly-simulated calls into identity ~0.74 and NO_MATCH (see tests/test_geometry.py and
README limits). A marker-poor flank is therefore reported as LOW_MARKERS; the fix is to re-run
the caller with a larger `--margin`.
"""

from dataclasses import dataclass


@dataclass(frozen=True)
class Window:
    """A 0-based half-open interval on one contig."""

    start: int
    end: int

    def __post_init__(self) -> None:
        if self.end < self.start:
            raise ValueError(f"window end {self.end} precedes start {self.start}")

    @property
    def length(self) -> int:
        return self.end - self.start


@dataclass(frozen=True)
class LocusGeometry:
    """The extracted region split into left flank, masked SV interval and right flank."""

    region: Window
    left: Window
    sv: Window
    right: Window

    @property
    def left_length(self) -> int:
        return self.left.length

    @property
    def right_length(self) -> int:
        return self.right.length


@dataclass(frozen=True)
class MarkerScan:
    """Informative panel sites (panel haplotypes differ) and unphased hets in a window."""

    n_informative: int
    n_unphased_het: int


@dataclass(frozen=True)
class GeometryResult:
    """Outcome of geometry construction; `geometry` is None when markers are insufficient."""

    geometry: LocusGeometry | None
    n_markers_left: int
    n_markers_right: int


def locus_region(
    *, start: int, end: int, sv: Window, contig_length: int, margin: int
) -> Window:
    """The extracted region `[start - margin, end + margin]`, widened to hold `sv`.

    `start`/`end` are 1-based inclusive; the region is clamped to `[0, contig_length]`, which is
    the only reason the geometry needs the reference at all.
    """
    return Window(
        max(0, min(start - 1 - margin, sv.start)),
        min(contig_length, max(end + margin, sv.end)),
    )


def build_geometry(
    *,
    region: Window,
    sv: Window,
    min_markers: int,
    scan: "callable[[Window], MarkerScan]",
) -> GeometryResult:
    """Split `region` into left flank / SV interval / right flank.

    `sv` is the 0-based half-open interval to mask (see `locus_region` for the region itself).
    Returns `geometry=None` (with the marker counts) when either flank holds fewer than
    `min_markers` informative sites.
    """
    left = Window(region.start, max(region.start, sv.start))
    right = Window(min(region.end, sv.end), region.end)
    n_left = scan(left).n_informative
    n_right = scan(right).n_informative
    if n_left < min_markers or n_right < min_markers:
        return GeometryResult(None, n_left, n_right)
    return GeometryResult(LocusGeometry(region, left, sv, right), n_left, n_right)
