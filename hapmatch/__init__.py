"""hapmatch: assign LIKE-GT call haplotypes to phased panel haplotype backgrounds."""

__version__ = "0.1.0"

from hapmatch.assign import AMBIGUOUS, ASSIGNED, LOW_MARKERS, NO_MATCH, OUT_OF_PANEL

__all__ = [
    "AMBIGUOUS",
    "ASSIGNED",
    "LOW_MARKERS",
    "NO_MATCH",
    "OUT_OF_PANEL",
    "__version__",
]
