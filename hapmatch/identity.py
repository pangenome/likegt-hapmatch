"""Identity metric over two sequences.

Primary metric (SPEC section 5): edit-distance identity on each flank,

    id = 1 - ed / max(len_a, len_b)

with the global edit distance (`edlib` mode NW). Flanks are expected to be indel-poor, so
this is essentially Hamming distance but costs nothing extra when an indel is present.
"""

import edlib


def edit_identity(a: str, b: str) -> float:
    """Global edit-distance identity of two sequences, in [0, 1]."""
    if not a and not b:
        return 1.0
    if not a or not b:
        return 0.0
    distance = edlib.align(a, b, mode="NW", task="distance")["editDistance"]
    return 1.0 - distance / max(len(a), len(b))
