"""Identity metric over two sequences.

Primary metric (SPEC section 5): edit-distance identity on each flank,

    id = 1 - ed / max(len_a, len_b)

with the global edit distance (`edlib` mode NW). Flanks are expected to be indel-poor, so
this is essentially Hamming distance but costs nothing extra when an indel is present.
"""

import re

import edlib

# One run of edlib's alignment CIGAR: '=' match, 'X' substitution, 'I'/'D' gap.
_VARIANT_OP = re.compile(r"(\d+)([=XID])")


def edit_identity(a: str, b: str) -> float:
    """Global edit-distance identity of two sequences, in [0, 1]."""
    if not a and not b:
        return 1.0
    if not a or not b:
        return 0.0
    distance = edlib.align(a, b, mode="NW", task="distance")["editDistance"]
    return 1.0 - distance / max(len(a), len(b))


def count_variant_columns(a: str, b: str) -> int:
    """Sites at which two sequences differ, from their global alignment.

    Every substitution column counts as one site; a run of inserted or deleted bases counts as
    one site, the way one indel record describes one variant. On a SNP-only panel this is
    exactly the number of records the individual is heterozygous at, which is how the VCF mode
    counts informative sites — that equality is what makes the two panel modes interchangeable
    (see `tests/test_panel_fasta.py`).
    """
    if not a or not b:
        return 0
    cigar = edlib.align(a, b, mode="NW", task="path")["cigar"]
    sites = 0
    for length_text, operation in _VARIANT_OP.findall(cigar):
        if operation in "ID":
            sites += 1
        elif operation == "X":
            sites += int(length_text)
    return sites
