# Real-density assignment test (chr7:48.43 Mb, ABCA13 locus)

Run: `tools/real_density_check.py`. Panel and calls are built from the **delivered 1000G
ARG's actual phased haplotypes**, so marker density, linkage and heterozygosity are real;
only the base identities are synthetic (reference base from GRCh38, alternate = its
complement, applied where the ARG genotype is 1). Calls are exact copies of panel
haplotypes with half the orientations randomly swapped, so the correct answer is known and
the tool must determine orientation rather than assume it.

## What the marker counts actually are

The tool counts `n_informative` as sites where **that individual's own two panel
haplotypes differ** — the right definition, and much stricter than panel polymorphism.
This is the key number, and it is not the panel's variant count.

| quantity | value |
|---|---|
| ARG variants in the 40 kb window | 224 (1 per 178 bp) |
| panel-polymorphic sites, left / right flank | 116 / 88 |
| **per-sample HET sites, left flank** | **median 12** (min 0, max 97) |
| **per-sample HET sites, right flank** | **median 27** (min 0, max 68) |

## Result (flanks 18 kb each side, SV interval 4 kb masked)

| outcome | count | correctness |
|---|---|---|
| ASSIGNED | 6 / 15 | **6/6 correct**, identity 0.9999, margin 0.008-0.014 |
| LOW_MARKERS | 9 / 15 | refused — correctly, not silently guessed |
| AMBIGUOUS / NO_MATCH / WRONG | 0 | — |

## Conclusion

**When the individual carries enough heterozygous sites in the flanks, assignment is exact;
when they don't, the tool refuses rather than guessing.** The binding constraint is the
*sample's own heterozygosity*, not panel polymorphism: at 18 kb flanks the median sample
has 12 informative sites on the left, so roughly 60% fall below the 10-marker gate.

Since het count scales with flank width, the gate is passed for the median sample at
roughly 30 kb per flank (~32 kb margin), and for the 20-marker requirement of the accuracy
curve at roughly 30-40 kb.

## Caveats

- Base identities are synthetic; the haplotype *structure* (which is what determines
  marker counts and shared patterns) is real.
- Calls are exact copies of panel haplotypes — no sequencing error and no structural
  variant. This is therefore an **upper bound** on accuracy, and a best case on precision
  for the assignment itself.
- One locus, 15 samples. The per-sample het distribution (not the accuracy) is the part
  that generalises, and it is sample- and locus-specific.
- The extraction route through `vg` was abandoned: `hprc-v2.1-mc-grch38.gbz` exposes only
  the two reference paths via `vg paths -L`, and its haplotype names are GBWT threads that
  this GBZ does not carry for query (`error[VPKG::load_one]: Correct input type not found
  while loading gbwt::GBWT`). `agc` is not installed, so the assembly archive could not be
  used either.
