# likegt-hapmatch

Assign the two haplotype sequences that a structural-variant caller emits for one individual at
one locus to that individual's two phased panel haplotypes — **which haplotype background does the
structural allele sit on?**

This is a **one-bit assignment** between two known sequences, not a phaser. It refuses instead of
guessing: a sample that is not in the panel is reported as `OUT_OF_PANEL`, and a call that does not
fit either panel haplotype well enough is reported as `NO_MATCH` or `AMBIGUOUS`. `SPEC.md` is the
contract this implementation follows.

## Install

```sh
python -m venv .venv && . .venv/bin/activate
pip install -e .
```

Requirements: Python >= 3.10, `numpy`, `pysam`, `edlib` (installed by pip), and a **`bcftools`
>= 1.10 executable on `PATH`** — panel haplotype sequences are built with
`bcftools consensus -s SAMPLE -H 1|2`, so a missing or too-old `bcftools` is a hard error with that
message. `hapmatch` does not decode the VCF itself.

## Usage

```sh
hapmatch \
  --calls  calls.tsv \
  --panel  panel.phased.vcf.gz \
  --ref    ref.fa \
  --out    results            # writes results.tsv and results.summary.json

# equivalent, without installing the console script:
python -m hapmatch --calls calls.tsv --panel panel.phased.vcf.gz --ref ref.fa --out results
```

Options (defaults in brackets):

| option | meaning |
| --- | --- |
| `--calls FILE` | TSV manifest, one row per (locus, sample) — see below |
| `--panel FILE` | phased panel VCF (bgzipped and tabix/CSI-indexed) |
| `--ref FILE` | reference FASTA matching the VCF (indexed; `.fai` is created if missing) |
| `--out PREFIX` | output prefix; writes `<prefix>.tsv` and `<prefix>.summary.json` |
| `--sv-bed FILE` | BED (0-based, half-open) of intervals to mask; without it the mask is `start..end` from the manifest |
| `--margin INT` | flanking bp extracted on each side of the locus `[20000]` |
| `--identity FLOAT` | minimum identity to accept a match `[0.98]` |
| `--margin-min FLOAT` | required score margin between best and second-best assignment `[0.002]` |
| `--min-markers INT` | informative panel sites required in each flank `[10]` |

## Input contract

`--calls` is a TSV with a header line and one row per (locus, sample):

```
locus  chrom  start  end  sample  hap1_fasta  hap2_fasta  [sv_hap]
```

* `start` / `end` — the like-GT locus span, **1-based inclusive** (VCF convention). `--sv-bed`
  intervals are a real BED: **0-based half-open**. Both describe the same interval; the tool accepts
  each in its own convention.
* `hap1_fasta`, `hap2_fasta` — FASTA files (plain or `.fa.gz`) with **exactly one record each**: the
  call's haplotype sequence. The two records are *unordered with respect to allele*: `hap1_fasta` is
  not "the structural one", the tool decides which panel haplotype each corresponds to. Relative
  paths are resolved against the manifest's directory.
* `sv_hap` — optional, `1` or `2`: the caller's own label of which of its two sequences carries the
  structural allele. It is used only to fill the `sv_allele_on_panel_hap` output column. Without it
  that column is `NA`.
* The call haplotype must be framed exactly as `chrom:(start - margin)..(end + margin)` of the
  reference: its **first `left flank` bases are the left flank and its last `right flank` bases are
  the right flank**, with the structural allele in between (any length). Anything outside that
  framing is not interpretable from the sequence alone, so a mask (`--sv-bed` row, or `start..end`)
  that reaches outside `start - margin .. end + margin` is a hard error rather than a silent
  reinterpretation.
* `--panel` must be **phased**. Unphased heterozygous genotypes in a scored flank are a hard error
  (bcftools would silently fall back to the reference allele); phase the panel first. Missing
  genotypes (`./.`) are treated as reference by `bcftools consensus`.

## What it does

1. Fetch `[start - margin, end + margin]` from the reference.
2. Build the sample's two panel haplotype sequences with `bcftools consensus -s SAMPLE -H 1|2` for
   the left flank and for the right flank. A sample absent from the panel is `OUT_OF_PANEL`.
3. Split the region into **left flank**, **masked SV interval**, **right flank**. Count informative
   panel sites per flank (sites where the sample's two panel haplotypes differ). Below `--min-markers`
   in either flank → `LOW_MARKERS`.
4. Score both assignments — `call1→panel1, call2→panel2` and `call1→panel2, call2→panel1` — with
   `score = id_left + id_right`, where each flank identity is the edit-distance identity
   (`1 - edit / max(len)` from `edlib`, so indels are handled) summed over both call haplotypes.
   **The SV interval is never scored**: it is precisely where the two haplotypes are structurally
   different, so scoring it measures the SV, not the background.
5. Decide, emit one row.

## Status vocabulary

| status | meaning | what to do |
| --- | --- | --- |
| `ASSIGNED` | best score beats second best by at least `--margin-min`, each flank alone prefers the same assignment, and best identity is at least `--identity` | use the assignment |
| `AMBIGUOUS` | the top two assignments are within `--margin-min` of each other, **or** the left and right flanks prefer opposite assignments | look at the row, not the bit — in particular for `flank_agree=false`, which is the informative recombinant case (see limits) |
| `NO_MATCH` | best identity is below `--identity`: these call haplotypes do not look like this individual's panel haplotypes | the sample is not this individual, the locus is mis-assembled, or the panel is wrong |
| `OUT_OF_PANEL` | the `sample` is not a column of the panel VCF | add the sample to a phased panel first — `hapmatch` will not phase it |
| `LOW_MARKERS` | a flank holds fewer than `--min-markers` informative sites, so the assignment cannot be decided | re-run the caller with a larger `--margin` |

`NO_MATCH` is checked before `AMBIGUOUS`: a call that is not similar to either assignment is a
`NO_MATCH` even if the two assignments are also close to each other.

`hap1_panel` / `hap2_panel` always report the best (rank 1) assignment, including for `AMBIGUOUS`
and `NO_MATCH` rows — the status says how much to trust it. They are `NA` for `OUT_OF_PANEL` and
`LOW_MARKERS`, where no assignment was scored.

## Output

`<out>.tsv`, one row per manifest row, in manifest order:

```
locus chrom sample status hap1_panel hap2_panel id_left_best id_right_best id_total_best
margin flank_agree n_markers_left n_markers_right sv_allele_on_panel_hap note
```

* `hap1_panel` / `hap2_panel` ∈ {1, 2}: the panel haplotype that call haplotype 1 / 2 maps to;
  `NA` when nothing was scored.
* `id_left_best`, `id_right_best` — mean edit-distance identity over the two call haplotypes for the
  best assignment, per flank, in `[0, 1]`.
* `id_total_best` — mean of the two flank identities; this is the number compared to `--identity`.
* `margin` — `score(best) - score(second)`, where `score = id_left + id_right` summed over both call
  haplotypes, so it lives on a 0–4 scale (`--margin-min` is on that scale).
* `flank_agree` — `true` when the left flank alone and the right flank alone both prefer the best
  assignment.
* `n_markers_left`, `n_markers_right` — informative panel sites used in each flank.
* `sv_allele_on_panel_hap` — derived from the caller's optional `sv_hap` label: the panel haplotype
  the structural allele sits on (`NA` without `sv_hap`).
* `note` — machine-readable reason, no spaces, e.g. `ok`,
  `margin_below_min(0.000100<0.002000)`, `flank_disagreement(left=12,right=21)`,
  `identity_below_min(0.939925<0.980000)`, `low_markers(left=3,right=41,min=10)`, `out_of_panel`.

`<out>.summary.json` holds `n_rows`, `counts_by_status`, the distribution of `id_total_best`
(`n, min, q05, median, mean, max`), `per_locus_failure_counts` (non-`ASSIGNED` rows per locus) and
the scoring arguments. Both files are byte-identical between two runs on the same input: no
timestamps, fixed float precision, manifest row order.

## Worked example

`example/` is a small synthetic dataset (reference 90 kb, 4 phased samples, 3 call rows) generated by
`python tests/generate_example_data.py`:

```sh
hapmatch --calls example/calls.tsv --panel example/panel.vcf.gz --ref example/ref.fa --out example/out
```

```
locus        chrom  sample   status        hap1_panel  hap2_panel  id_left_best  id_right_best  id_total_best  margin    flank_agree  n_markers_left  n_markers_right  sv_allele_on_panel_hap  note
demo_locus1  demo1  HG00438  ASSIGNED      2           1           0.999650      0.999500       0.999575       0.048500  true         246             240              2                       ok
demo_locus2  demo1  HG00621  NO_MATCH      2           1           0.939525      0.940325       0.939925       0.000100  false        241             240              2                       identity_below_min(0.939925<0.980000)
demo_locus3  demo1  HG99999  OUT_OF_PANEL  NA          NA          NA            NA             NA             NA        NA           NA              NA               NA                      out_of_panel
```

`demo_locus1` is a real call for HG00438: the structural allele (a 1 kb deletion) sits on panel
haplotype 2, recovered with identity 0.9996 and a comfortable margin. `demo_locus2` carries
haplotype sequences simulated from HG00438 but labelled `HG00621`; identity drops to 0.94 and the
row is refused. `demo_locus3` names a sample that is not in the panel, so nothing is scored.

## Validation

`pytest` (47 tests, ~40 s, no network; needs `bcftools` on `PATH`) covers SPEC section 7 items 1–4
on synthetic data generated in the test session:

* **Self-recovery** (`tests/test_recovery.py`): 108 simulated calls per cell, 0% / 0.1% / 1%
  sequencing error × 100 bp / 1 kb / 10 kb SV, deletion and insertion, the SV alternating between
  panel haplotypes. 108/108 correct in every cell; the SPEC gate is >= 95% at 1% error with a 10 kb
  SV.
* **Masking necessity** (`tests/test_masking.py`): at 10 kb SV / 1% error, scoring the flanks only
  assigns 100% of calls correctly, while scoring the SV interval too drops best identity to
  0.84–0.90, below the acceptance threshold, so 0% of calls are `ASSIGNED` (they are all refused as
  `NO_MATCH`). Rank-1 ordering survives, which is exactly why the identity level is what masking
  protects.
* **Determinism** (`tests/test_cli.py`): two runs produce byte-identical `.tsv` and
  `.summary.json`.
* **Failure honesty** (`tests/test_failure_honesty.py`): calls from individual A labelled as
  individual B return `NO_MATCH` (never `ASSIGNED`); unrelated random sequences return `NO_MATCH`.

SPEC section 7.5 (real-data smoke on >= 3 loci with the HPRC panel VCF) is **not** part of the
suite: it needs a phased HPRC panel VCF next to a matching reference, which the tests cannot ship.
No code change is needed for it — point `--panel` and `--ref` at the panel and run, then look at
`counts_by_status` in the summary.

```sh
.venv/bin/python -m pytest -q          # whole suite
.venv/bin/python -m pytest -q -s tests/test_recovery.py   # print the accuracy table
```

## Limits (read before trusting a bit)

* **Samples absent from the panel cannot be assigned.** The tool reports `OUT_OF_PANEL` and stops;
  it will not phase or impute.
* **`AMBIGUOUS` with `flank_agree=false` is the informative case, not a bug.** A call haplotype
  whose left flank matches one panel haplotype and whose right flank matches the other is a
  *recombinant*: the SV sits at a haplotype switch point. There is no single correct answer to
  "which background is the SV on", and reporting it as `AMBIGUOUS` is the point of having this
  status. Do not filter those rows away.
* **The tool assigns background, not descent.** The best-matching panel haplotype need not be the
  true ancestral lineage: an extinct or unsampled lineage can leave a call haplotype closest to a
  panel haplotype that is merely its nearest relative among the samples present.
* **Masking assumes the caller's `start`/`end` (or `--sv-bed` row) delineates the SV.** Imprecise
  breakpoints leak structural difference into the flanks, which lowers flank identity and can show
  up as `AMBIGUOUS` or `NO_MATCH`. Check `id_left_best` / `id_right_best` for that signature; do not
  assume the flanks are clean.
* **Identity separates individuals only when they are more divergent than `1 - --identity` over the
  flanks.** Real human individuals differ by ~0.1%, i.e. far less than the default 2% threshold, so
  on real data a single-locus flank comparison cannot tell individual A from individual B by identity
  alone; the mismatched-call protection demonstrated in the tests uses a synthetic panel with ~4%
  between-individual divergence. On real data, "the sample label is wrong" is caught by panel
  bookkeeping, not by identity.
* **Flanks are not widened.** SPEC section 4.3 allows widening a marker-poor flank; this
  implementation reports `LOW_MARKERS` instead, because the call haplotype is framed at
  `start - margin .. end + margin` and extending a flank silently reinterprets which bases of the
  caller's sequence belong to it. Measured: doing so turns correctly simulated calls into identity
  ~0.74 and `NO_MATCH`. If a flank is marker-poor, re-run the caller with a larger margin.
* Sequencing error is only exercised as substitutions in the tests; the identity metric itself is
  edit-distance based, so small indels in a flank are handled but not simulated.
* Score margin and identities are one-locus evidence. Aggregating haplotypes across many loci is a
  different (downstream) problem, out of scope here.

## Repository layout

```
hapmatch/        package: cli, pipeline, geometry, consensus (bcftools), identity, assign, report
tests/           pytest suite plus synthdata.py and generate_example_data.py
example/         committed synthetic reference + phased panel + calls so the tool runs out of the box
SPEC.md          the contract
```
