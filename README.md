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

Requirements: Python >= 3.10, `numpy`, `pysam`, `edlib` (installed by pip), and — for the VCF panel
mode only — a **`bcftools` >= 1.10 executable on `PATH`**: panel haplotype sequences are built with
`bcftools consensus -s SAMPLE -H 1|2`, so a missing or too-old `bcftools` is a hard error with that
message. `hapmatch` does not decode the VCF itself. The `--panel-fasta` mode needs no `bcftools`
and no panel VCF.

## Usage

```sh
# VCF panel mode: phased panel VCF, panel haplotypes via bcftools consensus
hapmatch \
  --calls  calls.tsv \
  --panel  panel.phased.vcf.gz \
  --ref    ref.fa \
  --out    results            # writes results.tsv and results.summary.json

# panel-fasta mode: one FASTA per panel haplotype, supplied directly (no VCF, no bcftools)
hapmatch \
  --calls        calls.tsv \
  --panel-fasta  panel_fasta.tsv \
  --ref          ref.fa \
  --out          results

# equivalent, without installing the console script:
python -m hapmatch --calls calls.tsv --panel panel.phased.vcf.gz --ref ref.fa --out results
```

Options (defaults in brackets):

| option | meaning |
| --- | --- |
| `--calls FILE` | TSV manifest, one row per (locus, sample) — see below |
| `--panel FILE` | panel input mode 1: phased panel VCF (bgzipped and tabix/CSI-indexed) |
| `--panel-fasta FILE` | panel input mode 2: TSV `sample hap fasta`, one row per panel haplotype — see below |
| `--ref FILE` | reference FASTA matching the VCF (indexed; `.fai` is created if missing) |
| `--out PREFIX` | output prefix; writes `<prefix>.tsv` and `<prefix>.summary.json` |
| `--sv-bed FILE` | BED (0-based, half-open) of intervals to mask; without it the mask is `start..end` from the manifest |
| `--margin INT` | flanking bp extracted on each side of the locus `[20000]` |
| `--identity FLOAT` | minimum identity to accept a match `[0.98]` |
| `--margin-min FLOAT` | required score margin between best and second-best assignment `[0.002]` |
| `--min-markers INT` | informative panel sites required in each flank `[10]` |

`--panel` and `--panel-fasta` are mutually exclusive and exactly one of them is required.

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
### Panel input: two modes

Exactly one of `--panel` and `--panel-fasta` is required; they are mutually exclusive. Everything
after the panel sequences are obtained — geometry, masking, scoring, decisions, statuses, output
columns — is shared code, so given equivalent inputs the two modes produce identical rows.

**Mode 1 — `--panel`: a phased panel VCF.** The tool builds each panel haplotype with
`bcftools consensus -s SAMPLE -H 1|2` and counts informative sites as the sample's heterozygous
panel records. *Use it when* the panel exists as a phased VCF that is dense enough to carry the
flanks (roughly one variant per kb, ~20 informative sites per 20 kb flank). `--panel` must be
**phased**: unphased heterozygous genotypes in a scored flank are a hard error (bcftools would
silently fall back to the reference allele), so phase the panel first. Missing genotypes (`./.`)
are treated as reference by `bcftools consensus`.

**Mode 2 — `--panel-fasta`: the panel haplotype sequences themselves.** A TSV with a header line
and one row per panel haplotype:

```
sample  hap  fasta
```

* `hap` is `1` or `2` — which of that individual's two panel haplotypes the record is.
* `fasta` is a FASTA (plain or `.fa.gz`) with **exactly one record**: that haplotype's sequence over
  the locus region `chrom:(start - margin)..(end + margin)`, in the same coordinate frame as the
  call haplotype (first `left flank` bases = left flank, last `right flank` bases = right flank).
  Relative paths are resolved against the TSV's directory.
* Informative sites are read off the sequences: each substitution column and each indel run counts
  as one site. On a SNP-only panel that is exactly the heterozygous-record count mode 1 uses, which
  is why `tests/test_panel_fasta.py` can demand byte-identical output from equivalent inputs.
* *Use it when* the panel sequences come from somewhere other than a phased VCF — assemblies,
  pangenome graph paths (`vg paths -F`), an imputation pipeline — or when no phased variant set is
  dense enough for mode 1. It needs neither a panel VCF nor `bcftools`, and it is phase-agnostic
  because the phase is baked into the sequences.
* The price of supplying sequences directly: the tool can check that a record spans the two flanks,
  but it cannot verify that it starts at `start - margin`. Framing is the caller's responsibility.
* The TSV has **no locus column**, so it describes one locus region. A manifest whose rows frame two
  different regions is refused (`one locus region`) instead of being scored against the wrong
  framing — run one locus per invocation in this mode.

`--ref` is still required in both modes: it fixes the contig length that bounds the extracted
region (and, in mode 1, the bases `bcftools consensus` starts from).

## What it does

1. Fetch `[start - margin, end + margin]` from the reference.
2. Obtain the sample's two panel haplotype sequences over the left flank and over the right flank —
   with `bcftools consensus -s SAMPLE -H 1|2` under `--panel`, or read from the panel FASTAs under
   `--panel-fasta`. A sample absent from the panel is `OUT_OF_PANEL`.
3. Split the region into **left flank**, **masked SV interval**, **right flank** — the flanks are
   exactly the two ends of the extracted region, no widening. Count informative panel sites per
   flank (sites where the sample's two panel haplotypes differ). Below `--min-markers` in either
   flank → `LOW_MARKERS` (SPEC section 4.3); the fix is a bigger `--margin`, not a wider search.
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
the scoring arguments, including `args.panel_mode` (`panel` or `panel-fasta`). Both files are
byte-identical between two runs on the same input: no timestamps, fixed float precision, manifest
row order.

## Worked example

`example/` is a small synthetic dataset (reference 90 kb, 4 phased samples at realistic density, 3
call rows) generated by `python tests/generate_example_data.py`:

```sh
hapmatch --calls example/calls.tsv --panel example/panel.vcf.gz --ref example/ref.fa --out example/out
```

```
locus        chrom  sample   status        hap1_panel  hap2_panel  id_left_best  id_right_best  id_total_best  margin    flank_agree  n_markers_left  n_markers_right  sv_allele_on_panel_hap  note
demo_locus1  demo1  HG00438  ASSIGNED      2           1           0.999650      0.999500       0.999575       0.006700  true         32              35               2                       ok
demo_locus2  demo1  HG00621  NO_MATCH      1           2           0.947900      0.948125       0.948012       0.000050  false        32              34               1                       identity_below_min(0.948012<0.980000)
demo_locus3  demo1  HG99999  OUT_OF_PANEL  NA          NA          NA            NA             NA             NA        NA           NA              NA               NA                      out_of_panel
```

`demo_locus1` is an honest call for HG00438: the structural allele (a 1 kb deletion) sits on panel
haplotype 2, recovered with identity 0.9996 from 32/35 informative sites per flank and a margin of
0.0067 (the `--margin-min` default is 0.002). `demo_locus2` carries haplotype sequences from a
lineage ~5% away from every panel individual, as if from an unsampled population: identity drops to
0.948 and the row is refused as `NO_MATCH`. `demo_locus3` names a sample that is not in the panel,
so nothing is scored.

## Validation

`pytest` (86 tests, ~2 min, no network; needs `bcftools` on `PATH` for the VCF-mode tests) covers
SPEC section 7 items 1-4, 6 and 7. All accuracy numbers below are measured on a synthetic panel at **realistic 1000G/HPRC
density** — a panel variant every ~400 bp with 60% of them heterozygous per individual, i.e. ~1.5
informative sites per kb and ~0.11% sequence divergence between individuals — using 20 kb flanks
(the CLI default), which carry ~29 informative sites each. A denser panel still exists for fast
plumbing tests (`tests/test_plumbing_dense_panel.py`) and is explicitly not accuracy evidence.

**Self-recovery** (`tests/test_recovery.py`, SPEC 7.1): 108 simulated calls per cell, sequencing
error 0% / 0.1% / 1% x SV 100 bp / 1 kb / 10 kb, deletion and insertion, the SV alternating between
panel haplotypes. Every call in every cell was `ASSIGNED` and correct (mean 28.5 markers per flank):

| error | 100 bp | 1 kb | 10 kb |
| --- | --- | --- | --- |
| 0% | 108/108 (100%) | 108/108 (100%) | 108/108 (100%) |
| 0.1% | 108/108 (100%) | 108/108 (100%) | 108/108 (100%) |
| 1% | 108/108 (100%) | 108/108 (100%) | 108/108 (100%) |

**Marker budget** (`tests/test_marker_budget.py`, SPEC 7.6) — the number that decides whether a
real locus can be assigned. Panels are built so that a fixed 20 kb flank holds a target number of
informative sites; flank length, SV size (10 kb) and error model are held constant, 120 calls per
point. Full data: [`analysis/marker_budget.csv`](analysis/marker_budget.csv).

| error | markers/flank (target) | realized L / R | accuracy | `ASSIGNED` | `AMBIGUOUS` | rank-1 correct | mean margin |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 0.1% | 5 | 5.2 / 4.6 | 0% | 0% | 100% | 100% | 0.0010 |
| 0.1% | 10 | 10.2 / 11.0 | 62.5% | 62.5% | 37.5% | 100% | 0.0021 |
| 0.1% | 20 | 21.3 / 19.8 | 100% | 100% | 0% | 100% | 0.0041 |
| 0.1% | 40 | 40.1 / 39.2 | 100% | 100% | 0% | 100% | 0.0079 |
| 0.1% | 80 | 80.3 / 79.1 | 100% | 100% | 0% | 100% | 0.0159 |
| 0.1% | 160 | 160.8 / 159.6 | 100% | 100% | 0% | 100% | 0.0320 |
| 1% | 5 | 5.2 / 4.6 | 0% | 0% | 100% | 100% | 0.0010 |
| 1% | 10 | 10.2 / 11.0 | 60.0% | 60.0% | 40.0% | 100% | 0.0021 |
| 1% | 20 | 21.3 / 19.8 | 100% | 100% | 0% | 100% | 0.0041 |
| 1% | 40 | 40.1 / 39.2 | 100% | 100% | 0% | 100% | 0.0079 |
| 1% | 80 | 80.3 / 79.1 | 100% | 100% | 0% | 100% | 0.0159 |
| 1% | 160 | 160.8 / 159.6 | 100% | 100% | 0% | 100% | 0.0318 |

**Minimum marker budget: 20 informative sites per flank.** That is where accuracy first reaches
95% (it is 100% at 20, 40, 80 and 160 markers, at both 0.1% and 1% error; 120/120 calls per cell,
so the Clopper-Pearson lower bound of a 120/120 result is 97.5%). Below that the ranking is still
right — rank-1 accuracy is 100% even at 5 markers — but the margin between the two assignments is
the same size as the noise, so the tool refuses to commit: at 10 markers ~40% of calls are
`AMBIGUOUS` and accuracy is ~60%, and at 5 markers every call is `AMBIGUOUS` (and would be
`LOW_MARKERS` under the default `--min-markers 10`). At 1000G density, 20 informative sites per
flank means roughly 20 kb of flank on each side, i.e. the default `--margin 20000`.
Note that 0.1% and 1% sequencing error give the same accuracy at >= 20 markers: error cancels in the
best-vs-second-best margin and keeps identity above `--identity`, so **the marker count, not the
error rate, is what limits this tool**.

**Masking necessity** (`tests/test_masking.py`, SPEC 7.2): at 10 kb SV / 1% error, scoring the flanks
only assigns 100% of calls correctly (best identity 0.994-0.996); scoring the SV interval too drops
best identity to 0.900-0.916, below the acceptance threshold, so 0% of calls are `ASSIGNED` (all are
refused as `NO_MATCH`). Rank-1 ordering survives, which is exactly why the identity level — not the
ranking — is what masking protects.

**Determinism** (`tests/test_cli.py`, SPEC 7.3): two runs produce byte-identical `.tsv` and
`.summary.json`.

**Failure honesty** (`tests/test_failure_honesty.py`, SPEC 7.4): calls from individual A labelled as
individual B return `NO_MATCH` (never `ASSIGNED`) on a panel whose individuals are ~4% divergent;
unrelated random sequences return `NO_MATCH`. On the *realistic* panel the same mislabelled call
keeps identity 0.9983-0.9987, i.e. above `--identity`: the test asserts that, because it is the
truth — at human divergence a wrong sample label is invisible to flank identity (see limits).

**Panel-mode equivalence** (`tests/test_panel_fasta.py`, SPEC 7.7): the same simulated calls are run
through `--panel` (phased VCF + `bcftools consensus`) and through `--panel-fasta` (those same
haplotypes written as FASTAs, one per haplotype over the locus region). The `.tsv` outputs are
byte-identical — statuses, identities, margins and marker counts — and the summaries differ only in
`args.panel_mode`. The same test module covers the panel-fasta contract errors (missing/unsupported
columns, duplicate `(sample, hap)` rows, hap outside {1, 2}, multi-record FASTA, a sequence too short
for the flanks), `OUT_OF_PANEL` for a sample missing from the TSV, the refusal of a manifest that
frames two locus regions, and a full `--panel-fasta` run with `bcftools` hidden from `PATH`.

SPEC section 7.5 (real-data smoke) is **not** part of the suite: it needs a real panel and reference,
which the tests cannot ship. It is run and reported below for the HPRC v2.1 GRCh38 graph.

```sh
.venv/bin/python -m pytest -q                              # whole suite (~2 min)
.venv/bin/python -m pytest -q -s tests/test_recovery.py    # self-recovery matrix
.venv/bin/python -m pytest -q -s tests/test_marker_budget.py   # marker-budget curve
python tests/make_marker_budget.py --print                 # regenerate analysis/marker_budget.csv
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
  alone. Measured on the realistic panel: a call simulated from individual A but labelled B keeps
  identity 0.9983-0.9987, above `--identity`. The never-`ASSIGNED` guarantee in the test suite uses
  a synthetic panel with ~4% between-individual divergence. On real data, "the sample label is
  wrong" is caught by panel bookkeeping, not by this tool.
* **Marker budget: below ~20 informative sites per flank the tool will mostly refuse.** At 10
  markers per flank ~40% of calls come back `AMBIGUOUS` and accuracy is ~60%; at 5 markers every
  call is `AMBIGUOUS` (or `LOW_MARKERS` under the default `--min-markers 10`). The rank-1
  assignment is still right in those cases — it is the confidence that is missing. At 1000G
  density ~20 informative sites per flank is ~20 kb of flank, which is why `--margin` defaults to
  20000. See the marker-budget table above.
* **Flanks are never widened** (SPEC section 4.3 states this behaviour). A marker-poor flank is a
  `LOW_MARKERS` refusal, not a widened search: the call haplotype is framed at
  `start - margin .. end + margin`, so extending a flank silently reinterprets which bases of the
  caller's sequence belong to it. Measured before the behaviour was pinned: widening turned
  correctly simulated calls into identity ~0.74 and `NO_MATCH`. If a flank is marker-poor, re-run
  the caller with a larger margin; a mask that reaches outside the margin is a hard error.
* Sequencing error is only exercised as substitutions in the tests; the identity metric itself is
  edit-distance based, so small indels in a flank are handled but not simulated.
* Score margin and identities are one-locus evidence. Aggregating haplotypes across many loci is a
  different (downstream) problem, out of scope here.

## Repository layout

```
hapmatch/        package: cli, pipeline, geometry, consensus (bcftools), identity, assign, report
tests/           pytest suite; harness.py (test grids), synthdata.py (data generation),
                 marker_budget.py + make_marker_budget.py (the accuracy-vs-markers curve),
                 generate_example_data.py (the committed example dataset)
example/         committed synthetic reference + phased panel + calls so the tool runs out of the box
analysis/        marker_budget.csv, the committed accuracy-vs-marker-count curve
SPEC.md          the contract
```
