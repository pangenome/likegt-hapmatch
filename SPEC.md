# SPEC — likegt-hapmatch: assign LIKE-GT haplotype sequences to panel haplotype backgrounds

Status: v1 spec, authored before implementation. Read this file first; it is the contract.

## 1. Purpose

A structural-variant call (LIKE-GT) returns, per locus and per individual, **two haplotype
sequences across the locus**: one carries the structural allele, one does not. We know each
individual's phase in the reference panel (which VCF column, hence which two panel
haplotypes). The task is to decide **which panel haplotype each call haplotype corresponds
to** — i.e. which haplotype background the structural allele sits on.

This is not a phaser. For samples present in the panel it is a **one-bit assignment** between
two known sequences. That distinction is the whole design: one bit, decidable, verifiable.

## 2. Scope

IN: per (locus, sample) assignment of two call haplotypes to two panel haplotypes, with an
explicit confidence and an explicit failure class. Batch over many loci/samples.

OUT (explicitly not in this tool): phasing samples absent from the panel (report them as
`OUT_OF_PANEL` and stop); SV genotyping; ARG construction or analysis; any downstream
statistics. Consumers of this tool do the genealogy.

## 3. Inputs

```
--calls    TSV manifest, one row per (locus, sample):
             locus  chrom  start  end  sample  hap1_fasta  hap2_fasta
           hap{1,2}_fasta are FASTA files (or .fa.gz) containing exactly one record:
           the call's haplotype sequence spanning at least chrom:start-margin..end+margin.
           The two records are unordered with respect to allele: the tool decides.

Panel input: exactly one of the two mutually exclusive modes below is required.

--panel        phased VCF (.vcf.gz, indexed) of the reference panel, sample IDs matching `sample`
--panel-fasta  TSV with header `sample hap fasta`, one row per panel haplotype; `hap` is 1 or 2
               and `fasta` holds exactly one record: that haplotype's sequence over the locus
               region chrom:(start-margin)..(end+margin), in the same coordinate frame as the
               call haplotype (first `left flank` bases = left flank, last `right flank` bases =
               right flank). Relative paths resolve against the TSV's directory.

--ref      reference FASTA (.fa, indexed) for the chrom
--sv-bed   BED (chrom start end [name]) of loci to mask; if absent, mask start..end from --calls.
           A masked interval must lie inside start-margin..end+margin; reaching outside it is
           an error, because the call haplotype is framed by --margin.
--margin   flanking bp to extract beyond the locus (default 20000)
--identity float in [0,1]; minimum identity to accept a match (default 0.98)
--margin-min float; required margin between best and second-best assignment (default 0.002)
```

**Two panel modes, one contract.** Everything below section 3 — geometry, masking, scoring,
statuses, output — is shared code; the modes differ only in where the two panel haplotype
sequences and their informative sites come from.

* `--panel` is appropriate when the panel exists as a **phased VCF** that is dense enough to
  carry the flanks (roughly one variant per kb, i.e. ~20 informative sites per 20 kb flank) and
  `bcftools` is available. Panel haplotype sequences are obtained with
  `bcftools consensus -s <sample> -H <1|2>` over the locus region — do not re-implement VCF
  decoding.
* `--panel-fasta` is appropriate when the panel haplotype sequences come from **anywhere else**
  — assemblies, pangenome graph paths, an imputation/phasing pipeline that writes FASTA — or
  when no supply of phased variants is dense enough for the VCF path. It needs neither a panel
  VCF nor `bcftools`. Informative sites are read off the sequences themselves: each substitution
  column and each indel run counts as one site, which on a SNP-only panel is exactly the number
  of heterozygous panel records the VCF mode counts.
* Because a panel-fasta TSV has no locus column, one TSV describes **one** locus region: a
  manifest whose rows frame different regions is refused rather than scored against the wrong
  framing. (A batch over many loci is therefore one invocation per locus in this mode, or a VCF
  panel.)

## 4. Algorithm

For each (locus, sample):

1. **Extract** the region `[start - margin, end + margin]` from the reference.
2. **Obtain the two panel haplotype sequences** of that sample over the region — haplotype 1
   and haplotype 2, from `bcftools consensus` under `--panel` or read from the panel FASTAs
   under `--panel-fasta`. If the sample is absent from the panel, emit `OUT_OF_PANEL` and
   continue.
3. **Split** the region into three parts: LEFT flank, SV interval (masked), RIGHT flank. The
   flanks are exactly the two ends of the extracted region, `[start - margin, sv_start)` and
   `[sv_end, end + margin)`. Each flank must contain at least `--min-markers` informative panel
   sites (sites where the sample's two panel haplotypes differ — heterozygous panel records in
   the VCF mode, differing sequence sites in the panel-fasta mode); if either flank falls short,
   emit `LOW_MARKERS`.
   Flanks are **not** widened or shrunk. The caller framed the call haplotype at
   `start - margin .. end + margin`, so extending a flank silently reinterprets which bases of
   the call sequence belong to it: measured on synthetic data, widening turned correctly
   simulated calls into identity ~0.74 and `NO_MATCH`. A marker-poor locus is therefore a loud
   `LOW_MARKERS`, and the remedy is to re-run the caller with a larger `--margin`.
4. **Score** the 2×2 assignment. For each of the two possible assignments
   (call1→panel1, call2→panel2) and (call1→panel2, call2→panel1) compute
   `score = id_left + id_right` where `id_*` is identity over that flank (section 5),
   summed over both call haplotypes.
5. **Decide**:
   - `ASSIGNED`   if best score − second-best ≥ `--margin-min` AND both flanks agree
                  (each flank alone prefers the same assignment) AND best identity ≥ `--identity`.
   - `AMBIGUOUS`  if the margin is too small, or the flanks disagree.
   - `NO_MATCH`   if best identity < `--identity` for both assignments.
6. **Emit** one row per (locus, sample).

## 5. Identity metric

Primary: **edit-distance identity** on each flank, `id = 1 - ed / max(len_a, len_b)`, with
`ed` from a global edit-distance computation (edlib). Flanks should be indel-poor, so this is
essentially Hamming and is cheap and deterministic.

Stretch (only if trivially available): gap-compressed identity from an alignment
(`minimap2 -c --eqx` or wfmasgh), which is preferable when the flank contains indels. The
primary metric must remain available so tests are deterministic.

The SV interval is **never** scored — it is where the two haplotypes are structurally
different, so scoring it measures the SV, not the background.

## 6. Outputs

`<out>.tsv`, one row per (locus, sample):

```
locus chrom sample status hap1_panel hap2_panel id_left_best id_right_best id_total_best
margin flank_agree n_markers_left n_markers_right sv_allele_on_panel_hap note
```

`hap1_panel` / `hap2_panel` ∈ {1,2} — which panel haplotype each call haplotype maps to.
`sv_allele_on_panel_hap` is derived from the caller's own labelling of which call haplotype
carries the structural allele; if the caller does not label them, emit `NA`.

Also write `<out>.summary.json`: counts by status, identity distribution, per-locus failure
counts.

## 7. Validation (acceptance criteria — all must pass)

1. **Self-recovery (primary).** Take a panel haplotype, apply a simulated SV (deletion or
   insertion of known size inside the locus) plus sequencing error at a stated rate, and
   present it as a call haplotype alongside the *unmodified* other haplotype of the same
   individual. The tool must recover the correct assignment at rank 1. Report accuracy over
   ≥100 simulated calls, at error rates 0%, 0.1%, 1%, and SV sizes 100 bp, 1 kb, 10 kb.
   **Gate: ≥95% correct at 1% error with a 10 kb SV.**
   The synthetic panel must be in the regime of real panels (roughly one panel variant per
   500 bp, 1–1.5 informative sites per kb per individual), so the flanks used by the test
   carry the ~20–40 informative sites a real 20 kb flank carries. A denser panel may be kept
   for fast plumbing tests but must not be presented as accuracy evidence.
2. **Flank-masking necessity.** Show that scoring *with* the SV interval included degrades
   accuracy relative to masking, at 10 kb SV size. This documents why section 5 exists.
3. **Determinism.** Two runs on the same input produce byte-identical output.
4. **Failure honesty.** On deliberately mismatched inputs (call from individual A, panel from
   individual B) the tool must return `NO_MATCH` or `AMBIGUOUS`, never `ASSIGNED`.
5. **Real-data smoke.** Runs end-to-end on ≥3 real loci without crashing, with either panel
   mode, and the fraction of `ASSIGNED` is reported (not asserted). The marker counts actually
   achieved on real data must be reported too, since they decide the result.
6. **Marker budget (the number that decides usefulness).** Report accuracy and the fraction of
   calls returned `ASSIGNED` as a function of the number of informative sites per flank, over
   roughly {5, 10, 20, 40, 80, 160} markers, at 0.1% and 1% sequencing error with a 10 kb SV,
   holding flank length and SV size constant. State the smallest marker count at which accuracy
   reaches ≥95%, and publish the curve as a committed CSV plus a table in the README.
7. **Panel-mode equivalence.** Given equivalent inputs, `--panel` and `--panel-fasta` must
   produce byte-identical `<out>.tsv` rows (identical statuses, identities, margins and marker
   counts): the two modes must not diverge in anything except where the sequences come from.

## 8. Non-goals / known limits to state in the README

- Samples absent from the panel cannot be assigned; this tool refuses rather than guesses.
- Recombinant call haplotypes (different backgrounds left and right of the SV) will surface
  as `AMBIGUOUS` via flank disagreement. That is intended: it is the informative case, and
  the README must say so rather than treat it as a bug.
- The tool assigns *background*, not descent: the closest panel haplotype need not be the
  true ancestor (extinct lineages).
- Masking assumes the SV interval is delineated by the caller's start/end; imprecise
  breakpoints leak into flanks. Report, do not silently absorb.
- The assignment needs a marker budget: below roughly 20 informative panel sites per flank the
  score margin is of the same size as the noise, so calls come back `AMBIGUOUS` (or
  `LOW_MARKERS` under the default `--min-markers`). At 1000G density that is ~20 kb of flank on
  each side. Sequencing error up to 1% is not the limiting factor; marker count is.
- Panel individuals that are as similar as real humans are (~0.1% divergence) cannot be told
  apart by flank identity, so a mislabelled sample is refused only when identity is below
  `--identity`. Correct sample labelling is a precondition, not something this tool verifies.
- In the panel-fasta mode the framing is the caller's responsibility alone: the tool can check
  that a panel sequence spans the two flanks, but not that it starts at `start - margin`. It
  also cannot see a locus column, so one TSV serves one locus region per invocation.

## 9. Repository requirements

- `hapmatch/` package + `hapmatch` CLI entry point; Python ≥3.10.
- Dependencies kept minimal: numpy, pysam, edlib; external `bcftools` on PATH for the VCF panel
  mode only (checked with a clear error if missing; `--panel-fasta` does not use it).
- `tests/` with pytest covering section 7 items 1–4 and 7 on synthetic data that needs no
  network.
- `README.md` with the input contract, the status vocabulary, the limits from section 8, and
  a worked example on one locus.
- `example/` with a tiny synthetic panel VCF + reference + calls manifest so the tool runs
  out of the box.
- Conventional commits, `main` branch, no trailing whitespace, no data files >1 MB.
