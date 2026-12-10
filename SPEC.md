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

--panel    phased VCF (.vcf.gz) of the reference panel, sample IDs matching `sample`
--ref      reference FASTA (.fa, indexed) for the chrom
--sv-bed   BED (chrom start end [name]) of loci to mask; if absent, mask start..end from --calls
--margin   flanking bp to extract beyond the locus (default 20000)
--identity float in [0,1]; minimum identity to accept a match (default 0.98)
--margin-min float; required margin between best and second-best assignment (default 0.002)
```

Panel haplotype sequences are obtained with `bcftools consensus -s <sample> -H <1|2>`
over the locus region — do not re-implement VCF decoding.

## 4. Algorithm

For each (locus, sample):

1. **Extract** the region `[start - margin, end + margin]` from the reference.
2. **Build two panel haplotype sequences** for that sample with `bcftools consensus`
   (haplotype 1 and haplotype 2). If the sample is absent from the panel, emit
   `OUT_OF_PANEL` and continue.
3. **Split** the region into three parts: LEFT flank, SV interval (masked), RIGHT flank.
   Flank boundaries are widened/shrunk so each flank contains at least `--min-markers`
   informative panel sites; if that is impossible, emit `LOW_MARKERS`.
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
2. **Flank-masking necessity.** Show that scoring *with* the SV interval included degrades
   accuracy relative to masking, at 10 kb SV size. This documents why section 5 exists.
3. **Determinism.** Two runs on the same input produce byte-identical output.
4. **Failure honesty.** On deliberately mismatched inputs (call from individual A, panel from
   individual B) the tool must return `NO_MATCH` or `AMBIGUOUS`, never `ASSIGNED`.
5. **Real-data smoke.** Runs end-to-end on ≥3 real loci with the HPRC panel VCF without
   crashing, and the fraction of `ASSIGNED` is reported (not asserted).

## 8. Non-goals / known limits to state in the README

- Samples absent from the panel cannot be assigned; this tool refuses rather than guesses.
- Recombinant call haplotypes (different backgrounds left and right of the SV) will surface
  as `AMBIGUOUS` via flank disagreement. That is intended: it is the informative case, and
  the README must say so rather than treat it as a bug.
- The tool assigns *background*, not descent: the closest panel haplotype need not be the
  true ancestor (extinct lineages).
- Masking assumes the SV interval is delineated by the caller's start/end; imprecise
  breakpoints leak into flanks. Report, do not silently absorb.

## 9. Repository requirements

- `hapmatch/` package + `hapmatch` CLI entry point; Python ≥3.10.
- Dependencies kept minimal: numpy, pysam, edlib; external `bcftools` on PATH (checked with a
  clear error if missing).
- `tests/` with pytest covering section 7 items 1–4 on synthetic data that needs no network.
- `README.md` with the input contract, the status vocabulary, the limits from section 8, and
  a worked example on one locus.
- `example/` with a tiny synthetic panel VCF + reference + calls manifest so the tool runs
  out of the box.
- Conventional commits, `main` branch, no trailing whitespace, no data files >1 MB.
