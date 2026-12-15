# Method: assign structural-variant calls to phased haplotype backgrounds

Reproducible procedure for deciding **which haplotype background a structural variant sits
on**, given (a) a call that comes with two haplotype sequences, and (b) a phased reference
panel. Runs in seconds per call, needs no graph alignment, and refuses rather than guesses.

Companion documents: `SPEC.md` (input/output contract), `AGC_REAL_TEST.md` (validation on
real HPRC assemblies), `REAL_DENSITY.md` (marker-budget calibration).

---

## 1. The problem, and why it is one bit

A structural-variant call returns **two haplotype sequences** across a locus: one carries the
structural allele, one does not. The individual's phase is known from the reference panel.
So the question is not "phase this genome" — it is **"which of this individual's two known
panel haplotypes corresponds to which call haplotype?"** One bit, decidable, and verifiable.

That distinction is what makes the method cheap and auditable. It is *not* a phaser, and it
will not phase a sample absent from the panel; it reports `OUT_OF_PANEL` and stops.

## 2. Inputs

| input | what it must be |
|---|---|
| calls | one row per (locus, sample): `locus chrom start end sample hap1_fasta hap2_fasta`; the two FASTAs hold the call's two haplotype sequences spanning the locus ± margin |
| panel | phased haplotypes, either `--panel` (VCF + `bcftools consensus`) or `--panel-fasta` (TSV `sample hap fasta`) |
| reference | GRCh38 FASTA with `.fai` (used for coordinate framing in both modes) |

## 3. Getting the sequences

### 3.1 HPRC v2 assemblies → call sequences (one command per interval)

HPRC v2.1 assembly contigs are stored haplotype-prefixed, so a call named
`HG00350#2#CM094491.1:48438054-48839475` **is** an agc query — no coordinate conversion:

```bash
agc getctg ~/hprcv2/HPRC_r2_assemblies_0.6.1.agc \
    "HG00350#2#CM094491.1:48438054-48839475" -o call_hap.fa
```

**Pass many intervals per invocation — this is the whole cost model.** `agc getctg` accepts a
list of `contig@sample:from-to` specs and opens the archive once. Measured on real intervals
from the call table (v3.2.1, archive v0.6.1, 3.1 GB):

| contigs per call | wall time | per contig |
|---|---|---|
| 1 | 2.38 s | 2.38 s |
| 10 | 2.98 s | 0.30 s |
| 100 | 8.90 s | **0.089 s** |
| 200 | 15.98 s | **0.080 s** |

So a single-interval invocation measures ~2.4 s and that figure is almost entirely archive
open + index load, **not** sequence retrieval — do not plan from it. At ~0.08 s per interval,
200,000 intervals is ~4.5 h serially and a few minutes across workers. Slicing is exact:
401,422 bp returned for a 401,421 bp request (one base of inclusive/exclusive slack).

Watch the output volume, not the time: her intervals average ~400 kb, so a full pass over
200,000 intervals is ~160 Gbp of FASTA (~100 GB). Extract the intervals you actually need.

Verify the archive's naming once before batch use:

```bash
agc listset ~/hprcv2/HPRC_r2_assemblies_0.6.1.agc | head      # HG00350_hap2_hprc_r2_v1.0.1
agc listctg ~/hprcv2/HPRC_r2_assemblies_0.6.1.agc HG00350_hap2_hprc_r2_v1.0.1 | head
#   -> the contigs are HG00350#2#CM094489.1, HG00350#2#CM094490.1, ...
```

### 3.2 Panel haplotype sequences over a region (batched)

To obtain all 466 HPRC haplotypes over a reference region, use the syng index + impg:

```bash
impg query -a ~/hprcv2/HPRC_r2_assemblies_0.6.1.syng \
  -r "GRCh38#0#chr7:48430000-48510000" \
  --sequence-files ~/hprcv2/HPRC_r2_assemblies_0.6.1.agc \
  -d 0 -o fasta -O region_hprc.fa
```

**Cost structure governs usage: 2m55 s of a 3m15 s run is loading the 8.9 GB GBWT index; the
query is 8 s.** Batch regions into one invocation. Yields 466 records; median length 80,184 bp
for an 80,000 bp region (real indel content).

*The `vg`/GBZ route does not work here*: the minigraph-cactus GBZ exposes only its two
reference paths via `vg paths -L`, and its haplotype names are GBWT threads the GBZ refuses to
load for query. Do not spend time on it.

## 4. Running the assignment

```bash
hapmatch --calls calls.tsv --panel-fasta region_hprc.tsv \
         --ref GRCh38.fna --margin 38000 --out results
```

Output columns: `hap1_panel`, `hap2_panel` (which panel haplotype each call haplotype maps
to), `id_left_best`, `id_right_best`, `margin` (best minus second-best), `flank_agree`,
`n_markers_left/right`, `status`, `note`.

`status` ∈ `ASSIGNED` / `AMBIGUOUS` / `NO_MATCH` / `OUT_OF_PANEL` / `LOW_MARKERS`.

## 5. Why the design is what it is

- **The structural interval is never scored.** It is precisely where the haplotypes differ,
  so scoring it measures the SV, not the background. Measured: unmasked, best identity drops
  to 0.84-0.90 and every call becomes `NO_MATCH` at a 0.98 threshold, while rank-1 ordering
  survives. Masking protects the identity level; it is not a cosmetic choice.
- **Two flanks must agree.** They are scored separately and the assignment must win on both.
  Disagreement is the informative outcome — a recombinant call haplotype whose sides come from
  different backgrounds — and is reported as `AMBIGUOUS`, never averaged away.
- **Confidence is a margin, not a score.** Best minus second-best identity. A high identity
  with a tiny margin is a coin flip and is reported as such.

## 6. What it has been tested on

| test | result |
|---|---|
| synthetic, realistic density | >=20 informative sites per flank gives >=95% accuracy; sequencing error makes no difference above that |
| simulated recombinants | two parents recovered at 0/97 and 0/113 mismatches, breakpoint within one site spacing |
| **real HPRC assemblies, 20 samples, half swapped** | **18/18 assigned correctly, 0 wrong**, 1 `AMBIGUOUS` (flank disagreement), 1 `NO_MATCH`; markers per flank median 174 left / 142 right |

Identities for the true pair on real assemblies are 0.981-0.9999 rather than 1.0, because call
and panel records are the same haplotype sliced by offset from the region ends and indels
shift the frame. Masking plus flank agreement absorbs it — that is the design working, not the
test being easy.

## 7. Limits to state when reporting results

1. **Panel membership is required.** Absent samples are refused, not guessed.
2. **Background, not descent.** The closest panel haplotype need not be the true ancestor;
   ancient lineages that left no modern descendants are invisible.
3. **Marker availability is per-sample.** Informative sites are those where *the individual's
   own two panel haplotypes differ*, not panel polymorphism. Sparse panels or homozygous
   individuals yield `LOW_MARKERS`, correctly.
4. **Breakpoint precision leaks.** Masking uses the caller's start/end; imprecise breakpoints
   put structural divergence into a flank.
5. **One bit only.** This assigns orientation given a known panel; it does not phase
   out-of-panel samples and does not genotype the SV.

## 8. Reproduction

```bash
git clone <this repo> && cd likegt-hapmatch
python3 -m venv .venv && .venv/bin/pip install -e . pytest
.venv/bin/python -m pytest -q          # 86 tests, ~90 s
```
