# Assignment on real HPRC v2 assembly sequences (ABCA13, chr7)

This is the real-data test the synthetic panels could not provide: **no synthetic bases, real
indels, real haplotype divergence.** Panel and calls are both drawn from the HPRC v2 0.6.1
assembly archive, so the correct answer is known.

## How the sequences were obtained

The `vg`/GBZ route does not work (the mc-GBZ exposes only the two reference paths; its
haplotype names are GBWT threads the GBZ will not load for query). The AGC + syng route does:

```bash
impg query \
  -a ~/hprcv2/HPRC_r2_assemblies_0.6.1.syng \
  -r "GRCh38#0#chr7:48430000-48510000" \
  --sequence-files ~/hprcv2/HPRC_r2_assemblies_0.6.1.agc \
  -d 0 -o fasta -O abca13_hprc.fa
```

**Cost:** 3m15s wall for an 80 kb region, of which **2m55s is loading the 8.9 GB GBWT index**
and 8 s is the query. Batch regions per invocation; never one region per call.

Yields 466 records (232 samples x 2 haplotypes + CHM13). Median sequence length 80,184 bp for
an 80,000 bp reference region — the extra length is real indel content.

## Result (20 samples, calls = same sample's two panel haplotypes, half randomly swapped)

| outcome | count | correctness |
|---|---|---|
| ASSIGNED | **18 / 20** | **18/18 correct**, identity 0.981-0.9999, margin 0.0025-0.065 |
| AMBIGUOUS | 1 | flank disagreement (left 12 markers, right tie) |
| NO_MATCH | 1 | identity below threshold |
| WRONG | **0** | - |

Markers per flank: **median 174 left, 142 right** — an order of magnitude above the 20 needed,
because real assemblies carry far more heterozygous sites than a sparse VCF panel.

## What this establishes

1. On real sequences at real divergence, the assignment is correct whenever the tool commits,
   and it flagged the one genuinely ambiguous case rather than guessing.
2. Identities are **not** 1.0 even for the true pair (0.981-0.9999). That is expected: the
   call and panel records are the same haplotype sliced by offset from the region ends, so
   indels shift the frame slightly. Masking plus two-flank agreement absorbs it, which is why
   the ASSIGNED set is still 18/18.
3. Marker availability is not the binding constraint on real assemblies — it was only a
   constraint in the sparse-VCF and single-individual-het framings.

## Still missing for validating Laura's calls specifically

Her output names (`HG00350#2#CM094491.1:48438054-48839475`) **are contig intervals**, and the
AGC stores contigs haplotype-prefixed, so her call sequences are directly retrievable with one
command and no coordinate conversion:

```bash
agc getctg ~/hprcv2/HPRC_r2_assemblies_0.6.1.agc "HG00350#2#CM094491.1:48438054-48839475" -o call.fa
# 2.5 s, 401,422 bp for a 401,421 bp interval
```

That removes the last blocker on validating her assignments against this route: her names are
already the keys.
