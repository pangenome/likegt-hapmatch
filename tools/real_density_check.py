#!/usr/bin/env python3
"""Real-density assignment test using our ARG's actual 1000G haplotype structure.

The HPRC graph/VCF routes are blocked, and the synthetic panel was absurdly dense (10k
variants in 12 kb). This builds a panel with REAL marker density and REAL haplotype
structure -- actual 1000G phased genotypes from the delivered ARG -- and only the base
identities are synthetic: at each ARG site the reference base comes from GRCh38 and the
alternate is its complement. Haplotype h gets the alternate where its ARG genotype is 1.

That is enough to test exactly the question synthetic data could not answer: at 1000G
density, do the flanks carry enough informative sites for assignment to work?
"""
import itertools, os, subprocess, sys
import numpy as np, tskit

ARG = '/home/erikg/demoselex/data/derived/g1k'
REF = '/moosefs/laurap/reference/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna'
OUT = '/home/erikg/hapmatch-run/realdensity'
CHUNK = f'{ARG}/chr7_40000000_50000000.dated.trees'
CENTRE = 48_452_583          # ABCA13 locus midpoint
HALF = 20_000                # flank reach each side
MASKB = 2_000                # masked "SV" interval half-width
N_PANEL_HAPS = 200
N_CALL_SAMPLES = 15
COMP = {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C'}


def main():
    os.makedirs(OUT, exist_ok=True)
    ts = tskit.TreeSequence.load(CHUNK)
    base = 40_000_000
    pos_all = np.asarray(ts.sites_position) + base
    lo, hi = CENTRE - HALF, CENTRE + HALF
    idx = np.flatnonzero((pos_all >= lo) & (pos_all < hi))
    a, b = int(idx[0]), int(idx[-1]) + 1
    G = np.array([v.genotypes for v in itertools.islice(ts.variants(), a, b)], dtype=np.int8)
    G = G[np.isin(np.arange(a, b), idx)]
    var_pos = pos_all[idx]
    nhap = ts.num_samples
    print(f'{len(idx)} ARG variants in {hi-lo:,} bp window '
          f'(density 1/{int((hi-lo)/len(idx))} bp)')

    ref_full = subprocess.run(['samtools', 'faidx', REF, f'chr7:{lo+1}-{hi}'],
                              capture_output=True, text=True).stdout.split('\n', 1)[1]
    ref = ''.join(ref_full.split())
    assert len(ref) == hi - lo, (len(ref), hi - lo)
    ref_arr = np.frombuffer(ref.encode(), dtype='S1')

    def build(h):
        s = ref_arr.copy()
        on = (var_pos - lo).astype(int)
        der = G[:, h] > 0
        bases = np.array([COMP[x.decode()].encode() for x in ref_arr[on[der]]], dtype='S1')
        s[on[der]] = bases
        return s.tobytes().decode()

    # panel: N_PANEL_HAPS/2 SAMPLES x 2 haplotypes. The tool's contract is per-sample: decide
    # which of a sample's two panel haplotypes each call haplotype is.
    rows = []
    nsamp = N_PANEL_HAPS // 2
    for s in range(nsamp):
        for hp, h in ((1, 2 * s), (2, 2 * s + 1)):
            p = f'{OUT}/panel_s{s}_h{hp}.fa'
            with open(p, 'w') as fh:
                fh.write(f'>s{s}_h{hp}\n{build(h)}\n')
            rows.append(f's{s}\t{hp}\t{p}')
    with open(f'{OUT}/panel_fasta.tsv', 'w') as fh:
        fh.write('sample\thap\tfasta\n' + '\n'.join(rows) + '\n')

    # calls: N_CALL_SAMPLES panel samples, their two haplotypes as separate FASTA files
    # calls: same samples, each call haplotype is a REAL panel haplotype; half are swapped so
    # the tool has to determine the orientation rather than assume it
    rng = np.random.default_rng(0)
    calls, truth = [], {}
    for s in range(N_CALL_SAMPLES):
        a, b = 2 * s, 2 * s + 1
        swapped = bool(rng.integers(0, 2))
        src1, src2 = (b, a) if swapped else (a, b)
        p1, p2 = f'{OUT}/call_s{s}_hap1.fa', f'{OUT}/call_s{s}_hap2.fa'
        with open(p1, 'w') as fh:
            fh.write(f'>s{s}_callhap1\n{build(src1)}\n')
        with open(p2, 'w') as fh:
            fh.write(f'>s{s}_callhap2\n{build(src2)}\n')
        calls.append(f'locusA\tchr7\t{CENTRE-MASKB}\t{CENTRE+MASKB}\ts{s}\t{p1}\t{p2}')
        truth[f's{s}'] = (2, 1) if swapped else (1, 2)
    with open(f'{OUT}/calls.tsv', 'w') as fh:
        fh.write('locus\tchrom\tstart\tend\tsample\thap1_fasta\thap2_fasta\n'
                 + '\n'.join(calls) + '\n')

    # marker counts per flank, from the ARG genotypes of panel haplotypes only
    inmask = (var_pos >= CENTRE - MASKB) & (var_pos < CENTRE + MASKB)
    left = (var_pos < CENTRE - MASKB)
    right = (var_pos >= CENTRE + MASKB)
    Gp = G[:, :N_PANEL_HAPS]
    def informative(mask):
        sub = Gp[mask]
        seg = sub.sum(axis=1)
        return int(((seg > 0) & (seg < N_PANEL_HAPS)).sum())
    print(f'informative panel sites: left flank {informative(left)}, '
          f'masked interval {informative(inmask)}, right flank {informative(right)}')

    # per-SAMPLE heterozygous site counts are what the tool counts (n_informative = sites
    # where that individual's two panel haplotypes differ), so report that distribution too
    def het_counts(mask):
        sub = G[mask][:, :N_PANEL_HAPS].reshape(mask.sum(), -1, 2)
        return (sub[:, :, 0] != sub[:, :, 1]).sum(axis=0)
    hl, hr = het_counts(left), het_counts(right)
    print(f'per-sample HET sites: left flank median {np.median(hl):.0f} '
          f'(min {hl.min()}, max {hl.max()}); right flank median {np.median(hr):.0f} '
          f'(min {hr.min()}, max {hr.max()})')

    hapmatch = '/home/erikg/likegt-hapmatch/.venv/bin/hapmatch'
    cmd = [hapmatch, '--calls', f'{OUT}/calls.tsv', '--panel-fasta',
           f'{OUT}/panel_fasta.tsv', '--ref', REF,
           '--margin', str(HALF - MASKB), '--out', f'{OUT}/out']
    print('running:', ' '.join(cmd))
    r = subprocess.run(cmd, capture_output=True, text=True)
    print(r.stdout[-2000:], r.stderr[-2000:])
    import csv
    if not os.path.exists(f'{OUT}/out.tsv'):
        print('no output produced'); return
    ok = amb = other = wrong = 0
    with open(f'{OUT}/out.tsv') as fh:
        for row in csv.DictReader(fh, delimiter='\t'):
            st = row['status']
            if st == 'ASSIGNED':
                ok += 1
                got = (row['hap1_panel'], row['hap2_panel'])
                if got != tuple(str(x) for x in truth[row['sample']]):
                    wrong += 1
                    print('  WRONG', row['sample'], 'got', got,
                          'truth', truth[row['sample']], 'margin', row['margin'])
            elif st == 'AMBIGUOUS':
                amb += 1
            else:
                other += 1
    print()
    print(open(f'{OUT}/out.tsv').read()[:1200])
    print(f'ASSIGNED {ok} (of which WRONG {wrong})  AMBIGUOUS {amb}  other {other} '
          f'of {N_CALL_SAMPLES} samples')


if __name__ == '__main__':
    main()
