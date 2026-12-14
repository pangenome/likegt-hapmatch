#!/usr/bin/env python3
"""Assignment on REAL HPRC assembly sequences (no synthetic bases, real indels)."""
import csv, os, random, subprocess
import collections

FA = '/home/erikg/hapmatch-run/agc/abca13_hprc.fa'
OUT = '/home/erikg/hapmatch-run/agcreal'
REF = '/moosefs/laurap/reference/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna'
REGION = (48_430_000, 48_510_000)          # what impg extracted
CENTRE = 48_452_583
MASKB = 2_000
MARGIN = (REGION[1] - REGION[0]) // 2 - MASKB   # 38 kb, so tool's region == REGION
N_CALL = 20

haps = collections.defaultdict(dict)
name = None
buf = []
for line in open(FA):
    line = line.rstrip()
    if line.startswith('>'):
        if name:
            h = name.split(':')[0]
            p = h.split('#')
            if len(p) >= 3 and p[1] in ('1', '2'):
                haps[p[0]][int(p[1])] = ''.join(buf)
        name, buf = line[1:], []
    else:
        buf.append(line)
if name:
    h = name.split(':')[0]; p = h.split('#')
    if len(p) >= 3 and p[1] in ('1', '2'):
        haps[p[0]][int(p[1])] = ''.join(buf)

two = {s: d for s, d in haps.items() if 1 in d and 2 in d}
print(f'haplotypes parsed: {sum(len(d) for d in haps.values())}; '
      f'samples with both haps: {len(two)}')
lens = [len(d[1]) for d in two.values()]
print(f'sequence length: median {sorted(lens)[len(lens)//2]} bp '
      f'(region {REGION[1]-REGION[0]} bp)')

os.makedirs(OUT, exist_ok=True)
rows = []
for s, d in two.items():
    for hp in (1, 2):
        p = f'{OUT}/panel_{s}_{hp}.fa'
        with open(p, 'w') as fh:
            fh.write(f'>{s}#{hp}\n{d[hp]}\n')
        rows.append(f'{s}\t{hp}\t{p}')
with open(f'{OUT}/panel_fasta.tsv', 'w') as fh:
    fh.write('sample\thap\tfasta\n' + '\n'.join(rows) + '\n')

rng = random.Random(0)
calls, truth = [], {}
for s in rng.sample(sorted(two), min(N_CALL, len(two))):
    d = two[s]
    swapped = rng.random() < 0.5
    a, b = (2, 1) if swapped else (1, 2)
    p1, p2 = f'{OUT}/call_{s}_1.fa', f'{OUT}/call_{s}_2.fa'
    for p, hp in ((p1, a), (p2, b)):
        with open(p, 'w') as fh:
            fh.write(f'>{s}_call{hp}\n{d[hp]}\n')
    calls.append(f'ABCA13\tchr7\t{CENTRE-MASKB}\t{CENTRE+MASKB}\t{s}\t{p1}\t{p2}')
    truth[s] = (a, b)
with open(f'{OUT}/calls.tsv', 'w') as fh:
    fh.write('locus\tchrom\tstart\tend\tsample\thap1_fasta\thap2_fasta\n' + '\n'.join(calls) + '\n')

cmd = ['/home/erikg/likegt-hapmatch/.venv/bin/hapmatch', '--calls', f'{OUT}/calls.tsv',
       '--panel-fasta', f'{OUT}/panel_fasta.tsv', '--ref', REF,
       '--margin', str(MARGIN), '--out', f'{OUT}/out']
print('margin', MARGIN)
r = subprocess.run(cmd, capture_output=True, text=True)
print(r.stdout[-600:], r.stderr[-800:])

ok = wrong = amb = other = 0
marks = []
for row in csv.DictReader(open(f'{OUT}/out.tsv'), delimiter='\t'):
    st = row['status']
    if st == 'ASSIGNED':
        ok += 1
        if (row['hap1_panel'], row['hap2_panel']) != tuple(str(x) for x in truth[row['sample']]):
            wrong += 1
    elif st == 'AMBIGUOUS':
        amb += 1
    else:
        other += 1
    if row['n_markers_left'].isdigit():
        marks.append((int(row['n_markers_left']), int(row['n_markers_right'])))
print(f'\nASSIGNED {ok} (WRONG {wrong})  AMBIGUOUS {amb}  other {other}  of {len(calls)}')
if marks:
    import statistics
    print(f'markers/flank: median left {statistics.median(m[0] for m in marks):.0f}, '
          f'median right {statistics.median(m[1] for m in marks):.0f}')
print(open(f'{OUT}/out.tsv').read()[:900])
