"""Exact matching of Affymetrix probe sequences against GRCr8 RefSeq transcripts.

Inputs (not redistributed): rna.fna.gz from GCF_036323735.1 (RefSeq annotation RS_2026_08),
Bioconductor rat2302probe and rgu34aprobe 2.18.0 (data/*.rda).
Output: probe_check_all.tsv (probe sets annotated with a Schlafen symbol) and a screen of all
probes against the eight Schlafen genes (sense and antisense).
"""
import gzip, re, sys
from collections import defaultdict
import pandas as pd, pyreadr

RNA = sys.argv[1] if len(sys.argv) > 1 else 'ref/rna.fna.gz'
PKG = {'GPL1355 Rat230_2': 'rat2302probe', 'GPL85 RG_U34A': 'rgu34aprobe'}
ANNOT = {'1371163_at': 'Slfn3', '1377916_at': 'Slfn2', '1379957_at': 'Slfn13', '1387134_at': 'Slfn3',
         '1388880_at': 'Slfn5', 'rc_AA926129_at': 'Slfn2', 'rc_AI177256_at': 'Slfn5'}
SLFN = {'Slfn1', 'Slfn2', 'Slfn3', 'Slfn4', 'Slfn5', 'Slfn9', 'Slfn14', 'Slfnl1'}
comp = str.maketrans('ACGT', 'TGCA')

probes = {}
for plat, pk in PKG.items():
    d = list(pyreadr.read_r(f'{pk}/data/{pk}.rda').values())[0]
    probes[plat] = d[['Probe.Set.Name', 'sequence']]

# index all 25-mers of all transcripts would be large; instead scan transcripts for the probes of interest
want = defaultdict(list)
for plat, d in probes.items():
    for ps, s in zip(d['Probe.Set.Name'], d['sequence']):
        want[s.upper()].append((plat, ps))
K = 25
hits = defaultdict(lambda: defaultdict(set))   # (plat,ps) -> gene -> probe seqs
anti = defaultdict(lambda: defaultdict(set))
gene = None; seq = []
def scan(g, s):
    if g is None: return
    for i in range(len(s) - K + 1):
        k = s[i:i + K]
        if k in want:
            for key in want[k]: hits[key][g].add(k)
        rk = k[::-1].translate(comp)
        if rk in want:
            for key in want[rk]: anti[key][g].add(rk)
for line in gzip.open(RNA, 'rt'):
    if line[0] == '>':
        scan(gene, ''.join(seq).upper())
        m = re.findall(r'\(([^()]+)\),', line); gene = m[-1] if m else line[1:].split()[0]; seq = []
    else:
        seq.append(line.strip())
scan(gene, ''.join(seq).upper())

rows = []
for plat, d in probes.items():
    n = d.groupby('Probe.Set.Name').size()
    for ps in n.index:
        h = hits.get((plat, ps), {})
        if ps in ANNOT or any(g in SLFN for g in h) or any(g in SLFN for g in anti.get((plat, ps), {})):
            matched = set().union(*h.values()) if h else set()
            rows.append(dict(platform=plat, probeset=ps, annotated_symbol=ANNOT.get(ps, ''), n=n[ps],
                             no_match=n[ps] - len(matched),
                             genes={g: len(v) for g, v in sorted(h.items(), key=lambda x: -len(x[1]))},
                             antisense_slfn={g: len(v) for g, v in anti.get((plat, ps), {}).items() if g in SLFN}))
pd.DataFrame(rows).to_csv('probe_check_screen.tsv', sep='\t', index=False)
print(pd.DataFrame(rows).to_string())
