"""Birth-death (lambda = mu) model of gene-family size evolution (Hahn et al. 2005; CAFE model)
fitted to Schlafen subfamily counts in 32 mammalian RefSeq annotations on a TimeTree ultrametric tree."""
import json, itertools, numpy as np, pandas as pd
from math import comb, log
from scipy.optimize import minimize_scalar, minimize
from scipy.cluster.hierarchy import linkage, to_tree
from scipy.spatial.distance import squareform
rng = np.random.default_rng(20261129)

tax = json.load(open('taxids.json')); sp = sorted(tax)
tt = json.load(open('timetree_pairs.json'))
n = len(sp); D = np.zeros((n, n))
for k, (t, _) in tt.items():
    a, b = k.split('|'); i, j = sp.index(a), sp.index(b); D[i, j] = D[j, i] = 2 * t
Z = linkage(squareform(D), method='average')
root = to_tree(Z)

# tree as parent/child list with branch lengths (My)
nodes = []  # (id, children, height, leafname)
def walk(nd):
    h = nd.dist / 2
    if nd.is_leaf():
        nodes.append((nd.id, [], 0.0, sp[nd.id])); return nd.id, 0.0
    c = [walk(nd.left), walk(nd.right)]
    nodes.append((nd.id, [x[0] for x in c], h, None)); return nd.id, h
walk(root)
H = {i: h for i, _, h, _ in nodes}; CH = {i: c for i, c, _, _ in nodes}; LEAF = {i: l for i, _, _, l in nodes}
PAR = {c: i for i, cs, _, _ in nodes for c in cs}
BL = {c: H[PAR[c]] - H[c] for c in PAR}
def leaves(i): return [LEAF[i]] if LEAF[i] else sum((leaves(c) for c in CH[i]), [])
def newick(i):
    if LEAF[i]: return f'{LEAF[i]}:{BL[i]:.4f}'
    s = '(' + ','.join(newick(c) for c in CH[i]) + ')'
    return s + (f':{BL[i]:.4f}' if i in BL else ';')

# counts
# Subfamily counts per species (from Table S2a of the Supplementary Tables); counts.tsv is written from that table.
# robust.py additionally needs the Table S2a sheet (partial_model column) as S2a_36_genomes.csv or the workbook.
import os
FAM = ['Slfn5', 'Slfn8/9/10 (SLFN13)', 'Slfn14', 'Slfn1/2 type', 'Slfn3/4 type (GTPase-like)', 'Slfnl1']
if os.path.exists('S2a_36_genomes.xlsx'):
    x = pd.read_excel('S2a_36_genomes.xlsx', sheet_name='S2a_36_genomes'); x = x[x.species.isin(sp)]
    C = pd.crosstab(x.species, x.subfamily).reindex(index=sp, columns=FAM, fill_value=0)
else:
    C = pd.read_csv('counts.tsv', sep='\t', index_col=0).reindex(index=sp)[FAM]

RODENT = set('Acomys_russatus Arvicanthis_niloticus Cavia_porcellus Cricetulus_griseus Grammomys_surdaster Ictidomys_tridecemlineatus Jaculus_jaculus Mastomys_coucha Meriones_unguiculatus Mesocricetus_auratus Microtus_ochrogaster Mus_caroli Mus_musculus Mus_pahari Nannospalax_galili Peromyscus_maniculatus Psammomys_obesus Rattus_norvegicus Rattus_rattus'.split())
def mrca(names):
    for i, _, _, _ in sorted(nodes, key=lambda z: z[2]):
        if set(names) <= set(leaves(i)): return i
r_node = mrca(RODENT)
assert set(leaves(r_node)) == RODENT, 'rodents not monophyletic in tree'
def in_clade(i, top):
    while i != top and i in PAR: i = PAR[i]
    return i == top
RODBR = {c for c in PAR if in_clade(c, r_node) and c != r_node}  # branches within crown Rodentia

NMAX = 40
from scipy.special import gammaln
_S = np.arange(NMAX + 1)[:, None, None]; _C = np.arange(NMAX + 1)[None, :, None]; _J = np.arange(NMAX + 1)[None, None, :]
_valid = (_J <= np.minimum(_S, _C)) & (_S >= 1)
def _lcomb(n, k): return gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1)
with np.errstate(invalid='ignore', divide='ignore'):
    _LB = np.where(_valid, _lcomb(_S, _J) + _lcomb(_S + _C - _J - 1, _S - 1), -np.inf)
_E1 = np.where(_valid, _S + _C - 2 * _J, 0); _E2 = np.where(_valid, _J, 0)
_PC = {}
def Pmat(lam, t):
    key = (round(lam, 12), round(t, 8))
    if key in _PC: return _PC[key]
    if t < 1e-9:
        _PC[key] = np.eye(NMAX + 1); return _PC[key]
    a = lam * t / (1 + lam * t)
    with np.errstate(divide='ignore', invalid='ignore'):
        T = np.where(_valid, np.exp(_LB + _E1 * np.log(a)) * np.power(1 - 2 * a, _E2), 0.0)
    M = T.sum(axis=2); M[0, :] = 0; M[0, 0] = 1
    _PC[key] = M; return M
def famlik(lams, counts):
    """lams: dict branch->lambda; returns likelihood vector at root over sizes."""
    cache = {}
    def L(i):
        if LEAF[i]:
            v = np.zeros(NMAX + 1); v[int(counts[LEAF[i]])] = 1; return v
        out = np.ones(NMAX + 1)
        for c in CH[i]:
            out *= Pmat(lams[c], BL[c]) @ L(c)
        return out
    return L(root.id)
ROOTPRIOR = np.r_[0, np.ones(NMAX) / NMAX]  # uniform 1..NMAX, family present at root
def loglik(lam_bg, lam_rod=None):
    lams = {c: (lam_rod if (lam_rod is not None and c in RODBR) else lam_bg) for c in PAR}
    tot = 0.0
    for f in FAM:
        tot += log(max(ROOTPRIOR @ famlik(lams, C[f].to_dict()), 1e-300))
    return tot

if __name__ == '__main__':
    open('species_tree.nwk', 'w').write(newick(root.id) + '\n')
    C.to_csv('counts.tsv', sep='\t')
    r1 = minimize_scalar(lambda l: -loglik(l), bounds=(1e-5, 0.03), method='bounded', options={'xatol': 1e-6})
    l1, ll1 = r1.x, -r1.fun
    r2 = minimize(lambda v: -loglik(np.exp(v[0]), np.exp(v[1])), x0=[log(l1), log(l1 * 2)], method='Nelder-Mead', options={'xatol': 1e-4, 'fatol': 1e-4})
    lbg, lrod = np.exp(r2.x); ll2 = -r2.fun
    from scipy.stats import chi2
    LR = 2 * (ll2 - ll1); p = chi2.sf(LR, 1)
    res = dict(n_species=len(sp), n_families=len(FAM), tree_height_My=H[root.id], rodent_crown_age_My=H[r_node],
               lambda_global=l1, loglik_global=ll1, lambda_background=lbg, lambda_rodent=lrod, loglik_two_rate=ll2,
               LR=LR, P_LRT=p, ratio=lrod / lbg)
    # per-family: separate single-lambda fits and two-rate fits
    fam = []
    from scipy.stats import chi2 as X2
    for f in FAM:
        cnt = C[f].to_dict()
        def ll(lb, lr=None):
            lams = {c: (lr if (lr is not None and c in RODBR) else lb) for c in PAR}
            return log(max(ROOTPRIOR @ famlik(lams, cnt), 1e-300))
        a = minimize_scalar(lambda l: -ll(l), bounds=(1e-6, 0.03), method='bounded', options={'xatol': 1e-7})
        b = minimize(lambda v: -ll(np.exp(v[0]), np.exp(v[1])), x0=[log(max(a.x, 1e-5)), log(max(a.x, 1e-5) * 2)], method='Nelder-Mead')
        LRf = max(0, 2 * (-b.fun + a.fun))
        fam.append(dict(subfamily=f, min=int(C[f].min()), max=int(C[f].max()), total=int(C[f].sum()),
                        lambda_single=a.x, lambda_bg=float(np.exp(b.x[0])), lambda_rodent=float(np.exp(b.x[1])), LR=LRf, P=float(X2.sf(LRf, 1))))
    res['families'] = fam
    json.dump(res, open('bd_results.json', 'w'), indent=1, default=float)
    print(json.dumps(res, indent=1, default=float))
