import json, numpy as np, time
from math import log
from scipy.optimize import minimize_scalar, minimize
from scipy.stats import chi2, poisson
exec(open('bd.py').read().split("if __name__")[0])
def fit(fams, counts=None, prior=None):
    counts = C if counts is None else counts; pr = ROOTPRIOR if prior is None else prior
    def ll(lb, lr=None):
        lams = {c: (lr if (lr is not None and c in RODBR) else lb) for c in PAR}
        return sum(log(max(pr @ famlik(lams, counts[f].to_dict()), 1e-300)) for f in fams)
    a = minimize_scalar(lambda l: -ll(l), bounds=(1e-5, 0.03), method='bounded', options={'xatol': 1e-6})
    b = minimize(lambda v: -ll(np.exp(v[0]), np.exp(v[1])), x0=[log(a.x), log(a.x * 2)], method='Nelder-Mead', options={'xatol': 1e-4, 'fatol': 1e-4})
    LR = max(0, 2 * (a.fun - b.fun))
    return dict(lam=a.x, lbg=float(np.exp(b.x[0])), lrod=float(np.exp(b.x[1])), LR=LR, P=float(chi2.sf(LR, 1)))
out = {}
t = time.time()
for f in FAM:
    out['drop ' + f] = fit([g for g in FAM if g != f])
x2 = x[~x.partial_model.astype(bool)]
C2 = pd.crosstab(x2.species, x2.subfamily).reindex(index=sp, columns=FAM, fill_value=0)
out['complete models only'] = fit(FAM, counts=C2)
for mu in [1.0, 2.0]:
    pr = np.r_[0, poisson.pmf(np.arange(1, NMAX + 1), mu)]; pr /= pr.sum()
    out[f'Poisson root prior mean {mu}'] = fit(FAM, prior=pr)
json.dump(out, open('robust.json', 'w'), indent=1)
for k, v in out.items(): print(k, {a: round(b, 5) for a, b in v.items()})
print('time', time.time() - t)
