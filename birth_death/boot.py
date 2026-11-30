import json, numpy as np
exec(open('robust.py').read().split("out = {}")[0])
import sys
rng = np.random.default_rng(1000 + int(sys.argv[2]))
lam0 = json.load(open('bd_results.json'))['lambda_global']; obs = json.load(open('bd_results.json'))['LR']
def sim():
    cnt = {}
    for f in FAM:
        val = {root.id: 1}
        stack = [root.id]
        while stack:
            i = stack.pop()
            for c in CH[i]:
                row = Pmat(lam0, BL[c])[val[i]]; row = row / row.sum()
                val[c] = int(rng.choice(NMAX + 1, p=row)); stack.append(c)
        cnt[f] = {LEAF[i]: v for i, v in val.items() if LEAF[i]}
    return pd.DataFrame(cnt).reindex(index=sp)
LRs = []
for b in range(int(__import__("sys").argv[1])):
    _PC.clear()
    d = sim()
    if (d.values > 30).any(): continue
    LRs.append(fit(FAM, counts=d)["LR"]); print(b, round(LRs[-1],3), flush=True)
LRs = np.array(LRs)
res = dict(n=len(LRs), observed_LR=obs, P_boot=float((1 + (LRs >= obs).sum()) / (1 + len(LRs))), null_95=float(np.quantile(LRs, 0.95)))
json.dump(dict(res, LRs=LRs.tolist()), open(f'boot_{sys.argv[2]}.json', 'w'), indent=1); print(res)
