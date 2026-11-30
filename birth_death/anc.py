import json, numpy as np
exec(open('bd.py').read().split("if __name__")[0])
B = json.load(open('bd_results.json'))
lams = {c: (B['lambda_rodent'] if c in RODBR else B['lambda_background']) for c in PAR}
def post(fam, node):
    cnt = C[fam].to_dict()
    def L(i):
        if LEAF[i]:
            v = np.zeros(NMAX + 1); v[int(cnt[LEAF[i]])] = 1; return v
        out = np.ones(NMAX + 1)
        for c in CH[i]: out *= Pmat(lams[c], BL[c]) @ L(c)
        return out
    res = []
    for k in range(NMAX + 1):
        # clamp node state k
        def Lc(i):
            if i == node:
                v = L(i).copy(); m = np.zeros(NMAX + 1); m[k] = v[k]; return m
            if LEAF[i]: return L(i)
            out = np.ones(NMAX + 1)
            for c in CH[i]: out *= Pmat(lams[c], BL[c]) @ Lc(c)
            return out
        res.append(ROOTPRIOR @ Lc(root.id))
    p = np.array(res); return p / p.sum()
clades = {
 'Murinae (Rattus, Mus, Mastomys, Arvicanthis, Grammomys)': ['Rattus_norvegicus', 'Mus_musculus', 'Mastomys_coucha', 'Arvicanthis_niloticus', 'Grammomys_surdaster'],
 'Muridae (Murinae, Acomys, gerbils)': ['Rattus_norvegicus', 'Mus_musculus', 'Acomys_russatus', 'Meriones_unguiculatus', 'Psammomys_obesus'],
 'Eumuroida (Muridae + Cricetidae)': ['Rattus_norvegicus', 'Cricetulus_griseus', 'Peromyscus_maniculatus'],
 'Rattus + Mus': ['Rattus_norvegicus', 'Mus_musculus'],
}
out = {}
for fam in ['Slfn3/4 type (GTPase-like)', 'Slfn1/2 type']:
    for name, sps in clades.items():
        nd = mrca(sps); p = post(fam, nd)
        out[f'{fam} | {name}'] = dict(age_My=H[nd], leaves=len(leaves(nd)), P_ge2=float(p[2:].sum()), P_1=float(p[1]), P_0=float(p[0]), mode=int(p.argmax()))
        print(fam, '|', name, round(H[nd], 1), 'n=', len(leaves(nd)), 'P(>=2)=', round(p[2:].sum(), 3), 'P(1)=', round(p[1], 3), 'mode', p.argmax())
json.dump(out, open('anc.json', 'w'), indent=1)
