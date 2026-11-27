import pandas as pd
d=pd.read_pickle('all.pkl'); P=d[d.src=='proteome']
tags={'Rattus norvegicus':'Rno','Mus musculus':'Mmu','Homo sapiens':'Hsa','Monodelphis domestica':'Mdo','Ornithorhynchus anatinus':'Oan','Anolis carolinensis':'Aca','Calidris pugnax':'Cpu','Chrysemys picta bellii':'Cpi','Latimeria chalumnae':'Lch','Lepisosteus oculatus':'Loc','Callorhinchus milii':'Cmi'}
def ft(tag):
    f=pd.read_csv(f'prot/{tag}.ft.tsv',sep='\t',header=None,names=['prot','gid','sym','chr','s','e','str'])
    g=f.groupby('gid').agg(sym=('sym','first'),chr=('chr','first'),s=('s','min'),e=('e','max')).reset_index()
    return g.sort_values(['chr','s']).reset_index(drop=True)
def flanks(g,gids,k=6):
    out=set()
    for gid in gids:
        r=g.index[g.gid==gid]
        if not len(r): continue
        i=r[0]; c=g.chr[i]; sub=g[g.chr==c]
        idx=list(sub.index); p=idx.index(i)
        for j in idx[max(0,p-k):p+k+1]:
            if g.gid[j] not in gids: out.add(g.sym[j])
    return out
rows=[]; FL={}
for sp,tag in tags.items():
    g=ft(tag); s=P[(P.sp==sp)]
    cl=s[s.hasB3R | (s.desc.str.contains('schlafen family member',case=False)&~s.desc.str.contains('like 1',case=False))]
    gids=set(int(x) for x in cl.gid.dropna())
    FL[tag]=(flanks(g,gids),cl)
hs=sorted(x for x in FL['Hsa'][0] if not str(x).startswith('LOC'))
print('human flanks',len(hs),hs)
for tag,(fl,cl) in FL.items():
    flu={str(x).upper() for x in fl}; sh=sorted(set(hs)&flu)
    rows.append([tag,len(cl),';'.join(cl.prot),';'.join(map(str,cl.sym)),len(sh),';'.join(sh)])
    print(tag,len(cl),len(sh),sh)
pd.DataFrame(rows,columns=['species','n_clustered_SLFN','proteins','symbols','n_shared_with_human_flanks','shared_flanking_genes']).to_csv('synteny.tsv',sep='\t',index=False)
open('human_flanks.txt','w').write('\n'.join(hs))
