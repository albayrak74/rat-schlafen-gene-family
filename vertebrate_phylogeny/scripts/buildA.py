import pandas as pd,pyhmmer,json,re
from pyhmmer.easel import SequenceFile,Alphabet
ab=Alphabet.amino()
k=pd.read_pickle('tree_set.pkl')
df=pd.read_pickle('all.pkl')
keep_sp=dict(zip(k.sp,k.tag)); keep_sp.update({'Anolis carolinensis':'Aca','Ornithorhynchus anatinus':'Oan','Monodelphis domestica':'Mdo','Latimeria chalumnae':'Lch','Lepisosteus oculatus':'Loc','Xenopus tropicalis':'Xtr','Microcaecilia unicolor':'Mun'})
def albA(doms):
    a=[x for x in doms if x[0]=='SLFN_AlbA_2']
    if not a: return None
    a=min(a,key=lambda x:x[3]); return (a[1],a[2])
# ingroup: SLFN from tree_set + SLFNL1 from all
rows=[]
for _,r in k.iterrows():
    c=albA(r.doms); rows.append((r.label,r.seq[max(0,c[0]-21):c[1]+20],r.type))
s1=df[(df.desc.str.contains('like protein 1',case=False))|(df.get('sym').astype(str).str.upper()=='SLFNL1')]
s1=s1[s1.sp.isin(keep_sp)].sort_values('len',ascending=False).drop_duplicates('sp')
for _,r in s1.iterrows():
    c=albA(r.doms); rows.append((f"{keep_sp[r.sp]}_SLFNL1_{r.prot.split('.')[0][-6:]}",r.seq[max(0,c[0]-21):c[1]+20],'SLFNL1'))
# outgroup SAMD9/SAMD9L from hits1
h=pd.read_csv('hits1.tsv',sep='\t')
og=h[(h.dom=='SLFN_AlbA_2')&h.desc.str.contains('sterile alpha motif domain-containing protein 9',case=False)]
og=og.sort_values('len',ascending=False).drop_duplicates(['sp','desc'])
asm=json.load(open('assemblies.json'))
for sp,gr in og.groupby('sp'):
    with SequenceFile(f'prot/{sp}.faa.gz',digital=False) as sf:
        seqs={ (s.name if isinstance(s.name,str) else s.name.decode()):(s.sequence if isinstance(s.sequence,str) else s.sequence.decode()) for s in sf}
    seen=set()
    for _,r in gr.iterrows():
        nm='SAMD9L' if '9-like' in r.desc else 'SAMD9'
        if nm in seen: continue
        seen.add(nm); rows.append((f"{sp}_{nm}_{r.prot.split('.')[0][-6:]}",seqs[r.prot][max(0,r['from']-21):r['to']+20],'outgroup'))
open('albA_all.fa','w').write(''.join(f'>{a}\n{b}\n' for a,b,c in rows))
pd.DataFrame(rows,columns=['label','seq','type']).to_csv('albA_set.tsv',sep='\t',index=False)
print(pd.Series([c for a,b,c in rows]).value_counts())
print([a for a,b,c in rows if c=='outgroup'])
