import pyhmmer,json,csv
from pyhmmer.easel import SequenceFile,Alphabet,TextSequence
ab=Alphabet.amino()
tags=list(json.load(open('assemblies.json')).keys())
allseq=[];meta={}
for t in tags:
    with SequenceFile(f'prot/{t}.faa.gz',digital=True,alphabet=ab) as sf:
        for s in sf.read_block():
            n=s.name.decode() if isinstance(s.name,bytes) else s.name
            s.name=(t+"|"+n); allseq.append(s)
            meta[t+'|'+n]=(len(s),(s.description.decode() if isinstance(s.description,bytes) else s.description))
blk=pyhmmer.easel.DigitalSequenceBlock(ab,allseq)
# seeds: core region (B3R+AlbA_2) of rat Slfn5, Slfn14, human SLFN11, Cmi Slfn9
import pandas as pd
h=pd.read_csv('hits1.tsv',sep='\t')
seeds={}
def core(sp,prot):
    d=h[(h.sp==sp)&(h.prot==prot)&h.dom.isin(['B3R','SLFN_AlbA_2'])]
    return int(d['from'].min()),int(d['to'].max())
seedprot={}
for k,v in meta.items(): pass
want=[('Rno','Slfn5'),('Rno','Slfn14'),('Hsa','SLFN11'),('Cmi','schlafen family member 9')]
ft={t:pd.read_csv(f'prot/{t}.ft.tsv',sep='\t',header=None,names=['prot','gid','sym','chr','s','e','str']) for t in ['Rno','Hsa']}
idx={ (s.name if isinstance(s.name,str) else s.name.decode()):s for s in allseq}
out=[]
for sp,key in want:
    if sp in ft:
        prots=ft[sp][ft[sp].sym==key].prot.tolist()
    else:
        prots=[k.split('|')[1] for k,v in meta.items() if k.startswith(sp+'|') and key in v[1]]
    prots=[p for p in prots if (sp+'|'+p) in idx and ((h.sp==sp)&(h.prot==p)).any()]
    p=max(prots,key=lambda x:meta[sp+'|'+x][0])
    a,b=core(sp,p); seq=idx[sp+'|'+p].textize().sequence[a-1:b]
    out.append((sp+'|'+p,seq))
open('seeds.fa','w').write(''.join(f'>{n}\n{s}\n' for n,s in out))
res=set()
rows=[]
for n,s in out:
    q=TextSequence(name=n,sequence=s).digitize(ab)
    for it in pyhmmer.hmmer.jackhmmer(q,blk,max_iterations=5,E=1e-5,incE=1e-5,incdomE=1e-5,checkpoints=False):
        pass
    for hit in it.hits:
        if hit.included:
            nm=hit.name.decode() if isinstance(hit.name,bytes) else hit.name
            for d in hit.domains.included:
                rows.append([n,nm,d.env_from,d.env_to,d.i_evalue,meta[nm][0],meta[nm][1]])
    print(n,it.iteration,len([x for x in it.hits if x.included]),it.converged)
with open('jack.tsv','w') as f:
    w=csv.writer(f,delimiter='\t'); w.writerow(['seed','hit','from','to','ie','len','desc']); w.writerows(rows)
