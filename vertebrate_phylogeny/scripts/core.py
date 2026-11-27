import pyhmmer,json,re,pandas as pd
from pyhmmer.easel import SequenceFile,Alphabet
from pyhmmer.plan7 import HMMFile
ab=Alphabet.amino()
hm={ (h.name if isinstance(h.name,str) else h.name.decode()):h for h in HMMFile('/home/claude/g7/repo/slfn-repo/hmm/pfam_slfn.hmm')}
def nm(x): return x if isinstance(x,str) else x.decode()
recs=[]
def scan(seqs,sp_of,label):
    out={}
    for top in pyhmmer.hmmsearch([hm['B3R'],hm['SLFN_AlbA_2'],hm['SLFN_GTPase-like']],seqs,E=1e-2,domE=1e-2):
        q=nm(top.query.name)
        for hit in top:
            if not hit.included: continue
            n=nm(hit.name)
            for d in hit.domains.included:
                out.setdefault(n,[]).append((q,d.env_from,d.env_to,d.i_evalue))
    return out
# extra
with SequenceFile('extra.fa',digital=True,alphabet=ab) as sf: ex=sf.read_block()
dx=scan(ex,None,'extra')
rows=[]
for s in ex:
    n=nm(s.name); desc=nm(s.description); sp=re.search(r'\[(.*)\]$',desc).group(1)
    doms=dx.get(n,[])
    rows.append(dict(src='extra',sp=sp,prot=n,len=len(s),desc=desc,doms=doms,seq=s.textize().sequence))
# proteome genes
g=pd.read_csv('genes_jack.tsv',sep='\t')
asm=json.load(open('assemblies.json'))
want=set(g.hit)
for t in asm:
    with SequenceFile(f'prot/{t}.faa.gz',digital=True,alphabet=ab) as sf: blk=sf.read_block()
    sub=[s for s in blk if t+'|'+nm(s.name) in want]
    if not sub: continue
    b=pyhmmer.easel.DigitalSequenceBlock(ab,sub); d=scan(b,None,t)
    for s in sub:
        n=nm(s.name); row=g[g.hit==t+'|'+n].iloc[0]
        rows.append(dict(src='proteome',sp=asm[t][2],prot=n,len=len(s),desc=nm(s.description),doms=d.get(n,[]),seq=s.textize().sequence,sym=row.sym,gid=row.gid))
df=pd.DataFrame(rows)
def corecoords(doms):
    b=[x for x in doms if x[0]=='B3R']; a=[x for x in doms if x[0]=='SLFN_AlbA_2']
    if not a: return None
    a=min(a,key=lambda x:x[3]); st=min(x[1] for x in b) if b else a[1]
    return (st,a[2])
df['core']=df.doms.apply(corecoords)
df['hasB3R']=df.doms.apply(lambda d:any(x[0]=='B3R' for x in d))
df['hasG']=df.doms.apply(lambda d:any(x[0]=='SLFN_GTPase-like' for x in d))
df.to_pickle('all.pkl')
print(df.groupby('src').size()); print(df[df.src=='extra'][['hasB3R','hasG']].value_counts())
print(df[(df.src=='extra')&df.core.isna()].desc.str[:70].value_counts().head())
