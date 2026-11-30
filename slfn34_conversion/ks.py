import numpy as np, json, itertools
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.codonalign.codonseq import CodonSeq, cal_dn_ds
cds={r.id:str(r.seq) for r in SeqIO.parse('cds.fa','fasta')}
aln={r.id:str(r.seq) for r in SeqIO.parse('prot.aln','fasta')}
use=[k for k in aln if not k.startswith('Rrat')]
# back-translate
cal={}
for k in use:
    s=cds[k]; i=0; out=[]
    for a in aln[k]:
        if a=='-': out.append('---')
        else: out.append(s[3*i:3*i+3]); i+=1
    cal[k]=out
L=len(aln[use[0]])
keep=[j for j in range(L) if all(cal[k][j]!='---' for k in use)]
print('gap-free codons',len(keep))
seqs={k:''.join(cal[k][j] for j in keep) for k in use}
open('codon_gapfree.fa','w').write(''.join(f'>{k}\n{v}\n' for k,v in seqs.items()))
genus={k:k.split('_')[0] for k in use}
def ks(a,b,lo,hi):
    try:
        dn,ds=cal_dn_ds(CodonSeq(seqs[a][3*lo:3*hi]),CodonSeq(seqs[b][3*lo:3*hi]),method='NG86')
        return ds if ds>=0 else np.nan
    except Exception: return np.nan
n=len(keep); W=100; S=20
wins=[(i,min(i+W,n)) for i in range(0,n-W+1,S)]
within=[(a,b) for a,b in itertools.combinations(use,2) if genus[a]==genus[b]]
between=[(a,b) for a,b in itertools.combinations(use,2) if genus[a]!=genus[b]]
res=[]
for lo,hi in wins:
    w={f'{a}|{b}':ks(a,b,lo,hi) for a,b in within}
    bt=np.nanmedian([ks(a,b,lo,hi) for a,b in between])
    res.append(dict(lo=lo,hi=hi,between_median=bt,**w))
import pandas as pd
df=pd.DataFrame(res); df.to_csv('ks_windows.tsv',sep='\t',index=False)
pd.set_option('display.width',250); print(df.round(3).to_string())
