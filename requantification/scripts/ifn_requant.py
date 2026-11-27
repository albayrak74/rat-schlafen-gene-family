import pandas as pd,numpy as np,glob,os,json,sys
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
t2g=pd.read_csv('t2g.tsv',sep='\t',header=None,index_col=0)[1]
SL=['Slfn1','Slfn2','Slfn3','Slfn4','Slfn5','Slfn9','Slfn14','Slfnl1']; ISG=['Stat1','Rsad2','Mx1','Oasl','Isg15','Irf7']
def load(d):
    C={};M={}
    for f in sorted(glob.glob(f'{d}/*/quant.sf')):
        s=f.split('/')[1]; q=pd.read_csv(f,sep='\t',index_col=0)
        C[s]=q.NumReads.groupby(t2g.reindex(q.index).values).sum()
        m=json.load(open(f'{d}/{s}/aux_info/meta_info.json')); M[s]=(m['num_processed'],m['percent_mapped'])
    return pd.DataFrame(C).T.round().astype(int),pd.DataFrame(M,index=['reads','pct_mapped']).T
def de(C,meta,design,contrast):
    keep=C.columns[(C>=10).sum()>=3]
    dds=DeseqDataSet(counts=C[keep],metadata=meta,design=design,quiet=True); dds.deseq2()
    st=DeseqStats(dds,contrast=contrast,quiet=True); st.summary(); r=st.results_df
    g=[x for x in SL+ISG]; out=r.reindex(g)[['baseMean','log2FoldChange','lfcSE','pvalue','padj']]
    out['counts_mean']=C.reindex(columns=g).mean().values
    return out
res=[]
which=sys.argv[1]
if which=='astro':
    C,M=load('q_astro'); print(M)
    meta=pd.DataFrame({'grp':[s.rsplit('_',1)[0] for s in C.index]},index=C.index)
    for trt in ['IFNb','IFNg']:
        sub=meta[meta.grp.isin(['Control',trt])]
        o=de(C.loc[sub.index],sub,'~grp',['grp',trt,'Control']); o.insert(0,'contrast',f'astrocytes {trt} vs Control'); res.append(o)
else:
    C,M=load('q_endo'); print(M)
    meta=pd.DataFrame({'inf':[s.split('_')[1] for s in C.index],'dpi':[s.split('_')[2] for s in C.index]},index=C.index)
    o=de(C,meta,'~dpi+inf',['inf','SEOV','Mock']); o.insert(0,'contrast','endothelial SEOV vs Mock (adj. dpi)'); res.append(o)
R=pd.concat(res); R.index.name='gene'; R.to_csv(f'ifn_requant_{which}.tsv',sep='\t'); M.to_csv(f'ifn_requant_{which}_libs.tsv',sep='\t')
pd.set_option('display.width',200); print(R.round(3).to_string())
