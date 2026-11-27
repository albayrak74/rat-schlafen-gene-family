import pandas as pd,numpy as np,glob,json
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from statsmodels.stats.multitest import multipletests
t2g=pd.read_csv('t2g.tsv',sep='\t',header=None,index_col=0)[1]
runs=pd.read_csv('bodymap_runs.tsv',sep='\t').set_index('run_accession').sample_title
SL=['Slfn1','Slfn2','Slfn3','Slfn4','Slfn5','Slfn9','Slfn14','Slfnl1']
C={};meta=[]
for f in sorted(glob.glob('q_deep/*/quant.sf')):
    r=f.split('/')[1]; q=pd.read_csv(f,sep='\t',index_col=0)
    C[r]=q.NumReads.groupby(t2g.reindex(q.index).values).sum()
    _,o,s,w,rep=runs[r].split('_'); meta.append(dict(run=r,organ=o,sex=s,week=int(w),rep=int(rep)))
C=pd.DataFrame(C).T.round().astype(int); M=pd.DataFrame(meta).set_index('run')
res=[]
for o in ['Spl','Thm','Tst']:
    m=M[(M.organ==o)&M.week.isin([21,104])].copy(); m['age']=np.where(m.week==104,'old','young')
    c=C.loc[m.index]; keep=c.columns[(c>=10).sum()>=3]
    design='~sex+age' if m.sex.nunique()>1 else '~age'
    dds=DeseqDataSet(counts=c[keep],metadata=m[['sex','age']],design=design,quiet=True); dds.deseq2()
    st=DeseqStats(dds,contrast=['age','old','young'],quiet=True); st.summary(); r=st.results_df.reindex(SL)
    r['organ']=o; r['n_old']=(m.age=='old').sum(); r['n_young']=(m.age=='young').sum()
    r['mean_reads_young']=c.loc[m.age=='young'].reindex(columns=SL).mean().values; r['mean_reads_old']=c.loc[m.age=='old'].reindex(columns=SL).mean().values
    ok=r.pvalue.notna(); r['fdr_family']=np.nan; r.loc[ok,'fdr_family']=multipletests(r.loc[ok,'pvalue'],method='fdr_bh')[1]
    res.append(r)
R=pd.concat(res); R.index.name='gene'; R=R.reset_index()[['organ','gene','n_young','n_old','mean_reads_young','mean_reads_old','baseMean','log2FoldChange','lfcSE','pvalue','padj','fdr_family']]
R.to_csv('deep_age_de.tsv',sep='\t',index=False); pd.set_option('display.width',250); print(R.round(4).to_string())
