import pandas as pd,numpy as np,pickle,os,glob
from scipy.stats import spearmanr,pearsonr
t2g=pd.read_csv('t2g.tsv',sep='\t',header=None,index_col=0)[1]
sub=pd.read_csv('subset88.tsv',sep='\t',dtype=str)
genes=['Slfn1','Slfn2','Slfn3','Slfn4','Slfn5','Slfn9','Slfn14','Slfnl1']
rows={};ncount={}
for _,r in sub.iterrows():
    f=f'quant/{r.run_accession}/quant.sf'
    if not os.path.exists(f): continue
    q=pd.read_csv(f,sep='\t',index_col=0)
    g=q.TPM.groupby(t2g.reindex(q.index).values).sum()
    nr=q.NumReads.groupby(t2g.reindex(q.index).values).sum()
    key=r.sample_title.replace('SEQC_','')
    rows[key]=g.reindex(genes).fillna(0); ncount[key]=nr.reindex(genes).fillna(0)
new=np.log2(pd.DataFrame(rows).T+1); nreads=pd.DataFrame(ncount).T
old=pd.read_csv('/home/claude/g7/repo/slfn-repo/results/bodymap_slfn_log2cpm.csv',index_col=0)
common=new.index.intersection(old.index)
res=[]
for gname in genes:
    a=new.loc[common,gname]; b=old.loc[common,gname]
    rho=spearmanr(a,b).correlation; r=pearsonr(a,b)[0]
    # organ means
    ma=a.groupby(old.loc[common,'organ']).mean(); mb=b.groupby(old.loc[common,'organ']).mean()
    res.append(dict(gene=gname,n=len(common),spearman_samples=round(rho,3),pearson_samples=round(r,3),spearman_organ_means=round(spearmanr(ma,mb).correlation,3),
                    top_organ_new=ma.idxmax(),top_organ_old=mb.idxmax(),median_reads_new=float(nreads.loc[common,gname].median())))
R=pd.DataFrame(res); print(R.to_string()); R.to_csv('requant_vs_original.tsv',sep='\t',index=False)
new.join(old[['organ','sex','week']]).to_csv('requant_log2tpm_slfn.csv')
