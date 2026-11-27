import pandas as pd,numpy as np,glob,json
t2g=pd.read_csv('/home/claude/g7/rnaseq/t2g.tsv',sep='\t',header=None,index_col=0)[1]
runs=pd.read_csv('/home/claude/g7/rnaseq/bodymap_runs.tsv',sep='\t').set_index('run_accession').sample_title
genes=['Slfn1','Slfn2','Slfn3','Slfn4','Slfn5','Slfn9','Slfn14','Slfnl1']
rows=[]
for f in sorted(glob.glob('/home/claude/g7/rnaseq/q_deep/*/quant.sf')):
    r=f.split('/')[-2]; q=pd.read_csv(f,sep='\t',index_col=0); k=t2g.reindex(q.index).values
    tpm=q.TPM.groupby(k).sum().reindex(genes).fillna(0); nr=q.NumReads.groupby(k).sum().reindex(genes).fillna(0)
    m=json.load(open(f.replace('quant.sf','aux_info/meta_info.json')))
    _,o,s,w,rep=runs[r].split('_')
    rows.append(dict(run=r,sample=runs[r].replace('SEQC_',''),organ=o,sex=s,week=int(w),reads=m['num_processed'],pct_mapped=round(m['percent_mapped'],2),**{g:np.log2(tpm[g]+1) for g in genes},**{'reads_'+g:round(nr[g],1) for g in genes}))
D=pd.DataFrame(rows).set_index('sample'); D.to_csv('/home/claude/g7/rnaseq/deep_log2tpm_slfn.csv')
pd.set_option('display.width',250); print(D[['organ','sex','week','reads']+['reads_'+g for g in genes]].sort_values(['organ','week','sex']).to_string())
