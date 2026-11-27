import pandas as pd,numpy as np,matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
from scipy.stats import spearmanr
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':7})
new=pd.read_csv('/home/claude/g7/rnaseq/requant_log2tpm_slfn.csv',index_col=0)
old=pd.read_csv('/home/claude/g7/repo/slfn-repo/results/bodymap_slfn_log2cpm.csv',index_col=0)
R=pd.read_csv('/home/claude/g7/rnaseq/requant_vs_original.tsv',sep='\t').set_index('gene')
A=pd.read_csv('/home/claude/g7/repo/slfn-repo/results/bodymap_slfn_age_sex.csv'); A=A[A.test=='age']
common=new.index.intersection(old.index); print('n new',len(new),'common',len(common))
four=['Slfn2','Slfn4','Slfn5','Slfn9']
organs=sorted(old.organ.unique()); cmap=plt.get_cmap('tab20')
oc={o:cmap(i*2 if i<10 else 1) for i,o in enumerate(organs)}
oc={o:c for o,c in zip(organs,['#1f77b4','#aec7e8','#ff7f0e','#ffbb78','#2ca02c','#98df8a','#d62728','#ff9896','#9467bd','#c5b0d5','#8c564b'])}
fig=plt.figure(figsize=(7.2,5.6))
for i,g in enumerate(four):
    ax=fig.add_axes([0.07+i*0.24,0.60,0.18,0.30])
    for o in organs:
        idx=[k for k in common if old.loc[k,'organ']==o]
        ax.scatter(old.loc[idx,g],new.loc[idx,g],s=6,color=oc[o],label=o)
    ax.set_title(f'$\\it{{{g}}}$  ρ = {spearmanr(new.loc[common,g],old.loc[common,g]).correlation:.2f}',fontsize=7.5)
    ax.set_xlabel('Deposited, log2(CPM+1)')
    if i==0: ax.set_ylabel('Re-quantified, log2(TPM+1)')
    if i==0: ax.text(-0.35,1.12,'a',transform=ax.transAxes,fontweight='bold',fontsize=10)
h,l=ax.get_legend_handles_labels()
fig.legend(h,l,loc='upper center',ncol=11,frameon=False,fontsize=6.5,handletextpad=0.1,columnspacing=0.8,bbox_to_anchor=(0.5,0.995))
ax=fig.add_axes([0.07,0.10,0.40,0.36])
order=R.sort_values('spearman_samples',ascending=False).index
x=np.arange(len(order))
ax.bar(x-0.2,R.loc[order,'spearman_samples'],0.4,color='#3c5a8a',label=f'Libraries (n = {len(common)})')
ax.bar(x+0.2,R.loc[order,'spearman_organ_means'],0.4,color='#a3bce4',label='Organ means (n = 11)')
for xi,g in zip(x,order): ax.text(xi,1.02,f'{R.loc[g,"median_reads_new"]:.0f}',ha='center',fontsize=6.5)
ax.text(-0.6,1.09,'Median reads per 5 M:',fontsize=6.5)
ax.set_xticks(x); ax.set_xticklabels([f'$\\it{{{g}}}$' for g in order],rotation=40,ha='right')
ax.set_ylim(0,1.32); ax.set_yticks(np.arange(0,1.01,0.2)); ax.set_ylabel('Spearman ρ')
ax.legend(loc='upper right',ncol=2,frameon=False,fontsize=6.5)
ax.text(-0.15,1.05,'b',transform=ax.transAxes,fontweight='bold',fontsize=10)
# c
N=new.loc[common].copy(); N['organ']=old.loc[common,'organ']; N['week']=old.loc[common,'week']
rows=[]
for g in four:
    for o in organs:
        s=N[N.organ==o]; d=s[s.week==104][g].mean()-s[s.week==21][g].mean()
        a=A[(A.gene==g)&(A.organ==o)]
        if len(a)==0 or np.isnan(d) or a.log2FC.isna().all(): continue
        rows.append(dict(gene=g,organ=o,full=a.log2FC.iloc[0],fdr=a.fdr_family.iloc[0],req=d))
D=pd.DataFrame(rows); rho=spearmanr(D.full,D.req).correlation
sig=D[D.fdr<0.05]; same=(np.sign(sig.full)==np.sign(sig.req)).sum()
print('pairs',len(D),'rho',round(rho,3),'sig',len(sig),'same',same)
D.to_csv('/home/claude/g7/rnaseq/age_compare.tsv',sep='\t',index=False)
ax=fig.add_axes([0.60,0.10,0.37,0.36])
gc={'Slfn2':'#2e7d4f','Slfn4':'#b24a3b','Slfn5':'#3d5f8f','Slfn9':'#8a6d1f'}
for g in four:
    s=D[D.gene==g]
    ax.scatter(s.full,s.req,s=np.where(s.fdr<0.05,22,7),color=gc[g],label=f'$\\it{{{g}}}$')
ax.axhline(0,color='grey',lw=0.6); ax.axvline(0,color='grey',lw=0.6)
ax.set_xlabel('Age effect, full dataset (log2 FC)'); ax.set_ylabel('Age difference, re-quantified\n(log2 TPM, 104 − 21 weeks)')
ax.set_title(f'ρ = {rho:.2f} ({len(D)} gene–organ pairs)',fontsize=7.5)
ax.legend(frameon=False,fontsize=6.5,loc='upper left')
ax.text(-0.22,1.05,'c',transform=ax.transAxes,fontweight='bold',fontsize=10)
fig.savefig('/home/claude/g7/v6/fig/Fig2.png',dpi=300); fig.savefig('/home/claude/g7/v6/fig/Fig2.tif',dpi=300,pil_kwargs={'compression':'tiff_lzw'})
