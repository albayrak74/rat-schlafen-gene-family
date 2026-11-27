import pandas as pd,numpy as np,matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,TwoSlopeNorm
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8})
DIV=LinearSegmentedColormap.from_list('d',['#104281','#5598e7','#f0efec','#e66767','#a31f1f'])
S=pd.read_excel('/home/claude/g7/v6/out/Supplementary_Tables.xlsx',sheet_name='S6a_IFN_virus')
RQ=pd.concat([pd.read_csv(f'/home/claude/g7/rnaseq/ifn_requant_{k}.tsv',sep='\t') for k in ['astro','endo']])
SL=['Slfn1','Slfn2','Slfn3','Slfn4','Slfn5','Slfn9','Slfn14','Slfnl1']; IS=['Mx1','Irf7','Isg15','Rsad2','Oasl','Stat1']; G=SL+IS
rows=[('Astrocytes, IFN-β 24 h','rq','astrocytes IFNb vs Control'),('Astrocytes, IFN-γ 24 h','rq','astrocytes IFNg vs Control'),
('Oligodendrocyte precursors, IFN-γ','dep',('GSE133508',None)),('Lung endothelial cells, hantavirus','rq','endothelial SEOV vs Mock (adj. dpi)'),
('Hepatocytes, IFN-α 3–6 h','dep',('GSE43723',None)),('INS-1E β cells, IL-1β + IFN-γ','dep',('GSE53453',None)),
('Microglia, IFN-γ 16 h','dep',('GSE6353',None)),('BAL cells, mengovirus 24 h','dep',('GSE98152',None))]
V=pd.DataFrame(np.nan,index=[r[0] for r in rows],columns=G); P=V.copy()
for lab,src,key in rows:
    if src=='rq':
        d=RQ[RQ.contrast==key].set_index('gene')
        for g in G:
            if g in d.index and not pd.isna(d.loc[g,'log2FoldChange']): V.loc[lab,g]=d.loc[g,'log2FoldChange']; P.loc[lab,g]=d.loc[g,'padj']
    else:
        d=S[S.dataset==key[0]].set_index('gene')
        for g in G:
            if g in d.index:
                V.loc[lab,g]=d.loc[g,'log2FC']; P.loc[lab,g]=d.loc[g,'fdr_family'] if g in SL else d.loc[g,'p']
def st(q): return '' if pd.isna(q) else '***' if q<0.001 else '**' if q<0.01 else '*' if q<0.05 else ''
f,ax=plt.subplots(figsize=(10,4.6)); 
X=V.values.astype(float)
im=ax.imshow(np.ma.masked_invalid(X),cmap=DIV,norm=TwoSlopeNorm(0,-3.5,7.5),aspect='auto')
from matplotlib.patches import Rectangle
for i in range(X.shape[0]):
    for j in range(X.shape[1]):
        v=X[i,j]
        if np.isnan(v): ax.add_patch(Rectangle((j-0.5,i-0.5),1,1,color='#e1e0d9')); ax.text(j,i,'–',ha='center',va='center',fontsize=7,color='#898781')
        else: ax.text(j,i,f'{v:.1f}{st(P.iat[i,j])}',ha='center',va='center',fontsize=6.6,color='white' if abs(v)>5 else '#0b0b0b')
ax.axvline(len(SL)-0.5,color='white',lw=4)
ax.set_xticks(range(len(G)),G,fontstyle='italic',rotation=30); ax.set_yticks(range(len(V)),V.index); ax.tick_params(length=0)
for sp in ax.spines.values(): sp.set_visible(False)
ax.text(3.5,-0.85,'Schlafen genes',ha='center',fontweight='bold',fontsize=9); ax.text(len(SL)+2.5,-0.85,'Canonical ISGs (positive controls)',ha='center',fontweight='bold',fontsize=9)
cb=f.colorbar(im,ax=ax,fraction=0.025,pad=0.02); cb.set_label('log$_2$ fold change vs control',fontsize=7); cb.outline.set_visible(False)
f.savefig('/home/claude/g7/v6/fig/Fig5.png',dpi=300,bbox_inches='tight'); f.savefig('/home/claude/g7/v6/fig/Fig5.tif',dpi=600,bbox_inches='tight',pil_kwargs={'compression':'tiff_lzw'})
print(V.round(2).to_string())
