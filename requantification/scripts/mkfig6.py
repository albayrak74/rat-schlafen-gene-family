import pandas as pd,numpy as np,glob,json,matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.edgecolor':'#c3c2b7','xtick.color':'#52514e','ytick.color':'#52514e','axes.spines.top':False,'axes.spines.right':False})
SEQ=LinearSegmentedColormap.from_list('s',['#f7f6f2','#a9cbf2','#2a78d6','#0d3a75'])
BLUE,ORANGE,AQUA,GREY,PURP='#2a78d6','#eb6834','#1baf7a','#898781','#7a5bd1'
ORG={'Adr':'Adrenal','Brn':'Brain','Hrt':'Heart','Kdn':'Kidney','Lng':'Lung','Lvr':'Liver','Msc':'Muscle','Spl':'Spleen','Thm':'Thymus','Tst':'Testis','Utr':'Uterus'}
R='/home/claude/g7/repo/slfn-repo/results/'
L=pd.read_csv(R+'bodymap_slfn_log2cpm.csv',index_col=0); tau=pd.read_csv(R+'bodymap_tau.csv',index_col=0).iloc[:,0]
GENES=['Slfn1','Slfn2','Slfn4','Slfn5','Slfn9']
M=L.groupby('organ')[GENES].mean().rename(index=ORG)
f=plt.figure(figsize=(7.3,6.4)); gs=f.add_gridspec(2,3,height_ratios=[1,1],hspace=0.55,wspace=0.8)
ax=f.add_subplot(gs[0,:2]); im=ax.imshow(M.T.values,cmap=SEQ,aspect='auto',vmin=0,vmax=8.5)
for i in range(M.shape[1]):
    for j in range(M.shape[0]): v=M.T.iat[i,j]; ax.text(j,i,f'{v:.1f}',ha='center',va='center',fontsize=5.6,color='white' if v>5.5 else '#0b0b0b')
ax.set_yticks(range(len(GENES)),[f'$\\it{{{g}}}$  (τ={tau[g]:.2f})' for g in GENES],fontsize=6.5); ax.set_xticks(range(len(M)),M.index,rotation=40,ha='right'); ax.tick_params(length=0); ax.spines[:].set_visible(False)
cb=f.colorbar(im,ax=ax,fraction=0.03,pad=0.02); cb.set_label('log$_2$(CPM+1)',fontsize=6.5); cb.outline.set_visible(False)
ax.set_title('a  Mean expression across organs (F344 rat BodyMap)',loc='left',fontweight='bold',fontsize=9)
ax=f.add_subplot(gs[0,2]); sub=L.groupby('week')[GENES].mean()
for g,c in zip(['Slfn4','Slfn9','Slfn2','Slfn5'],[ORANGE,PURP,AQUA,BLUE]): ax.plot(range(4),sub[g],marker='o',ms=3.5,color=c,lw=1.6,label=g)
ax.set_xticks(range(4),['2','6','21','104']); ax.set_xlabel('Age (weeks)'); ax.set_ylabel('Mean log$_2$(CPM+1), all organs'); ax.set_ylim(1.2,7.6); ax.legend(frameon=False,ncol=2,loc='upper left',prop={'style':'italic','size':6}); ax.set_title('b',loc='left',fontweight='bold',fontsize=9)
for k,(g,c) in enumerate([('Slfn4',ORANGE),('Slfn9',PURP)]):
    ax=f.add_subplot(gs[1,k]); t=L.groupby(['organ','week'])[g].mean().unstack()
    for o in t.index:
        hl=o in ('Tst','Lng','Kdn','Spl')
        ax.plot(range(4),t.loc[o],color=c if hl else '#c3c2b7',lw=1.4 if hl else 0.8,marker='o' if hl else None,ms=2.5)
        if hl: ax.text(3.08,t.loc[o].iloc[-1]+(0.12 if o=='Tst' and g=='Slfn9' else (-0.12 if o=='Kdn' and g=='Slfn9' else 0)),ORG[o],fontsize=5.6,va='center',color=c)
    ax.set_xticks(range(4),['2','6','21','104']); ax.set_xlabel('Age (weeks)'); ax.set_xlim(-0.2,3.9); ax.set_title(f'{"cd"[k]}  {g}',loc='left',fontweight='bold',fontsize=9,fontstyle='italic')
    if k==0: ax.set_ylabel('log$_2$(CPM+1)')
# e: Slfnl1 in testis, deposited (mean of 4) and re-quantified (15 M reads, one library per age)
ax=f.add_subplot(gs[1,2]); t=L[L.organ=='Tst'].groupby('week').Slfnl1.mean()
ax.plot(range(4),t.values,color='#0b0b0b',lw=1.4,marker='o',ms=3,label='Deposited, log$_2$(CPM+1)')
D=pd.read_csv('/home/claude/g7/rnaseq/deep_log2tpm_slfn.csv',index_col=0); d=D[D.organ=='Tst'].groupby('week').Slfnl1.mean().sort_index()
ax.plot(range(4),d.values,color=GREY,lw=1.4,marker='s',ms=3,ls='--',label='Re-quantified, log$_2$(TPM+1)')
ax.set_xticks(range(4),['2','6','21','104']); ax.set_xlabel('Age (weeks)'); ax.set_xlim(-0.2,3.4); ax.legend(frameon=False,fontsize=5.6,loc='lower center'); ax.set_ylim(-1.6,None)
ax.set_title('e  Slfnl1, testis',loc='left',fontweight='bold',fontsize=9,fontstyle='italic')
f.savefig('/home/claude/g7/v6/fig/Fig6.tif',dpi=600,bbox_inches='tight',pil_kwargs={'compression':'tiff_lzw'}); f.savefig('/home/claude/g7/v6/fig/Fig6.png',dpi=200,bbox_inches='tight')
