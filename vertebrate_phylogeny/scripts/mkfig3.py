import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from Bio import Phylo
import numpy as np
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':7})
clade={'Rno':'Mammals','Mmu':'Mammals','Hsa':'Mammals','Mdo':'Mammals','Oan':'Mammals',
'Cpu':'Birds','Apl':'Birds','Nme':'Birds','Sca':'Birds','Cpi':'Turtles','Cmy':'Turtles','Ppi':'Squamates','Ema':'Squamates','Aca':'Squamates',
'Atr':'Amphibians','Hri':'Amphibians','Pwa':'Amphibians','Lch':'Coelacanth','Loc':'Ray-finned fishes','Aru':'Ray-finned fishes','Pse':'Ray-finned fishes','Bbr':'Ray-finned fishes','Asa':'Ray-finned fishes','Aan':'Ray-finned fishes','Eel':'Ray-finned fishes',
'Cmi':'Cartilaginous fishes','Ara':'Cartilaginous fishes','Sca2':'Cartilaginous fishes','Rty':'Cartilaginous fishes'}
spn={'Rno':'Rat','Mmu':'Mouse','Hsa':'Human','Mdo':'Opossum','Cpu':'Ruff','Apl':'Mallard','Nme':'Guineafowl','Sca':'Ostrich','Cpi':'Painted turtle','Cmy':'Green turtle','Ppi':'Madagascar gecko','Ema':'Leopard gecko',
'Atr':'Tailed frog','Hri':'Reed frog','Pwa':'Iberian newt','Lch':'Coelacanth','Aru':'Sterlet','Pse':'Bichir','Bbr':'Elephantfish','Asa':'Shad','Aan':'Eel','Eel':'Electric eel','Cmi':'Elephant shark','Ara':'Thorny skate','Sca2':'Catshark','Rty':'Whale shark'}
cc={'Mammals':'#a3372b','Birds':'#3d5f8f','Turtles':'#6a8f3d','Squamates':'#1f7a45','Amphibians':'#7a5a12','Coelacanth':'#6a3d8f','Ray-finned fishes':'#2f8fb0','Cartilaginous fishes':'#555555'}
t=Phylo.read('/home/claude/g7/phylo2/core.treefile','newick')
t.root_at_midpoint(); t.ladderize()
for n in t.get_nonterminals():
    if n.name and '/' in n.name:
        sh,uf=n.name.split('/'); n._uf=float(uf); n.name=None
    else: n._uf=None
tag2col={}
def lab(x):
    tag,gene,acc=x.name.split('_',2)
    return f"{spn.get(tag,tag)} {gene}"
colmap={}
for x in t.get_terminals():
    tag=x.name.split('_')[0]; colmap[lab(x)]=cc[clade[tag]]
fig=plt.figure(figsize=(7.2,8.6))
ax=fig.add_axes([0.01,0.04,0.62,0.93])
Phylo.draw(t,axes=ax,do_show=False,label_func=lambda c: lab(c) if c.is_terminal() else '',
           label_colors=lambda s: colmap.get(s,'black'),show_confidence=False)
depths=t.depths()
term=t.get_terminals(); y={c:i+1 for i,c in enumerate(term)}
def gety(c):
    if c in y: return y[c]
    v=np.mean([gety(k) for k in c.clades]); y[c]=v; return v
gety(t.root)
for n in t.get_nonterminals():
    if n._uf is not None and n._uf>=95:
        ax.plot(depths[n],y[n],'o',ms=2.8,color='black',zorder=5)
ax.set_axis_off(); ax.set_title('a',loc='left',fontweight='bold',fontsize=10)
yl=ax.get_ylim(); ybar=max(yl)-0.2
ax.plot([0.05,0.55],[ybar,ybar],color='black',lw=1)
ax.text(0.3,ybar-0.4,'0.5 substitutions/site',ha='center',fontsize=6.5)
ax.plot(0.9,ybar,'o',ms=2.8,color='black'); ax.text(0.97,ybar,'UFBoot ≥ 95',va='center',fontsize=6.5)
ax2=fig.add_axes([0.70,0.40,0.28,0.55])
rows=[('Rat','Mammals',7,1,9),('Mouse','Mammals',8,1,8),('Human','Mammals',6,1,11),('Opossum','Mammals',2,1,7),('Platypus','Mammals',0,1,None),
('Ruff','Birds',1,0,6),('Chicken','Birds',0,0,None),('Painted turtle','Turtles',1,1,6),('Green anole','Squamates',0,1,None),('Xenopus','Amphibians',0,0,None),
('Coelacanth','Coelacanth',1,1,0),('Spotted gar','Ray-finned fishes',1,0,0),('Zebrafish','Ray-finned fishes',0,0,None),('Elephant shark','Cartilaginous fishes',1,1,0),('Sea lamprey','Jawless',0,0,None)]
for i,(sp,cl,n1,n2,syn) in enumerate(rows):
    yy=len(rows)-i
    ax2.text(0,yy,sp,ha='left',va='center',color=cc.get(cl,'black'),fontsize=7)
    ax2.text(1.55,yy,str(n1) if n1 else '–',ha='center',va='center',fontsize=7,fontweight='bold' if n1 else 'normal')
    ax2.text(2.25,yy,'✓' if n2 else '–',ha='center',va='center',fontsize=7)
    ax2.text(2.95,yy,'' if syn is None else ('n.a.' if syn==0 else f'{syn}/11'),ha='center',va='center',fontsize=6.5)
ax2.text(1.55,len(rows)+1.1,'Cluster-type\nSLFN',ha='center',fontsize=6.5,fontweight='bold')
ax2.text(2.25,len(rows)+1.1,'SLFNL1',ha='center',fontsize=6.5,fontweight='bold')
ax2.text(2.95,len(rows)+1.1,'Shared\nflanks',ha='center',fontsize=6.5,fontweight='bold')
ax2.set_xlim(-0.1,3.3); ax2.set_ylim(0.3,len(rows)+2.2); ax2.set_axis_off()
ax2.set_title('b',loc='left',fontweight='bold',fontsize=10)
ax3=fig.add_axes([0.70,0.05,0.28,0.32]); ax3.set_axis_off()
ax3.text(0,1,'c',fontweight='bold',fontsize=10,transform=ax3.transAxes,va='top')
lines=[('Cartilaginous fishes','16/18'),('Ray-finned fishes','22/24'),('Amphibians','24/25'),('Turtles','18/19'),('Squamates','8/9'),('Birds','103/127')]
ax3.text(0,0.90,'Species with an N-terminal-domain\nSchlafen protein in RefSeq',fontsize=6.8,va='top',transform=ax3.transAxes)
for i,(k,v) in enumerate(lines):
    ax3.text(0,0.72-i*0.075,k,color=cc[k],fontsize=7,transform=ax3.transAxes,fontweight='bold')
    ax3.text(0.85,0.72-i*0.075,v,fontsize=7,transform=ax3.transAxes,ha='right')
ax3.text(0,0.18,'Mammals',color=cc['Mammals'],fontsize=7,fontweight='bold',transform=ax3.transAxes)
ax3.text(0,0.105,'Coelacanth',color=cc['Coelacanth'],fontsize=7,fontweight='bold',transform=ax3.transAxes)
fig.savefig('/home/claude/g7/v6/fig/Fig3.png',dpi=300); fig.savefig('/home/claude/g7/v6/fig/Fig3.tif',dpi=300,pil_kwargs={'compression':'tiff_lzw'})
