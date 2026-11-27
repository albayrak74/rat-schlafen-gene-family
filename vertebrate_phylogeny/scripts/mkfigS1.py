import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from Bio import Phylo
import numpy as np
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':7})
clade={'Rno':'Mammals','Mmu':'Mammals','Hsa':'Mammals','Mdo':'Mammals','Oan':'Mammals',
'Cpu':'Birds','Apl':'Birds','Nme':'Birds','Sca':'Birds','Cpi':'Turtles','Cmy':'Turtles','Ppi':'Squamates','Ema':'Squamates','Aca':'Squamates',
'Atr':'Amphibians','Hri':'Amphibians','Pwa':'Amphibians','Lch':'Coelacanth','Loc':'Ray-finned fishes','Aru':'Ray-finned fishes','Pse':'Ray-finned fishes','Bbr':'Ray-finned fishes','Asa':'Ray-finned fishes','Aan':'Ray-finned fishes','Eel':'Ray-finned fishes',
'Cmi':'Cartilaginous fishes','Ara':'Cartilaginous fishes','Sca2':'Cartilaginous fishes','Rty':'Cartilaginous fishes'}
spn={'Dre':'Zebrafish','Ggal':'Chicken','Xtr':'Xenopus','Oan':'Platypus','Aca':'Green anole','Loc':'Spotted gar','Pma':'Lamprey','Rno':'Rat','Mmu':'Mouse','Hsa':'Human','Mdo':'Opossum','Cpu':'Ruff','Apl':'Mallard','Nme':'Guineafowl','Sca':'Ostrich','Cpi':'Painted turtle','Cmy':'Green turtle','Ppi':'Madagascar gecko','Ema':'Leopard gecko',
'Atr':'Tailed frog','Hri':'Reed frog','Pwa':'Iberian newt','Lch':'Coelacanth','Aru':'Sterlet','Pse':'Bichir','Bbr':'Elephantfish','Asa':'Shad','Aan':'Eel','Eel':'Electric eel','Cmi':'Elephant shark','Ara':'Thorny skate','Sca2':'Catshark','Rty':'Whale shark'}
cc={'Mammals':'#a3372b','Birds':'#3d5f8f','Turtles':'#6a8f3d','Squamates':'#1f7a45','Amphibians':'#7a5a12','Coelacanth':'#6a3d8f','Ray-finned fishes':'#2f8fb0','Cartilaginous fishes':'#555555'}
t=Phylo.read('/home/claude/g7/phylo2/albA.treefile','newick')
og=[x for x in t.get_terminals() if 'SAMD9' in x.name]; t.root_with_outgroup(*og); t.ladderize()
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
    tag=x.name.split('_')[0]; colmap[lab(x)]=('#000000' if 'SAMD9' in x.name else ('#d4002a' if 'SLFNL1' in x.name else cc.get(clade.get(tag,''),'#000')))
fig=plt.figure(figsize=(6.0,10.5))
ax=fig.add_axes([0.01,0.03,0.95,0.95])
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
ax.set_axis_off(); 
yl=ax.get_ylim(); ybar=max(yl)-0.2
ax.plot([0.3,0.8],[ybar,ybar],color='black',lw=1)
ax.text(0.55,ybar-0.5,'0.5 substitutions/site',ha='center',fontsize=6.5)
ax.plot(1.2,ybar,'o',ms=2.8,color='black'); ax.text(1.27,ybar,'UFBoot ≥ 95',va='center',fontsize=6.5)
fig.savefig('/home/claude/g7/v6/fig/FigS1.png',dpi=300)
