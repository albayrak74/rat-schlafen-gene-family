import pandas as pd,subprocess,re,itertools
df=pd.read_pickle('all.pkl')
keep_sp={'Rattus norvegicus':'Rno','Mus musculus':'Mmu','Homo sapiens':'Hsa','Monodelphis domestica':'Mdo','Ornithorhynchus anatinus':'Oan',
'Calidris pugnax':'Cpu','Anas platyrhynchos':'Apl','Numida meleagris':'Nme','Struthio camelus':'Sca','Chrysemys picta bellii':'Cpi','Chelonia mydas':'Cmy',
'Anolis carolinensis':'Aca','Paroedura picta':'Ppi','Eublepharis macularius':'Ema','Ascaphus truei':'Atr','Hyperolius riggenbachi':'Hri','Microcaecilia unicolor':'Mun','Pleurodeles waltl':'Pwa',
'Latimeria chalumnae':'Lch','Lepisosteus oculatus':'Loc','Acipenser ruthenus':'Aru','Polypterus senegalus':'Pse','Brienomyrus brachyistius':'Bbr','Alosa sapidissima':'Asa','Anguilla anguilla':'Aan','Electrophorus electricus':'Eel',
'Callorhinchus milii':'Cmi','Amblyraja radiata':'Ara','Scyliorhinus canicula':'Sca2','Rhincodon typus':'Rty'}
d=df[df.sp.isin(keep_sp)&df.core.notna()&df.hasB3R].copy()
d['tag']=d.sp.map(keep_sp)
d['coreseq']=[s[c[0]-1:c[1]] for s,c in zip(d.seq,d.core)]
d['corelen']=d.coreseq.str.len()
d=d[d.corelen>=180]
# dedupe within species: blast identity >=97% over core -> keep longest full protein
keep=[]
for t,gr in d.groupby('tag'):
    gr=gr.sort_values('len',ascending=False)
    chosen=[]
    for _,r in gr.iterrows():
        dup=False
        for c in chosen:
            a,b=r.coreseq,c.coreseq
            open('/tmp/a.fa','w').write('>a\n'+a); open('/tmp/b.fa','w').write('>b\n'+b)
            o=subprocess.run(['blastp','-query','/tmp/a.fa','-subject','/tmp/b.fa','-outfmt','6 pident length','-max_hsps','1'],capture_output=True,text=True).stdout.split()
            if o and float(o[0])>=97 and int(o[1])>=0.9*min(len(a),len(b)): dup=True;break
        if not dup: chosen.append(r)
    keep+=chosen
k=pd.DataFrame(keep)
def lab(r):
    nm=r.get('sym') if isinstance(r.get('sym'),str) and not str(r.get('sym')).startswith('LOC') else re.sub(r'\[.*','',r.desc)
    nm=re.sub(r'(PREDICTED: |LOW QUALITY PROTEIN: |isoform \S+|, partial|protein |schlafen family member |schlafen-like protein 1|schlafen )','',nm,flags=re.I).strip().replace(' ','')
    if 'like protein 1' in r.desc.lower() or str(r.get('sym')).upper()=='SLFNL1': nm='SLFNL1'
    nm=nm or 'SLFN'
    nm=re.sub(r'[^A-Za-z0-9-]','',nm)
    return f"{r.tag}_{nm}_{r.prot.split('.')[0][-6:]}"
k['label']=k.apply(lab,axis=1)
k['type']=k.apply(lambda r:'SLFNL1' if 'SLFNL1' in r.label else ('long' if r.hasG else 'short'),axis=1)
print(k.groupby(['tag','type']).size().unstack(fill_value=0).to_string())
k.to_pickle('tree_set.pkl')
open('core_ingroup.fa','w').write(''.join(f'>{l}\n{s}\n' for l,s in zip(k.label,k.coreseq)))
print(len(k))
