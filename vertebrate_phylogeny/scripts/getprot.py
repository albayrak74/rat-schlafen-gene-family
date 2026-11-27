import requests,sys,os,json
sp={'Rno':10116,'Mmu':10090,'Hsa':9606,'Mdo':13616,'Oan':9258,'Aca':28377,'Ggal':9031,'Cpu':198806,'Cpi':8478,'Xtr':8364,'Lch':7897,'Dre':7955,'Loc':7918,'Cmi':7868,'Pma':7757}
out={}
for tag,tx in sp.items():
    r=requests.get(f'https://api.ncbi.nlm.nih.gov/datasets/v2/genome/taxon/{tx}/dataset_report',params={'filters.reference_only':'true','filters.assembly_source':'refseq','filters.has_annotation':'true','page_size':5}).json()
    reps=r.get('reports',[])
    reps=[x for x in reps if x['accession'].startswith('GCF')]
    if not reps: print(tag,'none'); continue
    a=reps[0]; acc=a['accession']; name=a['assembly_info']['assembly_name']
    out[tag]=(acc,name,a['organism']['organism_name'])
    print(tag,acc,name,a['organism']['organism_name'])
json.dump(out,open('assemblies.json','w'),indent=1)
