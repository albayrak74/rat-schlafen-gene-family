import pyhmmer,gzip,collections,csv,json
from pyhmmer.easel import SequenceFile,Alphabet
from pyhmmer.plan7 import HMMFile
ab=Alphabet.amino()
hmms=[h for h in HMMFile('/home/claude/g7/repo/slfn-repo/hmm/pfam_slfn.hmm')]
hm={h.name.decode() if isinstance(h.name,bytes) else h.name:h for h in hmms}
tags=json.load(open('assemblies.json')).keys()
rows=[]
for t in tags:
    with SequenceFile(f'prot/{t}.faa.gz',digital=True,alphabet=ab) as sf: seqs=sf.read_block()
    ln={ (s.name.decode() if isinstance(s.name,bytes) else s.name):len(s) for s in seqs}
    desc={ (s.name.decode() if isinstance(s.name,bytes) else s.name):(s.description.decode() if isinstance(s.description,bytes) else s.description) for s in seqs}
    for top in pyhmmer.hmmsearch([hm['B3R'],hm['SLFN_AlbA_2'],hm['SLFN_GTPase-like']],seqs,E=1e-3,domE=1e-3):
        q=top.query.name; q=q.decode() if isinstance(q,bytes) else q
        for hit in top:
            if not hit.included: continue
            n=hit.name.decode() if isinstance(hit.name,bytes) else hit.name
            for d in hit.domains.included:
                rows.append([t,n,q,d.env_from,d.env_to,d.i_evalue,ln[n],desc[n]])
with open('hits1.tsv','w') as f:
    w=csv.writer(f,delimiter='\t'); w.writerow(['sp','prot','dom','from','to','ievalue','len','desc']); w.writerows(rows)
print(len(rows))
