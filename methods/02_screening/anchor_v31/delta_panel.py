from base import *
seq=dict(fasta(H/'EVIDENCE_UNIQUE.faa'));raw={r['record']:seq.get(r['sha256'],'')for r in rows(D/'reference_evidence.tsv')};raw.update(dict(fasta(V2/'challenge.faa')))
g0=R.parent/'CA_MAG_Alpha_Beta_Gamma_Eta_20261124/models/alpha_eta';G0=g0/'fits/homology70/final/model'

from Bio import Align
from Bio.Align import substitution_matrices
import shutil
a=Align.PairwiseAligner(mode='local',substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-11,extend_gap_score=-1)
wd=J/'classify/delta_panel';wd.mkdir(exist_ok=True)
assert not (wd/'references.tsv').exists()
rr={r['Entry']:r for r in rows(J/'public_refs/delta.tsv')}
aa={k:r['Sequence']for k,r in rr.items()};aa['TWCA1']=raw['TWCA1']
sample={sha(s)for k,s in fasta(J/'classify/delta/regions.faa')}
ini=''.join('>'+k+'\n'+s+'\n'for k,s in aa.items())
res=subprocess.run(['hmmsearch','--cpu','1','--noali','--cut_ga','--domtblout','/dev/stdout','-o','/dev/null',str(H/'models/pfam_PF10563.hmm'),'-'],input=ini,text=True,capture_output=True,check=True)
(wd/'PF10563.domtbl').write_text(res.stdout)
regions={x[0]:(int(x[19]),int(x[20]))for l in res.stdout.splitlines()if l and not l.startswith('#') and(x:=l.split())and(int(x[16])-int(x[15])+1)/int(x[5])>=.8}
ref=raw['TWCA1'][13:215];assert regions['TWCA1']==(14,215)
sel={};recs=[];seensp=set()
for k in ['TWCA1']+sorted(set(regions)-{'TWCA1'}):
 i,j=regions[k];s=aa[k][i-1:j];sp=rr.get(k,{}).get('Organism','TWCA1').split(' (')[0]
 if sha(s)in sample or s in sel.values()or sp in seensp:continue
 al=a.align(ref,s)[0];z=al.counts();ident=z.identities/al.shape[1];cov=(z.identities+z.mismatches)/min(len(ref),len(s))
 if cov<.7:continue
 group='near_TWCA'if ident>=.50 and cov>=.80 else 'other_delta'
 sel['U'+k]=s;seensp.add(sp)
 recs.append(dict(leaf='U'+k,parent=k,record=k,clade=group,domain_start=i,domain_end=j,domain_sha=sha(s),id_TWCA=ident,cov_short=cov,activity='measured' if k=='TWCA1'else 'not inferred',taxon=sp))
tab(wd/'references.tsv',recs)
(wd/'panel.faa').write_text(''.join(f'>{k}\n{s}\n'for k,s in sel.items()))
shutil.copyfile(J/'classify/delta/regions.faa',wd/'regions.faa')
put(wd/'withdraw.json',['TWCA1'])
print('delta',collections.Counter(r['clade']for r in recs))

