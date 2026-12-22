from base import *
from structure import ag,clean
import gzip,itertools,shutil
from Bio import SeqIO
from collections import defaultdict
sub=B/'supplement';sub.mkdir(exist_ok=True);os.chdir(sub)
assert not Path('FROZEN.json').exists()
st={'1Y7W':'https://www.rcsb.org/structure/1Y7W','P54212':'https://www.uniprot.org/uniprotkb/P54212/entry','ACA53457.1':'https://pubmed.ncbi.nlm.nih.gov/18617510/','ACE95141.1':'https://pubmed.ncbi.nlm.nih.gov/21318259/','ALF62133.1':'https://pubmed.ncbi.nlm.nih.gov/28741386/','Q9VHJ5':'https://pmc.ncbi.nlm.nih.gov/articles/PMC2918522/','AY167113':'https://pmc.ncbi.nlm.nih.gov/articles/PMC13369971/'}
new=dict(fasta(B/'panel2.faa'));assert set(st)==set(new)
q=[dict(row_id=k,record=k,parent=('AAO17574.1'if k=='AY167113'else k),reported_family=('beta' if k in ['Q9VHJ5','AY167113']else 'alpha'),endpoint='published_family_parent_not_construct',role='challenge',study=st[k],sha256=sha(s),length=len(s))for k,s in new.items()]
tab('reference_evidence.tsv',q)
old={**dict(fasta(H/'EVIDENCE_UNIQUE.faa')),**{sha(s):s for _,s in fasta(B/'challenge.faa')}}
exp=A/'reference_exposure_audit_v2'
seed=defaultdict(list)
for row in rows(exp/'Pfam_seed_fragment_members.tsv'):
 if row['model_accession_version'].split('.')[0]in ['PF00194','PF00484']:seed[row['source_file']].append(row)
seen=defaultdict(set);edge=[]
def similar(k,s,h,t,typ):
 if s in t or t in s:seen[k].add(typ+'_contained');return
 try:a=ag.align(clean(s),clean(t))[0]
 except IndexError:return
 n,m=a.aligned;ca=(n[-1,-1]-n[0,0])/len(s);cb=(m[-1,-1]-m[0,0])/len(t)
 if max(ca,cb)<.8:return
 pid=sum(sum(c==d for c,d in zip(s[i:j],t[l:b])) for (i,j),(l,b) in zip(n,m))/a.length
 if pid>=.5:
  edge.append(dict(query=k,other=h,kind=typ,identity=pid,coverage=ca,other_coverage=cb))
  if typ!='target_seed_near_only':seen[k].add(typ)
for fn,rr in seed.items():
 with gzip.open(fn,'rt') as fh:seq={sha(str(x.seq).replace('.','').replace('-','').upper()):str(x.seq).replace('.','').replace('-','').upper()for x in SeqIO.parse(fh,'stockholm')}
 for row in rr:
  t=seq[row['seed_fragment_sha256']]
  for k,s in new.items():
   if row['parent_accession_version'].split('.')[0]==k.split('.')[0] or t in s or s in t:seen[k].add('target_seed')
   elif row['model_accession_version'].startswith('PF00484' if k in ('Q9VHJ5','AY167113')else 'PF00194'):similar(k,s,row['seed_member_id'],t,'target_seed_near_only')
for k,s in new.items():
 for h,t in old.items():similar(k,s,h,t,'near_existing')
for k,l in itertools.combinations(new,2):
 similar(k,new[k],l,new[l],'within_panel')
for h,s in fasta(R.parent/'CA_Hydration_Pairs_20261128/v37_complete_controlled_hmm/inputs/seed_sequences.faa'):
 for k,t in new.items():
  if s in t or t in s:seen[k].add('legacy_training')
for p,col in [(A/'project_HMM_training_members_v2/project_HMM_training_member_registry.tsv','training_sequence_sha256'),(exp/'reference_exposure_master.tsv','sequence_sha256')]:
 keys={sha(s):k for k,s in new.items()}
 for row in rows(p):
  if row[col]in keys:seen[keys[row[col]]].add('prior_project')
if edge:tab('edges.tsv',edge)
result=[]
for k in new:
 near=any(x['query']==k and x['kind']=='target_seed_near_only'for x in edge)
 if near:seen[k].add('target_seed_homology')
 result.append(dict(row_id=k,component=sha(new[k]),split='challenge_only' if seen[k] else 'external_family_holdout',reasons='|'.join(sorted(seen[k]))))
tab('exposure_and_splits.tsv',result)
for a,b in [('panel2.faa','challenge.faa'),('model_registry.tsv','model_registry.tsv'),('METHOD_LOCK_CN.md','METHOD_LOCK_CN.md')]:shutil.copyfile(B/a,b)
put('FROZEN.json',dict(utc=now(),selection='Literature or structural parent labels, no score selection, alpha/beta family only. Exact known seed exclusion plus near target Pfam seed exclusion. Not an independent assay.',rules_sha256=hashlib.sha256(Path('METHOD_LOCK_CN.md').read_bytes()).hexdigest(),files={n:hashlib.sha256(Path(n).read_bytes()).hexdigest() for n in ['challenge.faa','exposure_and_splits.tsv','model_registry.tsv','reference_evidence.tsv']}))
print(Path('exposure_and_splits.tsv').read_text())

