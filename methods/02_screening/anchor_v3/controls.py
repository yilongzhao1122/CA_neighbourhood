from features import *
import gzip,itertools
from Bio import SeqIO
from collections import defaultdict
os.chdir('controls')
q=dict(fasta(B/'sources/public.faa'));a=list(rows(B/'sources/public.tsv'))
def register(v,file,keys,l,ep,study,scope):
 p=next(HY.glob(v+'*'))/'results'/file;data=dict(fasta(p))
 for k,acc in keys.items():
  assert k not in q
  q[k]=data[k];a.append(dict(id=k,parent=acc,family=l,endpoint=ep,study=study,region=scope,locator=str(p),sha=sha(q[k])))
register('v68','native_sequence_regions_for_assay.faa',{'HdAlphaCA1':'BDV04036.1'},'alpha','positive','10.1093/aob/mcad161','31-267 Fig7C')
register('v68','native_sequence_regions_for_assay.faa',{'HdBetaCA1':'BDX35467.1'},'beta','reported_one_mismatch','10.1093/aob/mcad161','one coding difference Fig7C')
register('v65','scoring_sequences.faa',{'PhyCA':'__CA_ACCESSION_002__','PaCA':'__CA_ACCESSION_003__','PlauCA':'__CA_ACCESSION_004__'},'alpha','positive','10.1111/febs.17346','parent of untreated mature core, after heat separate')
register('v77_beta','assayed_natural_scopes.faa',{'Co_betaCA':'Coccomyxa_3UCJ'},'beta','positive','PMC34898','natural chain')
register('v77_beta','assayed_natural_scopes.faa',{'At_betaCA1_Dreyer_native_core':'NP_186799.2'},'beta','positive_conditional','10.3390/biom10081125','114-347 reduced active, oxidation separate')
for k,acc in [('FjLCIB','__CA_ACCESSION_005__'),('CsLCIB','__CA_ACCESSION_006__'),('PtLCIB3','__CA_ACCESSION_007__'),('PtLCIB4','BAV00141.1'),('CrLCIB','CrLCIB'),('CrLCIC','CrLCIC')]:
 register('v45','published_insert_cores.faa',{k:acc},'theta_LCIB','reported_nd'if k.startswith(('Cr','Cs'))else'positive','10.1073/pnas.1616294113','insert core Fig 1 and S2')
register('v73','published_sequence_scopes.faa',{'Tp_diatom_mature_core':'JGI:264181'},'iota_LCIP63','published_low_activity','10.1093/plphys/kiag510','not a MICAH endpoint')
register('v39','verified_natural.faa',{'Ta_iCA115_candidate':'Ta_iCA115'},'iota_MICAH','unassigned','10.1128/AEM.01075-24','complex sample, paralog, unassigned')
assert len(q)==len(a)
assert all(r['sha']==sha(q[r['id']])for r in a)
if Path('FROZEN.json').exists():sys.exit('already locked')
tab('records.tsv',a);fas('all.faa',q)
ref={**dict(fasta(H/'EVIDENCE_UNIQUE.faa')),**{sha(s):s for fn in [V2/'challenge.faa',V2/'panel2.faa',V2/'measured/challenge.faa']for _,s in fasta(fn)}}
exp=A/'reference_exposure_audit_v2';seed=defaultdict(list);edges=[];reason=defaultdict(set)
names={r['id']:r for r in a}
for row in rows(exp/'Pfam_seed_fragment_members.tsv'):
 if row['model_accession_version'].split('.')[0] in ['PF00194','PF00484','PF20686','PF00132','PF18599','PF27546','PF10563','PF18484']:seed[row['source_file']].append(row)
def compare(k,h,t,kind):
 s=q[k]
 if s in t or t in s:
  reason[k].add(kind+'_containment');edges.append(dict(id=k,other=h,kind=kind+'_containment',pid=1.,cover=1.));return
 if len(s)<len(t):v=pair(t,s)
 else:v=pair(s,t)
 if v[0]>=.5 and v[1]>=.8:
  reason[k].add(kind+'_near');edges.append(dict(id=k,other=h,kind=kind+'_near',pid=v[0],cover=v[1]))
for k,s in q.items():
 for h,t in ref.items():compare(k,h,t,'legacy')
 for r in rows(D/'reference_evidence.tsv'):
  if r['parent'].split('.')[0]==names[k]['parent'].split('.')[0] or r['study'].lower().replace('https://doi.org/','')==names[k]['study'].lower():reason[k].add('prior_parent_or_source')
for k,h in itertools.combinations(q,2):
 if names[k]['study']==names[h]['study']:edges.append(dict(id=k,other=h,kind='shared_study',pid='',cover=''))
 compare(k,h,q[h],'new')
target={'alpha':'PF00194','beta':'PF00484','gamma':'PF00132','theta_LCIB':'PF18599','iota_MICAH':'PF27546'}
for fn,rr in seed.items():
 with gzip.open(fn,'rt')as fh:seqs={sha(str(x.seq).replace('.','').replace('-','').upper()):str(x.seq).replace('.','').replace('-','').upper()for x in SeqIO.parse(fh,'stockholm')}
 for r in rr:
  t=seqs[r['seed_fragment_sha256']]
  for k,s in q.items():
   if r['parent_accession_version'].split('.')[0]==names[k]['parent'].split('.')[0] or t in s or s in t:reason[k].add('target_seed')
   elif r['model_accession_version'].split('.')[0]==target.get(names[k]['family']):compare(k,r['seed_member_id'],t,'target_seed')
for h,t in fasta(HY/'v37_complete_controlled_hmm/inputs/seed_sequences.faa'):
 for k,s in q.items():
  if s in t or t in s:reason[k].add('v37_training')
bysha={sha(v):k for k,v in q.items()}
for fn,col in [(A/'project_HMM_training_members_v2/project_HMM_training_member_registry.tsv','training_sequence_sha256'),(exp/'reference_exposure_master.tsv','sequence_sha256')]:
 for r in rows(fn):
  if r[col]in bysha:reason[bysha[r[col]]].add('prior_project')
components={k:{k}for k in q}
for r in edges:
 if r['other']in q:
  x=components[r['id']]|components[r['other']]
  for j in x:components[j]=x
for k in ['PtLCIB3','PtLCIB4','FjLCIB','CsLCIB','CrLCIB','CrLCIC','Tp_diatom_mature_core','Ta_iCA115_candidate']:reason[k].add('prior_study')
for r in a:
 k=r['id'];gr=components[k];why=sorted({j for m in gr for j in reason[m]if not j.startswith('new_')})
 r.update(component=min(gr),exposure='|'.join(why),local_flags='|'.join(sorted(reason[k])),split=('external_rule_only_CDD_unknown'if r['family']=='gamma' else 'external_profile_challenge')if not why else 'exposed_challenge')
tab('exposure.tsv',a);tab('edges.tsv',edges)
fas('new.faa',{k:s for k,s in q.items()if sha(s)not in ref})
lock={n:hashlib.sha256(Path(n).read_bytes()).hexdigest()for n in ['../METHOD_LOCK_CN.md','../code/features.py','../code/panel.py','all.faa','exposure.tsv','new.faa','../gamma/roles_WT.tsv','../beta/roles.tsv']}
put('FROZEN.json',dict(utc=now(),checksums=lock,rows=len(a),unique_new=len(dict(fasta('new.faa')))))
print([(r['id'],r['split'][:3],r['exposure'][:32])for r in a])
