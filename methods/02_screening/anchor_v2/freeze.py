from base import *
from structure import ag,clean
import gzip,shutil
from Bio import SeqIO
from itertools import combinations
from collections import defaultdict,Counter
cold=A/'core_family_activity_curation_v1';cross=A/'curated_activity_evidence_v2';exp=A/'reference_exposure_audit_v2'
hyd=R.parent/'CA_Hydration_Pairs_20261128'
for name,src in [('assay_conditions.tsv',cold/'CA_activity_evidence.tsv'),('construct_crosswalk.tsv',cross/'CA_construct_sequence_crosswalk.tsv'),('exact_construct_activity.tsv',cross/'CA_exact_construct_activity_links.tsv'),('competing_functions.tsv',cold/'CA_nonCA_competitor_evidence.tsv')]:shutil.copyfile(src,name)
core={r['id']:r for r in rows(A/'core_reference_authority_v1/core_reference_authority_identity.tsv') if r['class']!='eta'}
fam={r['reference_id']:r for r in rows(cold/'CA_family_evidence.tsv') if r['CA_class_supported']!='eta'}
pr={x['record']:x for x in rows(P/'reference_tests.tsv')}; gg={x['key']:x for x in rows(G/'panel.tsv')};bt={x['key']:x for x in rows(T/'parent_roles.tsv')}
alias=dict(TWCA1='Q5U9J1',CDCA1='Q50EL4',All2909='Q8YT18',Pt43234='B7FR29',CcaA='Q54735',Cam='P40881',CamH='C3W4Q7',hCA2='P00918',CAref_PSCA='P17067',CAref_CcaA='Q54735',CAref_HnCsoSCA='O85042',HnCsoSCA='O85042',CAref_CyCsoSCA='CyCsoSCA',CAref_Cab='Q50565',CAref_CAS1='C1L335',CAref_CAS2='C1L336',test_Red='Q43060',gamma_apCA='A0A223E5F5')
alias['BP-1']='Q8DKB5'
alt={'A0A173LZ50':'Pt43233|PtLCIB3','B7FR29':'Pt43234|PtLCIB4','A0A173M023':'Pt32401|theta-CA3|LC111568','Q0ZAI6':'CrLCIB','Q75NZ1':'CrLCIC','P17067':'PSCA','Q50EL4':'CDCA1|3BOE|3BOB|3UK8','Q8YT18':'All2909','Q8DKB5':'CcmM BP-1','P40881':'Cam','Q54735':'CcaA','O85042':'HnCsoSCA|2FGY|9G4T'}
seq=dict(fasta(H/'EVIDENCE_UNIQUE.faa'));rec=[]
def ins(kind,key,parent,group,role,ref,study,aa,region='',endpoint='',locator=''):
 h=sha(aa);seq[h]=aa
 rec.append(dict(row_id=kind+'_'+key,record=key,panel=kind,parent=parent,aliases=alt.get(parent,''),reported_family=group,role=role,source=ref,study=study,region=region,endpoint=endpoint,locator=locator,sha256=h,length=len(aa)))
for z in rows(H/'EVIDENCE_INDEX.tsv'):
 k=z['record'];h=z['sha256'];assert sha(seq[h])==h
 p=z['panel'];r={'gamma':gg,'reference':pr,'beta':bt}.get(p,{}).get(k,{})
 parent=alias.get(k,z['parent_as_recorded'] or k)
 a=core.get(k,{})
 if k in core and core[k]['sequence_sha256']==h and parent==k:parent=core[k]['accession']
 study=r.get('study')or ('PMID'+r['PMID'] if r.get('PMID') else r.get('evidence')or a.get('publication',''))
 group=z['family_or_profile']
 if group=='previous':group=a.get('class','beta' if k.startswith(('CAref_','COS_','CS2_')) else 'unknown')
 ins(p,k,parent,group,z['role'],z['source'],study,seq[h],r.get('ref_segments',''),r.get('group','') if p=='gamma' else a.get('endpoint_and_scope',z['role']),r.get('note',r.get('notes',r.get('name',''))))
assert len(rec)==245 and len(seq)==215
new={'4C3T_1':('E8T502','alpha','10.1107/S1399004714016526','structure'),'2W2J_1':('P35219','alpha','PDB2W2J','CARP_structure'),'6SC4_1':('CA_D_SCGC_AAA259I09','gamma','10.3389/fmicb.2020.00742','structure'),'9QEZ_1':('XQT66452.1','gamma','10.1002/pro.70396','mutant_structure'),'3EYX_1':('P53615','beta','PDB3EYX','structure'),'6TJV_16':('Tlr0906','CupAB','PDB6TJV','complex_structure'),'38RH_1':('38RH_A','DabA','10.1073/pnas.2616712123','complex_structure')}
for k,s in fasta('new_panel.faa'):
 par,g,st,ep=new[k];ins('structural_holdout',k,par,g,'challenge','https://www.rcsb.org/structure/'+k[:4],st,s,'PDB entity '+k.split('_')[1],ep)
for k in ['GcACA3','AtACA2','CynT','Can','PtIota','Tp135','Ta112','HB8CA']:
 r=core[k];_,fp,key=r['sequence_source'].split(':',2);s=dict(fasta(hyd/fp))[key];assert sha(s)==r['sequence_sha256'],k
 ins('legacy_challenge',k,r['accession'],r['class'],'challenge',r['sequence_source'],r['publication'],s,'recorded segment',r['endpoint_and_scope'])
tab('reference_evidence.tsv',rec)
tab('parent_alias.tsv',[{k:r[k] for k in ('row_id','parent','record','aliases','sha256','region','study')}for r in rec])
# All potential training sources are checked before scoring.
seed=dict(fasta(hyd/'v37_complete_controlled_hmm/inputs/seed_sequences.faa'));assert all(sha(s)==k for k,s in seed.items())
members=defaultdict(set)
for r in rows(hyd/'v37_complete_controlled_hmm/inputs/effective_membership.tsv'):members[r['sha256']].add(r['profile_id'])
project=defaultdict(set)
for r in rows(A/'project_HMM_training_members_v2/project_HMM_training_member_registry.tsv'):
 if r['training_sequence_sha256']in seq:project[r['training_sequence_sha256']].add(r['model_name'])
pub=defaultdict(list);parents=defaultdict(set)
for r in rows(exp/'Pfam_seed_fragment_members.tsv'):
 sig=r['model_accession_version'].split('.')[0];pub[sig].append(r);parents[r['parent_accession_version'].split('.')[0]].add(sig)
models=[]
for r in rows(P/'profiles.tsv'):
 f=Path(r['path']);assert hashlib.sha256(f.read_bytes()).hexdigest()==r['sha256']
 models.append(dict(model=f.stem.replace('pfam_',''),**r))
for sig in ('PF10216','PF00916','PF01740'):
 f=O.parent/('00_inventory/missing_carbon_module_profiles_v1/'+sig+'.hmm')
 models.append(dict(model=sig,path=str(f),sha256=hashlib.sha256(f.read_bytes()).hexdigest(),flags='--cut_ga',header=' | '.join(x for x in f.read_text().splitlines() if x.split(' ')[0] in ['NAME','ACC','NSEQ','GA'])))
for nm in ('rps','rps_probe'):
 f=R/'reference'/(nm+'.json');models.append(dict(model=nm,path=str(f),sha256=hashlib.sha256(f.read_bytes()).hexdigest(),flags='COG/CDD gamma E<=0.01 both motifs; others diagnostic',header=f.read_text().replace('\n',' ')[:380]))
tab('model_registry.tsv',models)
hits=defaultdict(set);fragments=[];checked=set()
for sig,rr in pub.items():
 fp=Path(rr[0]['source_file']);assert hashlib.sha256(fp.read_bytes()).hexdigest()==rr[0]['source_sha256']
 with gzip.open(fp,'rt') as ff:frags={sha(str(x.seq).replace('.','').replace('-','').upper()):str(x.seq).replace('.','').replace('-','').upper() for x in SeqIO.parse(ff,'stockholm')}
 for row in rr:
  h=row['seed_fragment_sha256'];assert h in frags,(sig,h)
  s=frags[h]
  for key,t in seq.items():
   if s in t or t in s:
    hits[key].add(sig);fragments.append(dict(sha256=key,profile=sig,member=row['seed_member_id'],fragment_sha=h,relation='exact' if s==t else ('seed_in_query' if s in t else 'query_in_seed')))
 checked.add(sig)
tab('seed_overlap.tsv',fragments)
prior={r['sequence_sha256']:r for r in rows(exp/'reference_exposure_master.tsv')if r['sequence_sha256'] in seq}
# substring matches for archived model seeds as well as exact matches
legacy=defaultdict(set)
for h,s in seq.items():
 for key,t in seed.items():
  if s in t or t in s:legacy[h].update(members[key])
cog={sha(s) for k,s in fasta(S/'models/COG4337_native_members.faa')}
def combine(x):return '|'.join(sorted(x))
L={h:h for h in seq}
def get(x):
 while L[x]!=x:x=L[x]
 return x
def union(x,y):
 x,y=sorted([get(x),get(y)]);L[y]=x
for col in ('parent','study'):
 used={}
 for v in rec:
  k=v[col].lower().replace('https://doi.org/','')
  if k and k not in ['unknown','unavailable','na','none','not_reported_or_not_resolved']:
   union(used.setdefault(k,v['sha256']),v['sha256'])
edges=[]
for u,v in combinations(seq,2):
 a,b=clean(seq[u]),clean(seq[v])
 try:al=ag.align(a,b)[0]
 except IndexError:continue
 na,nb=al.aligned
 ca=(na[-1,-1]-na[0,0])/len(a);cb=(nb[-1,-1]-nb[0,0])/len(b)
 if max(ca,cb)<.80:continue
 pid=sum(sum(c==d for c,d in zip(a[i:j],b[l:h]))for (i,j),(l,h)in zip(na,nb))/al.length
 if pid>=.5:
  union(u,v);edges.append(dict(a=u,b=v,id_fraction=round(pid,5),cov_a=round(ca,5),cov_b=round(cb,5),both80=int(min(ca,cb)>=.80)))
tab('homolog_edges.tsv',edges)
dev={get(r['sha256'])for r in rec[:245]};tests=[];out=[]
for v in rec:
 h=v['sha256'];par=v['parent'].split('.')[0];pp=prior.get(h,{})
 seedset=hits[h]|parents[par];pro=legacy[h]|project[h];reasons=[]
 if get(h)in dev:reasons.append('development_component')
 if seedset:reasons.append('pfam_exposure')
 if pro or h in cog:reasons.append('legacy_or_project')
 if pp.get('baseline_exact_SHA_match','').lower()=='true' or pp.get('historical_41_benchmark_exact_SHA_match','').lower()=='true':reasons.append('prior_benchmark')
 if v['panel']=='legacy_challenge':reasons.append('previously_curated')
 target={'alpha':'PF00194','beta':'PF00484','DabA':'PF10070','CupAB':'PF10216','iota_MicA':'PF27546'}.get(v['reported_family'])
 if target not in checked:reasons.append('unresolved_target_seed')
 split='development' if v['role']!='challenge' else ('external_family_holdout' if not reasons else 'challenge_only')
 if v['role']=='challenge':tests.append((v['record'],seq[h]))
 out.append(dict(row_id=v['row_id'],sha256=h,parent=v['parent'],study=v['study'],component=get(h),Pfam_fragment=combine(hits[h]),Pfam_parent=combine(parents[par]),prior_master=pp.get('independence_status','not_listed'),COG4337_train=int(h in cog),project_exact=combine(project[h]),v37_exact=combine(members.get(h,set())),v37_containment=combine(legacy[h]),split=split,reasons=combine(reasons)))
tab('exposure_and_splits.tsv',out);Path('challenge.faa').write_text(''.join(f'>{k}\n{s}\n'for k,s in tests))
put('FROZEN.json',dict(utc=now(),rules_sha256=hashlib.sha256(Path('METHOD_LOCK_CN.md').read_bytes()).hexdigest(),references=len(rec),distinct=len(seq),dev_records=245,components=len(set(get(h)for h in seq)),splits=Counter(r['split']for r in out),training_new=0,calibration_new=0,pfam_seed=sorted(checked),v37_seed=len(seed),v37_profiles=len(set().union(*members.values())),files={n:hashlib.sha256(Path(n).read_bytes()).hexdigest()for n in ('reference_evidence.tsv','challenge.faa','exposure_and_splits.tsv','model_registry.tsv')}))
print([ (x['row_id'],x['split'],x['reasons'])for x in out[-15:]])

