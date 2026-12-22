from pathlib import Path as P
import os,json,hashlib,subprocess
O=P.cwd(); M=P('__CA_CATALOGUE__'); D=O/'s2_mags'
def rd(p):return P(p).read_text(encoding='utf-8-sig')
def j(p):return json.loads(rd(p))
def ls(p):print(str(p),[f.name for f in P(p).iterdir()][:55])
import datetime,shutil
now=lambda:datetime.datetime.now(datetime.timezone.utc).isoformat()
def save(p,s):
 p=P(p);tmp=p.with_name(p.name+'.checkm2_new')
 tmp.write_text(s if isinstance(s,str) else json.dumps(s,ensure_ascii=False,indent=2)+'\n',encoding='utf8');os.replace(tmp,p)
 assert rd(p)==s if isinstance(s,str) else j(p)==s
def add(p,s):save(p,rd(p).rstrip()+'\n\n'+s.strip()+'\n')
import sys
sys.path.insert(0,'__CA_REFERENCES__/CA8_PUBLIC_THRESHOLD_AUDIT_20261206/dependencies')
import duckdb
duckdb.default_connection().execute('SET threads=1')
c=duckdb.connect(config={'threads':8,'memory_limit':'5GiB'})
e=c.execute
e("create view q as select * from 's2_mags/environment_quality_input.parquet'")
import csv,psutil,collections
assert j(D/'STEP2_GATE.json')['pass']
s=O/'s3_families';g=D/'targeted_taxonomy'
hist=j(s/'INPUT_PROGRESS.json')
assert hist['finished_batches']==hist['planned_batches']
counts=collections.Counter()
cohorts=collections.defaultdict(set);tags=collections.defaultdict(set);projects={};tax={}
controls=collections.Counter()
for k in range(1,hist['planned_batches']+1):
 folder=O/'tmp/s3_input_batches'/('batch_%05d'%k)
 data=j(folder/'DONE.json');assert data['batch']==folder.name and data['counts']['windows']==6*data['counts']['retained_anchor_sets']
 counts.update(data['counts'])
 with open(folder/'centers.tsv') as f:
  n=0
  for row in csv.DictReader(f,delimiter='\t'):
   assert row['is_anchor'] in ('0','1')
   m=row['mag_key'];u=(row['matched_anchor_locus_id'],m)
   controls[u]+=1-int(row['is_anchor'])
   if row['is_anchor']=='0':continue
   n+=1
   assert row['genus']==tax.setdefault(m,row['genus'])
   assert row['study_id']==projects.setdefault(m,row['study_id'])
   for cohort in ['main70_5','sensitivity90_5']:
    if int(row[cohort])==1:cohorts[m].add(cohort)
   tags[m].add(row['analysis_layer'])
  assert n==data['counts']['retained_anchor_sets']
assert set(controls.values())=={5} and len(controls)==counts['retained_anchor_sets']
metadata={m:(gs or '',p or '',path) for m,gs,p,path in e("select mag_key,genus,study_id,cache_path from 's2_mags/MAG_quality_taxonomy_species.parquet'").fetchall()}
assert all(metadata[m][:2]==(tax[m],projects[m]) for m in tags)
targets=sorted(m for m in tags if not tax[m] and projects[m])
assert len(targets)>0 and len({metadata[m][2] for m in targets})==len(targets)
assert all(not any(k in metadata[m][2] for k in ('\t','\n')) for m in targets)
strict={m for m in targets if 'strict_CA' in tags[m]}
planned={line.strip().split('\t')[1] for line in open(g/'with_study.batch.tsv')}
assert strict<=planned and len(planned)==4104
out=g/'matched_study.batch.tsv'
assert not out.exists()
save(out,''.join(metadata[m][2]+'\t'+m+'\n' for m in targets))
info={'utc':now(),'source':'tmp/s3_input_batches/batch_*/centers.tsv and DONE.json','batches':hist['planned_batches'],'input_counts':dict(counts),'unique_MAGs':len(tags),'MAGs_missing_genus':sum(not tax[m] for m in tags),'MAGs_missing_study':sum(not projects[m] for m in tags),'missing_genus_with_study':len(targets),'strict_missing_genus_with_study':len(strict),'negative_only_missing_genus_with_study':len(targets)-len(strict),'with_study_not_matched_strict':len(planned-strict),'main_strict_missing_with_study':sum('main70_5' in cohorts[m] for m in strict),'batch':str(out),'sha256':hashlib.sha256(out.read_bytes()).hexdigest(),'matching_stage_only':True,'GTDB_classification_complete':False}
save(g/'MATCHED_TARGETS.json',info)
print(info)
