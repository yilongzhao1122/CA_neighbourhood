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

import csv,collections,gzip
g=D/'targeted_taxonomy'
a=g/'classify_resume_01'
s=O/'s3_families'
h=j('logs/s2_matched_gtdb_classify_resume_01.json')
assert h['state']=='finished' and h['exit_code']==0
assert j(a/'gtdbtk.json')['steps'][-1]['status']=='completed'
assert j(D/'STEP2_GATE.json')['pass'] and j(s/'STEP3_GATE.json')['pass']
i=j(g/'MATCHED_TARGETS.json')
assert hashlib.sha256(P(i['batch']).read_bytes()).hexdigest()==i['sha256']
want={r[1] for r in csv.reader(open(i['batch']),delimiter='\t')}
assert len(want)==3925
dest=g/'analysis_input_r226'
assert not (dest/'COVERAGE.json').exists()
dest.mkdir(exist_ok=True)
rows={};checks={}
for domain,n in [('ar53',26),('bac120',3899)]:
 f=a/'classify'/('gtdbtk.'+domain+'.summary.tsv')
 msa=g/'align_eligible/align'/('gtdbtk.'+domain+'.user_msa.fasta.gz')
 with gzip.open(msa,'rt') as fh:expected={l[1:].split()[0] for l in fh if l.startswith('>')}
 assert len(expected)==n
 with f.open() as fh:
  records=list(csv.DictReader(fh,delimiter='\t'))
 assert len(records)==n and {r['user_genome'] for r in records}==expected and not (expected&set(rows))
 for r in records:
  k=r['user_genome'];label=r['classification'].strip()
  ranks={p[:3]:p for p in map(str.strip,label.split(';')) if len(p)>3 and p[:3] in ['p__','g__']}
  rows[k]=[k,label,ranks.get('g__'),ranks.get('p__'),r['classification_method'],r['warnings']]
 checks[domain]=dict(path=str(f),sha256=hashlib.sha256(f.read_bytes()).hexdigest(),targets=n)
assert set(rows)==want
e("create temp table tax(mag_key varchar primary key, taxlabel varchar, gt_genus varchar,gt_phylum varchar, method varchar, warnings varchar)")
c.executemany("insert into tax values (?,?,?,?,?,?)",list(rows.values()))
e("copy tax to ? (format parquet)",[str(dest/'R226_targets.parquet')])
info=dict(utc=now(),source=checks,version='GTDB-Tk 2.6.1 r226 supplied proteins, skip ANI',targets=len(want),resolved_genus=sum(r[2]!=None for r in rows.values()),resolved_phylum=sum(r[3]!=None for r in rows.values()),tables={},cohorts={})
for f,key in [(D/'MAG_quality_taxonomy_species.parquet','mag_key'),(D/'S2_anchor_windows.parquet','locus_id'),(s/'matched_center_windows.parquet','window_id')]:
 out=dest/f.name
 e(f"create or replace temp view orig as select * from '{f}'")
 assert e("select count(distinct mag_key),count(nullif(genus,'')),count(nullif(phylum,'')) from orig join tax using(mag_key)").fetchone()==(3925,0,0)
 fields=['genus','phylum']
 sql=['if(t.mag_key is null,x.genus,t.gt_genus) as genus','if(t.mag_key is null,x.phylum,t.gt_phylum) as phylum']
 for k,v in [('taxonomy_source',"'GTDB-Tk_2.6.1_r226_protein_placement'"),('taxonomy_resolved_genus_phylum','t.gt_genus is not null and t.gt_phylum is not null'),('taxonomy_for_analysis','t.taxlabel')]:
  if k in c.table('orig').columns:
   fields.append(k);sql.append(f'if(t.mag_key is null,x.{k},{v}) as {k}')
 e("copy (select x.* replace ("+', '.join(sql)+") from orig x left join tax t using(mag_key)) to ? (format parquet,compression zstd)",[str(out)])
 e(f"create or replace temp view revised as select * from '{out}'")
 n,k=e(f"select count(*),count(distinct {key}) from revised").fetchone()
 assert n==k==e("select count(*) from orig").fetchone()[0]
 assert e(f"select count(*) from orig x join revised y using({key}) where x.mag_key!=y.mag_key or x.study_id is distinct from y.study_id or (nullif(x.genus,'') is not null and x.genus is distinct from y.genus) or (nullif(x.phylum,'') is not null and x.phylum is distinct from y.phylum)").fetchone()[0]==0
 info['tables'][f.name]=dict(original=str(f),path=str(out),key=key,rows=n,replace_only=fields)
assert e("select count(*) from (select matched_anchor_locus_id from revised group by 1 having count(*)<>6 or sum(is_anchor)<>1 or count(distinct mag_key)<>1 or count(distinct coalesce(genus,''))<>1 or count(distinct coalesce(study_id,''))<>1)").fetchone()[0]==0
for cohort in ['main70_5','sensitivity90_5']:
 for layer in ['strict_CA','hydrolase_negative']:
  stats={}
  for table in ['orig','revised']:
   result=e(f"""with a as(select *,nullif(trim(genus),'') is not null g,nullif(trim(study_id),'') is not null b from {table} where {cohort}=1 and is_anchor=1 and analysis_layer='{layer}')
    select count(*) as matched,count(*) filter (g and b) as usable,count(*) filter(not g and b) as missing_genus_with_study,count(*) filter(not b) as no_study,count(distinct mag_key) filter(g and b) as MAGs,count(distinct genus) filter(g and b) as genera,count(distinct phylum) filter(g and b) as phyla,count(distinct study_id) filter(g and b) as projects from a""")
   stats[table]=dict(zip([r[0] for r in result.description],result.fetchone()))
  info['cohorts'][cohort+'/'+layer]=stats
m=info['cohorts']['main70_5/strict_CA']
assert m['orig']['usable']==14038 and m['revised']['matched']==20384 and m['revised']['no_study']==1797
save(dest/'COVERAGE.json',info);print(json.dumps(info,ensure_ascii=False))
