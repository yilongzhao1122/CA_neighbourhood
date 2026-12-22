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
import csv
a=j(D/'QA.json')
assert not a['pass'] and a['differences']==len(a['errors'])==654
assert all(t['check']=='taxonomy_for_analysis' and t['expected']=='' and t['observed']=='None' for t in a['errors'])
ids={t['id'] for t in a['errors']};assert len(ids)==654
source={}
with open(O.parent/'01_anchor_registry/full_release_ORF_source_registry_v1/MAG_ORF_source_registry.tsv') as f:
 for row in csv.DictReader(f,delimiter='\t'):
  if row['mag_key'] in ids:source[row['genome_id']]=row['mag_key']
assert len(source)==654 and set(source.values())==ids
catalog={}
with open(M/'manifests/catalog.tsv') as f:
 for line in f:
  if not catalog and line.startswith('fasta_path\t'):
   head=line.rstrip('\n').split('\t');ix=head.index('genome_id');tx=head.index('taxonomy_gtdb');continue
  vals=line.rstrip('\n').split('\t')
  if vals[ix] in source:
   assert len(vals)==len(head) and vals[tx]==''
   catalog[source[vals[ix]]]=vals[tx] or None
observed={key:t for key,t,g,p in e("""select distinct s.mag_key,s.taxonomy_for_analysis,s.genus,s.phylum from 's2_mags/MAG_quality_taxonomy_species.parquet' s semi join 's2_mags/qa_sample/windows.parquet' using(mag_key)""").fetchall() if key in ids and g is None and p is None and t is None}
assert set(catalog)==ids==set(observed)
rem=[{'id':k,'expected':catalog[k],'observed':observed[k]} for k in sorted(ids) if catalog[k]!=observed[k]]
assert not rem
raw=D/'qa_sample/initial_empty_string_discrepancies.json'
assert not raw.exists()
shutil.copy2(D/'QA.json',raw)
fix=O/'scripts/qa_s2_independent.py'
shutil.copy2(fix,D/'qa_sample/qa_s2_independent_at_first_comparison.py')
new=rd(fix).replace("other['taxonomy_for_analysis'],tax,mag)","other['taxonomy_for_analysis'],tax or None,mag)")
assert new!=rd(fix);compile(new,str(fix),'exec');save(fix,new)
a['missing_value_correction']={'utc':now(),'initial_discrepancies':654,'original':str(raw),'method':'Same sampled MAG IDs, exact catalog blank independently parsed via raw tab columns and compared as null to Parquet taxonomy with missing genus and phylum. No taxon reassignment or new sampling.','checked':len(ids),'remaining':len(rem),'script':str(O/'scripts/s2_check_missing_taxonomy.py')}
a.update(errors=rem,differences=len(rem),**{'pass':not rem})
save(D/'QA.json',a);print('QA same sample',a['sample_windows'],a['differences'])
add('WORKLOG.md',f"""## {now()}　S2原样本缺失值核查
首次抽查1911个窗口、1901个MAG，654项差异均为taxonomy_for_analysis的目录空串与Parquet空值，其他字段差异0。仅对这654个MAG重读原始注册表与catalog.tsv对应列，逐一核实空串且目标分类、门、属均为空。统一缺失语义后余差{len(rem)}。未重新抽样、未更改分类和科学数据。原始差异与原核查脚本保留于 s2_mags/qa_sample/，见 QA.json 的 missing_value_correction。""")
