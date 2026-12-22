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
import psutil
assert not j('RESOURCE_POLICY.json')['GUNC_new_runs']
assert not (D/'QUALITY_GUNC_SUMMARY.json').exists()
assert psutil.virtual_memory().available>0.15*psutil.virtual_memory().total+6*1024**3
F=M/'manifests'
files=[str(D/f'gunc_batches/batch_{i:05d}/native_output/GUNC.progenomes_2.1.maxCSS_level.tsv') for i in range(1,19)]
assert all(P(p).is_file() for p in files)
c.read_csv(files,delimiter='\t',header=True,all_varchar=True,quotechar='').create_view('gs')
e("""create temp table combined as select q.*,g.genome,try_cast(g.clade_separation_score as double) clade_separation_score,g."pass.GUNC",
 coalesce(try_cast(g.clade_separation_score as double)>.45 and lower(g."pass.GUNC")='false',false) GUNC_sensitivity_flag,
 coalesce(isfinite(try_cast(g.clade_separation_score as double)) and lower(g."pass.GUNC") in ('true','false'),false) GUNC_evaluable,
 false exclude_GUNC,quality_70_5 retained_for_taxonomy_ANI,
 completeness-5*contamination+0.5*log10(n50) representative_quality_score
 from q left join gs g on g.genome=q.genome_id""")
r=e("""select count(*),count(distinct mag_key),count(genome),sum(GUNC_evaluable::int),sum(GUNC_sensitivity_flag::int),sum(quality_70_5::int),sum(quality_90_5::int),count(*) filter(where genome is not null and not quality_70_5) from combined""").fetchone()
print('merged',r,flush=True)
assert r[:3]==(216744,216744,90000) and r[4:]==(3909,162597,96886,0) and e('select count(*) from gs').fetchone()[0]==90000
for name,fn in [('mem','cluster_membership'),('pairs','redundant_pairs'),('same','identical_fasta_files')]:
 e(f"create temp table {name} as select * from read_csv('{F}/{fn}.tsv', delim='\\t',header=true,quote='',all_varchar=true)")
assert e("select count(*),count(distinct a.genome_id) from q a join mem m using(genome_id) where m.final_representative_id=a.genome_id").fetchone()==(216744,216744)
e("""create temp table evidence as with eligible as (select * from q where quality_70_5),
edges as (select a.mag_key i,b.mag_key j,ani::double ani,af_ref::double af_ref,af_query::double af_query from pairs join eligible a on a.genome_id=genome_a join eligible b on b.genome_id=genome_b),
ident as (select min(mag_key) i,max(mag_key) j from same join eligible using(genome_id) group by sha256 having count(*)>1)
select least(i,j) x,greatest(i,j) y,true as skani,false as identical from edges where ani>=95 and least(af_ref,af_query)>=30
union all select i,j,false,true from ident""")
assert e('select max(n) from (select count(*) n from same join q using(genome_id) where quality_70_5 group by sha256)').fetchone()[0]==2
e('create temp table links as select x,y,bool_or(skani) skani,bool_or(identical) identical from evidence group by 1,2')
v=e('select count(*),sum(skani::int),sum(identical::int),count(*) filter(where identical and not skani) from links').fetchone()
print('pairs',v,flush=True);assert v[1:3]==(50931,6793)
(D/'ANI95').mkdir(exist_ok=True)
for t,p in [('links','ANI95/MAGdb_observed_links.parquet'),('combined','environment_quality_GUNC.parquet')]:
 e(f"copy {t} to '{D}/{p}' (format parquet,compression zstd)")
e(f"""copy (select * from combined where quality_70_5) to '{D}/MAGs_for_taxonomy_ANI.tsv' (header,delimiter '\\t')""")
save(D/'QUALITY_GUNC_SUMMARY.json',{**j(D/'QUALITY_INPUT_COUNTS.json'),'utc':now(),'GUNC_batches':18,'GUNC_score_rows':90000,'GUNC_scored_MAGs':r[3],'GUNC_unscored_quality_MAGs':72597,'GUNC_excluded_MAGs':0,'GUNC_sensitivity_flagged':3909,'GUNC_inputs':files,'retained_MAGs_for_taxonomy_ANI':162597,'retained_sensitivity_90_5_MAGs':96886,'GUNC_exclusion_rule':'none for main or 90/5. CSS>0.45 and pass.GUNC=false for sensitivity within scored only. Missing status unknown.','matched_release_representatives':216744,'release':str(M),'skani_bilateral_AF30_ANI95_pairs':v[1],'identical_pairs':v[2],'additional_identical_pairs':v[3],'observed_unique_pairs':v[0],'full_pairwise_comparison':False,'source_files':[str(F/f) for f in ['cluster_membership.tsv','redundant_pairs.tsv','identical_fasta_files.tsv','dereplication_summary.json','redundancy_summary.txt']]})
