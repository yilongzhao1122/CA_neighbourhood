from base import *
import fcntl
lock=open(Y/'history.lock','a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
assert not (Y/'DONE.json').exists()
c=db(8);e=c.execute
sha0=hashlib.sha256((A3/'strict_deconflicted.tsv').read_bytes()).hexdigest()
assert sha0=='__CA_SHA256_001__'
e(f"""create temp table ref as select * from {tsv(A3/'strict_deconflicted.tsv')}""")
for v,p in [('a',A3/'site_comparison_all.parquet'),('b',A3/'anchors_v3.parquet'),('m',C/'analysis_input/matched_center_windows.parquet'),('f',F/'neighbor_window_relations.parquet'),('bm',A3/'beta_members.parquet'),('jk',Z/'beta_loci.parquet'),('aa',D/'anchors_v2.parquet')]:e(f"create view {v} as select * from '{p}'")
assert e("select count(*),count(distinct(shard,query_id)),countif(strict_context),countif(strict_deconflicted),countif(hydrolase_control)from a").fetchone()==(1589102,1589102,100332,100309,4136)
assert e("select count(*),countif(bm.member_call is null),countif(bm.member_call='direct_veto') from b left join bm using(shard,query_id,aa_sha256,mag_key)where b.strict_context and b.lane='beta'").fetchone()==(81603,0,23)
e("""create table derived as select b.shard,b.query_id,b.mag_key,b.aa_sha256,b.contig,b.cds_from,b.cds_to,b.partial from b left join bm using(shard,query_id,mag_key,aa_sha256) where b.strict_context and not(b.lane='beta'and coalesce(bm.member_call='direct_veto',false))""")
for v in ['derived','(select * from a where strict_deconflicted)']:
 q=e(f"""select count(*),countif(t.query_id is null or r.query_id is null or r.mag_key<>t.mag_key or r.contig<>t.contig or r.cds_from::bigint<>t.cds_from or r.cds_to::bigint<>t.cds_to or r.aa_sha256<>t.aa_sha256 or t.partial<>'00'or r.partial<>'00')from ref r full join {v} t using(shard,query_id)""").fetchone()
 print(v,q);assert q==(100309,0)
assert e("select count(distinct aa_sha256),count(distinct mag_key),count(distinct locus_id)from ref").fetchone()==(73819,78074,100309)
e(f"""create table t as select a.*,jk.diagnostic_support,rob.query_id is not null gamma_robust,case when a.model='PF20686' and a.lane='beta' then 'CsoSCA'else a.lane end subclass from a left join jk using(shard,query_id) left join {tsv(Z/'gamma_core_robust.tsv')} rob using(shard,query_id,mag_key,aa_sha256) where a.strict_deconflicted""")
tot=e("select subclass,count(*),countif(r70 and full_window),countif(r70 and usable_v3),countif(r90 and usable_v3)from t group by all order by 1").fetchall()
print(tot)
assert {t[0]:t[1:]for t in tot}=={'alpha':(15293,3088,2710,2379),'beta':(79739,18143,15563,13885),'CsoSCA':(1841,439,373,315),'gamma':(3436,760,623,535)}
counts=e("select countif(diagnostic_support),countif(gamma_robust),countif(gamma_multiblock),countif(gamma_robust and gamma_multiblock)from t where usable_v3 and r70").fetchone()
print(counts);assert counts==(15312,120,105,101)
assert e("select count(*),count(distinct aa_sha256),count(distinct mag_key),countif(r70),countif(r90)from aa where decision='alpha_like_HHQ_not_eta'").fetchone()==(109,77,107,56,40)
assert e("""select count(*) from (select * from aa where decision='alpha_like_HHQ_not_eta') u join (select * from a where prior_call='alpha_like_HHQ_not_eta')x using(shard,query_id,mag_key,aa_sha256,contig,cds_from,cds_to)""").fetchone()[0]==109
e("""create table h as select m.*,t.shard,t.query_id,t.diagnostic_support,t.gamma_robust,t.gamma_multiblock,t.GUNC_status,t.aa_sha256 center_anchor_aa,t.strict_deconflicted,m.genus is not null and m.study_id is not null as resolved from m left join t on m.matched_anchor_locus_id='MAGdb_v1.0.0:'||t.query_id and m.mag_key=t.mag_key where t.strict_deconflicted or m.analysis_layer='hydrolase_negative'""")
w=e("select count(*),count(distinct window_id),countif(is_anchor and resolved and main70_5 and analysis_layer='strict_CA'),countif(is_anchor and resolved and sensitivity90_5 and analysis_layer='strict_CA'),countif(is_anchor and resolved and analysis_layer='hydrolase_negative' and main70_5)from h").fetchone()
print(w);assert w[0]==w[1] and w[2:]==(19269,17114,486)
assert not e("select count(*) from (select matched_anchor_locus_id from h group by 1 having count(*)<>6 or sum(is_anchor)<>1 or count(distinct center_locus_id)<>6 or count(distinct mag_key)<>1)").fetchone()[0]
assert e("select count(*)from m").fetchone()[0]==134016
assert not e("select count(*)from (select h.window_id from h left join f using(window_id) group by 1 having count(f.neighbor_locus_id)<>20 or count(distinct f.relative_ORF)<>20 or min(f.relative_ORF)<>-10 or max(f.relative_ORF)<>10 or countif(f.relative_ORF=0)>0)").fetchone()[0]
dump(c,"select *from h",'history/retained.parquet')
dump(c,"select *from m anti join h using(window_id)","history/removed.tsv")
dump(c,"select *from t","inputs/main.parquet")
dump(c,"select subclass,count(*) loci,count(distinct aa_sha256) aa,count(distinct mag_key) MAGs,countif(r70) rep70,countif(r70 and full_window) full70,countif(r70 and matched_v3) matched70,countif(r70 and usable_v3) eligible70,countif(r90) rep90,countif(r90 and full_window) full90,countif(r90 and matched_v3) matched90,countif(r90 and usable_v3) eligible90 from t group by all order by 1","history/main.tsv")
dump(c,"select lane,final_layer,count(*)loci,count(distinct aa_sha256) aa,countif(r70 and full_window)full70,countif(r90 and full_window)full90,countif(site_ok)position_ok,countif(site_conflict)pos_conflict,countif(exclude_background)in_exclude from b where final_layer in ('complex','special','extended_only','hydrolase_control') group by all order by 1","history/other.tsv")
stat=[]
for rec in json.load(open(C/'s4_enrichment/PRIMARY_THREE.json'))['results']:
 key=rec['key'];d=C/'s4_enrichment/exact/strata'/key
 n=rec['tested_families'];path=d/'exact.parquet'
 assert n==json.load(open(d/'DONE.json'))['tested_families']
 info=e(f"""select count(*),countif(x.MC_P<>y.P or x.MC_q<>y.q or x.anchor_positive<>y.anchor_positive or x.control_positive<>y.control_positive)from '{path}' x join '{rec['result_file']}' y using(family_id)""").fetchone()
 assert info==(n,0)
 for marker in (['CsoS2','BMC_shell','RbcL']if key.startswith('3a21')else ['CynS']if rec['config']['value']=='beta'else []):
  for method,source in [('MC',rec['result_file']),('exact',path)]:
   row=e(f"""select anchor_positive,control_positive,enrichment_rank,q from '{source}'where list_contains(string_split(accepted_family_tags,';'),?)order by enrichment_rank limit 1""",[marker]).fetchone()
   stat.append(dict(level=rec['config']['value'],marker=marker,method=method,families=n,anchors=rec['anchor_windows'],background=rec['control_windows'],anchor_positive=row[0],control_positive=row[1],rank=row[2],q=row[3]))
tab('history/original_markers.tsv',stat)
assert len(stat)==8 and stat[-2]['anchor_positive']==60 and stat[-2]['control_positive']==5 and stat[-2]['q']>.01 and stat[-1]['q']<.01
put(Y/'DONE.json',dict(utc=now(),source_sha256=sha0,main=100309,aa=73819,MAG=78074,unmatched_keys=0,previous_beta_removals=23,usable70=w[2],usable90=w[3],hydro70=w[4],historical_windows=w[0],strict_beta70=counts[0],gamma_stable70=counts[1],gamma_multi70=counts[2],gamma_joint70=counts[3],old_monte_carlo='failed, retained',validation='whole key checks and replay of locked counters; QA samples unchanged'))
print("OK",now())
