from base import *
from collections import Counter
p=B/'context';t=p/'r226_delta';a=p/'analysis_input';c=db(6);e=c.execute
assert (a/'COVERAGE.json').exists()
assert not(a/'VERIFIED.json').exists()
# Independently re-derive direct native ranks using the raw domain TSVs and the actual batch list.
batch={l.split('\t')[1]:l.split('\t')[0]for l in (t/'with_study.batch.tsv').read_text().splitlines()}
orig={i[0]:i[1:]for i in e(f"select mag_key,cache_path,genus,phylum,study_id from '{W}/MAG_quality_taxonomy_species.parquet'").fetchall()}
direct={}
for f in (t/'classify/classify').glob('gtdbtk.*.summary.tsv'):
 for row in rows(f):
  k=row['user_genome'];assert k in batch and k not in direct
  direct[k]=tuple(next((j.strip() for j in row['classification'].split(';') if re.fullmatch(u+r'__\S.*',j.strip())),None)for u in ['g','p'])
assert len(batch)==1055 and all(orig[k][0]==v and orig[k][1] is None and orig[k][3]for k,v in batch.items())
assert not set(batch).intersection(l.split('\t')[1]for l in (W.parent/'matched_study.batch.tsv').read_text().splitlines())
assert set(batch)-set(direct)==set(json.load(open(t/'COMPLETE.json'))['missing'])
seen=set();wanted={}
for k,gen,phy,study in e(f"select distinct mag_key,genus,phylum,study_id from '{a}/matched_center_windows.parquet'").fetchall():
 assert k not in seen;seen.add(k)
 actual=direct.get(k,orig[k][1:3]);assert actual==(gen,phy)and study==orig[k][3],(k,actual,gen,phy)
 wanted[k]=(*actual,study)
assert set(batch)<=seen
fixed=[]
for st,f,g,key,fields in [
 ('S2',p/'s2_mags/sample.parquet',B/'deliverables/final_anchor_table_r226.tsv','locus_id','genus,phylum,study_id'),
 ('S3',p/'s3_families/qa_sample/windows.parquet',a/'matched_center_windows.parquet','window_id','genus,phylum,study_id')]:
 sample=e(f"select {key},mag_key from '{f}'").fetchall()
 fmt=f"read_csv('{g}',header=true,delim='\t',all_varchar=true)"if st=='S2'else f"read_parquet('{g}')"
 actual={r[0]:r[1:]for r in e(f"select {key},{fields} from {fmt}").fetchall()}
 n=0
 for id,k in sample:
  if k in batch:
   assert actual[id]==wanted[k];n+=1
 fixed.append(dict(source=st,file=str(f),sha=hashlib.sha256(f.read_bytes()).hexdigest(),of=len(sample),delta=n))
for f in ['deliverables/final_anchor_table_r226.tsv','deliverables/strict_deconflicted.tsv','deliverables/beta_discordant.tsv']:
 z=e(f"select count(*),count(distinct (shard,query_id)),count(distinct mag_key),count(distinct aa_sha256) from read_csv('{f}',header=true,delim='\t',all_varchar=true)").fetchone()
 assert z[0]==z[1]=={'deliverables/final_anchor_table_r226.tsv':100332,'deliverables/strict_deconflicted.tsv':100309,'deliverables/beta_discordant.tsv':23}[f]
 print(f,z)
e(f"""create view ref as select shard,query_id,family,fold,literature_class,complex_role from '{D}/anchors_v2.parquet'""")
e("""create view overview as select a.shard,a.query_id,a.mag_key,a.aa_sha256,a.contig,a.cds_from,a.cds_to,a.strand,a.partial,a.aa_len,
 case when a.additional_search then 'COG0663+cd00710'else a.model end as model,a.lane,
 case when a.lane='gamma'then 'gamma_CA_like'else b.family end as family,
 case when a.lane='gamma'then 'left_handed_beta_helix_inferred'else b.fold end as fold,
 case when a.lane='gamma'then 'gamma'else b.literature_class end as literature_class,a.activity_evidence,b.complex_role,
 a.v1_tier,a.v1_strict,a.prior_call,a.v2_core,a.v2_inclusive,a.v2_extended,a.additional_search,
 a.old_status,a.new_status,a.result,a.final_layer,a.strict_context,coalesce(v.strict_deconflicted,false)strict_deconflicted,
 a.hydrolase_control,a.extra_support,v.member_call,v.block_n,v.gamma_multiblock,
 coalesce(a.genus,h.new_genus)genus,coalesce(a.phylum,h.new_phylum)phylum,a.study_id,a.r70,a.r90,a.full_window,
 case when not coalesce(a.quality_70_5,false) then 'out_of_scope' when not coalesce(a.GUNC_evaluable,false)then 'unknown'when a.GUNC_sensitivity_flag then 'flagged' else 'tested_not_flagged'end GUNC_status,
 a.quality_70_5,a.quality_90_5,
 coalesce(w.matched_v1,false) matched_v1,coalesce(w.v2_adjustable,false)usable_v2,coalesce(w.matched_v3,false)matched_v3,w.same_control_set,
 m.resolved as usable_v3,m.restored
 from 'deliverables/anchors_v3.parquet'a left join ref b using(shard,query_id)
 left join 'deliverables/site_review.parquet'v using(shard,query_id)
 left join 'deliverables/window_changes.parquet'w using(shard,query_id)
 left join 'deliverables/matched_site_review.parquet'm using(shard,query_id)
 left join read_csv('deliverables/taxonomy_delta.tsv',header=true,delim='\t',all_varchar=true)h on a.mag_key=h.mag_key""")
dump(c,'select * from overview order by shard,query_id','deliverables/site_comparison_all.parquet')
s=e("""select count(*),count(distinct(shard,query_id)),countif(v1_strict),countif(v2_core),countif(strict_context),countif(strict_deconflicted),countif(matched_v3),countif(strict_context and family is null) from 'deliverables/site_comparison_all.parquet'""").fetchone()
assert s==(1589102,1589102,99094,49417,100332,100309,21772,0),s
dump(c,"""select * from 'deliverables/site_comparison_all.parquet' where v1_strict or v2_core or strict_context or extra_support or hydrolase_control or v2_inclusive order by shard,query_id""",'deliverables/site_comparison_lite.parquet')
dump(c,"""select lane,count(*)n,countif(v1_strict)v1,countif(v2_core)v2,countif(strict_context)v3,countif(strict_deconflicted)deconflicted,countif(usable_v3 and r70)usable70,countif(usable_v3 and r90)usable90 from 'deliverables/site_comparison_lite.parquet'group by all order by 1""",'deliverables/site_review_totals.tsv')
put(a/'VERIFIED.json',dict(utc=now(),checks='native R226 independent parsing, exact input IDs and study link; existing frozen samples S2/S3; full site key counts',population_MAGs=len(seen),delta=len(batch),frozen=fixed,outputs=s,differences=0,passed=True))
print(s,fixed)

