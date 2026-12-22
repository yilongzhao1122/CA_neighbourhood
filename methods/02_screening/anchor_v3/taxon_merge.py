from base import *
import fcntl
root=B/'context';T=root/'r226_delta';out=root/'analysis_input';s3=root/'s3_families'
out.mkdir(exist_ok=True);lock=open(out/'lock','a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
assert not(out/'COVERAGE.json').exists()
assert all(json.load(open(T/(x+'_DONE.json')))['exit']==0 for x in ['identify','align','classify'])
rec=json.load(open(T/'COMPLETE.json'));assert rec['n_input']==1055
assert json.load(open(s3/'STEP3_GATE.json'))['pass']and (B/'beta/memberwise/DONE.json').exists()
meta={i['mag_key']:i for i in rows(T/'targets.tsv')}
assert len(meta)==1055
sources={};merged={}
def get(s,prefix):
 i=next((i.strip() for i in s.split(';')if i.strip().startswith(prefix)),None)
 return i if i and i!=prefix else ''
for domain in ['bac120','ar53']:
 f=T/'classify/classify'/('gtdbtk.'+domain+'.summary.tsv')
 if not f.exists():continue
 sources[domain]={'file':f,'sha256':hashlib.sha256(f.read_bytes()).hexdigest()}
 for r in rows(f):
  k=r['user_genome'];assert k in meta and k not in merged
  tax=r['classification']
  merged[k]=dict(tax=tax,domain=domain,new_genus=get(tax,'g__'),new_phylum=get(tax,'p__'),warnings=r.get('warnings',''),red_value=r.get('red_value',''))
assert len(merged)==rec['n_output']and set(rec['missing'])==set(meta)-set(merged)
tab('deliverables/taxonomy_delta.tsv',[{**{i:v for i,v in r.items()if i!='cache_path'},**merged.get(k,dict(tax='',domain='',new_genus='',new_phylum='',warnings='unplaced',red_value=''))}for k,r in meta.items()])
c=db(8);e=c.execute
e("create view tx as select * from read_csv('deliverables/taxonomy_delta.tsv',header=true,delim='\t',all_varchar=true)")
e(f"create view w as select * from '{s3}/matched_center_windows.parquet'")
e("""create view reviewed as select w.* replace(coalesce(w.genus,new_genus)as genus,coalesce(w.phylum,new_phylum)as phylum)from w left join tx using(mag_key)""")
assert e('select count(*)=count(distinct window_id)and count(*)=134016 from reviewed').fetchone()[0]
assert e('select count(*) from w join tx using(mag_key) where w.genus is not null or w.phylum is not null or w.study_id is distinct from tx.study_id').fetchone()[0]==0
assert e("select count(*)from(select matched_anchor_locus_id from reviewed group by 1 having count(*)<>6 or sum(is_anchor)<>1 or count(distinct genus)>1 or count(distinct study_id)>1)").fetchone()[0]==0
assert not e("select count(*) from reviewed where genus is not null and study_id is not null and phylum is null").fetchone()[0]
if not(out/'matched_center_windows.parquet').exists():dump(c,'select * from reviewed','context/analysis_input/matched_center_windows.parquet')
e("""create view a as select * from 'deliverables/anchors_v3.parquet'""")
e("""create temp table eligible as select a.shard,a.query_id,a.mag_key,a.aa_sha256,a.strict_context,a.extra_support,a.lane,a.result,
 coalesce(a.genus,tx.new_genus) as genus,coalesce(a.phylum,tx.new_phylum) as phylum,a.study_id,
 a.full_window,a.r70,a.r90,b.member_call,b.t10_status,b.t10_LWR,b.t14_status,b.t14_LWR,d.block_n,d.supporting_parents,d.supporting_blocks,
 a.strict_context and b.member_call is distinct from 'direct_veto'as strict_deconflicted,
 a.strict_context and a.lane='gamma' and d.block_n>=2 as gamma_multiblock,
 a.extra_support and b.member_call is distinct from 'direct_veto'as extension_no_veto,
 case when not coalesce(a.quality_70_5,false) then 'out_of_scope' when not coalesce(a.GUNC_evaluable,false) then 'unknown'when a.GUNC_sensitivity_flag then 'flagged'else 'tested_not_flagged'end GUNC_status
 from a left join tx using(mag_key) left join 'deliverables/beta_members.parquet'b using(shard,query_id)
 left join 'deliverables/reference_dependence.parquet'd on d.aa_sha256=a.aa_sha256 and a.lane=d.lane where a.strict_context or a.extra_support""")
assert e("select count(*)=count(distinct(shard,query_id))and countif(strict_context)=100332 and countif(strict_deconflicted)=100309 and countif(gamma_multiblock)=593 from eligible").fetchone()[0]
if not Path('deliverables/site_review.parquet').exists():dump(c,'select * from eligible','deliverables/site_review.parquet')
e("""create view full_anchors as select p.* exclude(genus,phylum),x.genus,x.phylum,x.member_call,x.t10_status,x.t10_LWR,x.t14_status,x.t14_LWR,x.block_n,x.supporting_parents,x.strict_deconflicted,x.gamma_multiblock from read_csv('deliverables/final_anchor_table.tsv',delim='\t',header=true,all_varchar=true)p join eligible x using(shard,query_id,mag_key,aa_sha256) where x.strict_context""")
assert e('select count(*) from full_anchors').fetchone()[0]==100332
if not Path('deliverables/final_anchor_table_r226.tsv').exists():dump(c,"select *from full_anchors order by shard,query_id",'deliverables/final_anchor_table_r226.tsv')
if not Path('deliverables/strict_deconflicted.tsv').exists():dump(c,"select *from full_anchors where strict_deconflicted order by shard,query_id",'deliverables/strict_deconflicted.tsv')
if not Path('deliverables/beta_discordant.tsv').exists():dump(c,"select *from full_anchors where not strict_deconflicted order by shard,query_id",'deliverables/beta_discordant.tsv')
e("""create temp table sets as select w.*,b.strict_deconflicted,b.gamma_multiblock,b.block_n,b.member_call,b.GUNC_status,tx.new_genus is not null restored,
 w.genus is not null and trim(w.genus)<>'' and w.study_id is not null and trim(w.study_id)<>'' resolved
 from reviewed w left join eligible b on w.mag_key=b.mag_key and w.center_query_id=b.query_id
 left join tx on w.mag_key=tx.mag_key where w.is_anchor=1""")
assert e("select count(*)=22336 and countif(analysis_layer='strict_CA'and strict_deconflicted is null)=0 from sets").fetchone()[0]
e("""create view layers as select '70/5'as quality,*from sets where main70_5=1 union all select '90/5'as quality,* from sets where sensitivity90_5=1""")
dump(c,"""select quality,analysis_layer,CA_class,count(*) as matched,countif(resolved)usable,countif(restored)recovered,countif(resolved and strict_deconflicted)no_veto,countif(resolved and gamma_multiblock)gamma_multiblock,countif(study_id is null)missing_project,countif(study_id is not null and genus is null)missing_genus_with_study,count(distinct mag_key)filter(resolved)mags,count(distinct genus)filter(resolved)genera,count(distinct phylum)filter(resolved)phyla,count(distinct study_id)filter(resolved)studies from layers group by all order by 1,2,3""",'deliverables/matched_final.tsv')
dump(c,"""select quality,CA_class,GUNC_status,count(*) as matched,countif(resolved)usable,countif(resolved and strict_deconflicted)no_veto,countif(resolved and block_n>=2)multi_reference,countif(restored)recovered from layers where analysis_layer='strict_CA'group by all order by 1,2,3""",'deliverables/matched_gunc_final.tsv')
dump(c,"""select source_catalogue,domain,count(*)targets,count(new_genus)resolved_genus,count(new_phylum)resolved_phylum,count(distinct new_genus)genera,count(distinct new_phylum)phyla from tx group by all order by 1,2""",'deliverables/taxonomy_delta_summary.tsv')
dump(c,"""select quality,count(*) as matched,countif(resolved)usable,countif(restored)recovered,countif(resolved and strict_deconflicted)no_veto,count(distinct mag_key)filter(resolved)mags,count(distinct genus)filter(resolved)genera,count(distinct phylum)filter(resolved)phyla,count(distinct study_id)filter(resolved)studies from layers where analysis_layer='strict_CA' group by all order by 1""",'deliverables/pooled_final.tsv')
dump(c,"""select a.shard,a.query_id,s.matched_anchor_locus_id,s.mag_key,s.CA_class,s.CA_subgroup,s.main70_5,s.sensitivity90_5,s.genus,s.phylum,s.study_id,s.resolved,s.restored,s.strict_deconflicted,s.gamma_multiblock,s.block_n,s.member_call,s.GUNC_status from sets s join eligible a on s.mag_key=a.mag_key and s.center_query_id=a.query_id where s.analysis_layer='strict_CA'""",'deliverables/matched_site_review.parquet')
z=dict(utc=now(),inputs=rec,sources=sources,prior_placed=3925,targets=len(meta),resolved_genus=sum(bool(i['new_genus'])for i in merged.values()),resolved_phylum=sum(bool(i['new_phylum'])for i in merged.values()),counts={'windows':134016,'retained_anchor_sets':22336},primary='strict_context locked before S3; strict_deconflicted reviewed in parallel without modifying the original design',layers=list(rows('deliverables/pooled_final.tsv')))
put(out/'COVERAGE.json',z)
print(z)

