from base import *
c=db(6);e=c.execute;root=B/'context';s3=root/'s3_families'
e("create view a as select * from 'deliverables/anchors_v3.parquet'")
e(f"create view s as select * from '{W}/MAG_quality_taxonomy_species.parquet'")
e(f"create view v as select * from '{V2}/comparison_windows.parquet'")
for layer,p in [('baseline',W),('current_set',s3)]:
 e(f"""create view {layer} as select * from '{p}/matched_center_windows.parquet'""")
 e(f"""create temp table {layer}_list as select matched_anchor_locus_id,list(center_query_id order by center_query_id)filter(is_anchor=0)controls,
 max(center_query_id)filter(is_anchor=1) as query_id,any_value(mag_key)mag_key, any_value(CA_class) CA_class,any_value(genus) genus,any_value(study_id)study_id,
 any_value(main70_5) layer70,any_value(sensitivity90_5)layer90 from {layer} where analysis_layer='strict_CA' group by 1""")
assert e("select count(*) from current_set_list where len(controls)<>5").fetchone()[0]==0
e("""create view transition as select a.shard,a.query_id,a.mag_key,a.lane,a.v1_strict,a.v2_core,a.strict_context,a.r70,a.r90,a.full_window,
 (a.genus is not null and trim(a.genus)<>''and a.study_id is not null and trim(a.study_id)<>'')usable,
 p.controls prior_controls,v.final_controls previous_v2_controls,n.controls final_controls,
 p.controls is not null matched_v1,coalesce(v.adjustable and v.final_controls is not null and a.v2_core,false) v2_adjustable,
 n.controls is not null matched_v3,p.controls=n.controls same_control_set,a.extra_support,a.result,
 case when a.GUNC_evaluable then (case when a.GUNC_sensitivity_flag then 'flagged'else 'tested_not_flagged'end) else 'unknown'end gunc_status
 from a left join baseline_list p using(query_id,mag_key)
 left join v on a.shard=v.shard and a.query_id=v.query_id
 left join current_set_list n on n.mag_key=a.mag_key and n.query_id=a.query_id
 where a.v1_strict or a.v2_core or a.strict_context or a.extra_support""")
assert e('select count(*)=count(distinct (shard,query_id))from transition').fetchone()[0]
dump(c,"select * from transition",'deliverables/window_changes.parquet')
e("""create view cohorts as select *, '70/5'quality from transition where r70 and full_window union all select *, '90/5'quality from transition where r90 and full_window""")
dump(c,"""select quality,lane,countif(v1_strict) full_v1,countif(strict_context) full_v3,countif(matched_v1) matched_v1,countif(matched_v3) matched_v3,
 countif(matched_v1 and usable) adjusted_v1,countif(v2_adjustable)adjusted_v2,countif(matched_v3 and usable)adjusted_v3,
 countif(matched_v1 and matched_v3 and usable)paired,countif(matched_v1 and matched_v3 and usable and same_control_set)unchanged_five,
 countif(not matched_v1 and matched_v3 and usable)gain_v1,countif(matched_v1 and not matched_v3 and usable)loss_v1,
 countif(strict_context and not matched_v3) matching_loss,countif(matched_v3 and not usable) unresolved_genus_or_study
 from cohorts group by all order by 1,2""",'deliverables/window_impact.tsv')
dump(c,"""select quality,lane,gunc_status,count(*)matched_sets,countif(usable)adjustable,count(distinct mag_key)mags from cohorts where matched_v3 group by all order by 1,2,3""",'deliverables/matched_gunc.tsv')
dump(c,"""select co,label,analysis_layer,CA_class,count(*) n_anchors,count(distinct mag_key) mags,count(distinct genus) genera,count(distinct phylum) phyla,count(distinct study_id) studies
 from (select '70/5'co,* from current_set where main70_5=1 union all select '90/5'co,* from current_set where sensitivity90_5=1)w
 cross join (select 'matched' as label union all select 'resolved' as label)lbl where is_anchor=1 and(label='matched'or(nullif(trim(genus),'')is not null and nullif(trim(study_id),'')is not null))
 group by all order by 1,2,3,4""",'deliverables/matching.tsv')
print(Path('deliverables/window_impact.tsv').read_text()[:597])
put('CONTEXT_IMPACT.json',dict(utc=now(),new_controls=e("select count(*) from current_set_list").fetchone()[0],notes='Same anchor means identical locus. Integer count of unordered identical sets of five controls, separate from common anchor count.'))

