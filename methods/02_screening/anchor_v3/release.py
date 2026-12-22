from base import *
assert Path('ADJUDICATION_INPUT.json').exists() and Path('controls/BLOCKED.json').exists() and Path('controls/SUPPLEMENT_CHECK.json').exists()
c=db(8);e=c.execute
for l,alt in [('gamma',['PhaCA','NcoCA']),('beta',['cah6','Co_betaCA','At_betaCA1_Dreyer_native_core'])]:
 expr=','.join(f"if({j}_id>={.4 if l=='gamma'else .35} and {j}_cov>={.8 if l=='gamma'else .70} and {j}_span>=70 and {j}_score>=50,{j}_score,0)"for j in alt)
 comp="if(YrdA_span>=70 and YrdA_score>=50,YrdA_score,0)"if l=='gamma'else '0'
 e(f"create temp table {l}_s as select aa_sha256, '{l}' lane,greatest({expr}) added_pos,{comp} added_comp from read_csv_auto('{l}/external_scores.tsv',header=true,delim='\t')")
e("create view x as select * from gamma_s union all select * from beta_s")
e("""create temp table cmp as select a.*,coalesce(small,false) small_subunit,coalesce(ccmm,false) ccmM_model,
 coalesce(added_pos,0) extra_positive,coalesce(added_comp,0) extra_competing,
 coalesce(site_conflict,false) or (lane='gamma' and coalesce(gamma_diagnostic in ('conditional_non_detection','scaffold_or_other_assay'),false)) or coalesce(hyd_top>0,false) as evidence_conflict,
 (coalesce(small,false) or coalesce(ccmm,false)) and lane='gamma' fusion,
 coalesce(pos_score*10<11*added_comp,false) competitor_shift,
 coalesce(added_pos>0 and added_pos*10>=11*greatest(comp_score,added_comp),false) expanded
 from 'deliverables/anchor_decisions.parquet' a left join x using(lane,aa_sha256)
 left join read_csv_auto('gamma/scaffold_markers.tsv',delim='\t',header=true) z using(aa_sha256)""")
e("""create temp table adjud as select *,
 v3_strict and not(evidence_conflict or fusion or competitor_shift) strict_context,
 (result='no_positive_margin' and expanded and site_ok and not(evidence_conflict or fusion) and
 (lane='gamma' and within_both and not(transferase or scaffold) and n_lanes<=1 or lane='beta' and model='PF00484' and hyd_top=0 and
 ('not_reference_hydrolase' in (old_status,new_status) or min_margin>=ln(100)))) is true extra_support,
 v1_tier='hydrolase_negative' and partial='00' as original_rival
 from cmp""")
dest='deliverables/anchors_v3.parquet'
dump(c,"""select * exclude(original_rival),
 coalesce(original_rival,false) hydrolase_control,
 case when strict_context then 'context_core' when fusion or scaffold then 'scaffold_or_fusion' when v3_strict then 'review_conflict'
 when extra_support then 'extended_only' when separate_role then result when original_rival then 'hydrolase_control' else 'unresolved_or_outside' end final_layer,
 (coalesce(v1_tier<>'not_in_S1',false) or v2_extended or v3_strict or extra_support or (lane='gamma' and coalesce(site_ok,false) and coalesce(within_both,false))) as exclude_background
 from adjud""",dest)
e(f"create view t as select * from '{dest}'")
n=e("select count(*),countif(strict_context),countif(hydrolase_control),countif(exclude_background),countif(strict_context and hydrolase_control),countif(strict_context and not full_window) from t").fetchone()
print('counts',n)
assert n[0]==1589102 and n[4]==0 and n[2]>0
for name,columns,where in [('final_counts','lane,final_layer','true'),('strict_transitions','lane,v1_strict,v2_core,v3_strict,strict_context','v1_strict or v2_core or v3_strict or extra_support'),('strict_evidence','lane,result,best_positive','strict_context'),('uncertainty','lane,site_conflict,evidence_conflict,fusion,competitor_shift,extra_support','v3_strict or extra_support')]:
 dump(c,f"""select {columns},count(*) loci,count(distinct aa_sha256) proteins,count(distinct mag_key) mags,count(distinct genus) genera,count(distinct phylum) phyla,count(distinct study_id) studies,countif(r70) n70,countif(r70 and full_window) w70,countif(r90) n90,countif(r90 and full_window) w90 from t where {where} group by all order by 1,2,3""",'deliverables/'+name+'.tsv')
print(e("select lane,count(*),countif(strict_context),countif(fusion),countif(competitor_shift),countif(evidence_conflict),countif(strict_context and additional_search) from t where v3_strict group by all").fetchall())
print(e("select lane,count(*) from t where extra_support group by all").fetchall())
print(e("select count(distinct mag_key),count(distinct aa_sha256),countif(v1_strict),countif(v2_core),countif(r70 and full_window),countif(r90 and full_window) from t where strict_context").fetchone())
put('REVIEW.json',dict(utc=now(),counts=n,method_sha=hashlib.sha256(Path('ADJUDICATION_CN.md').read_bytes()).hexdigest(),ready_for_QA=True))
