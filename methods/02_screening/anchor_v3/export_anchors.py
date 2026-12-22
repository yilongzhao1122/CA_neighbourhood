from base import *
c=db(6);e=c.execute
dest="deliverables"
e("create view a as select * from 'deliverables/anchors_v3.parquet'")
e("create view w as select * from 'context/s2_mags/S2_anchor_windows.parquet'")
assert all(json.load(open('context/'+('s1_anchors/STEP1_GATE.json'if x==1 else's2_mags/STEP2_GATE.json')))['pass']for x in [1,2])
e(f"create view s as select * from '{W}/MAG_quality_taxonomy_species.parquet'")
e(f"create view b as select * from '{D}/anchors_v2.parquet'")
e(f"create view q as select * from '{O}/s2_mags/environment_quality_input.parquet'")
assert e("select count(*),countif(quality_70_5),countif(quality_90_5) from q").fetchone()==(216744,162597,96886)
assert e("select count(*),countif(GUNC_evaluable),countif(GUNC_sensitivity_flag),countif(representative_main70_5),countif(representative_sensitivity90_5) from s").fetchone()==(162597,90000,3909,111381,69882)
e("""create view main as select w.* exclude(GUNC_sensitivity_flag,GUNC_evaluable),q.genome_id,q.source_catalogue,q.completeness,q.contamination,
 case when not w.quality_70_5 then 'out_of_scope'when not w.GUNC_evaluable then 'unknown' when w.GUNC_sensitivity_flag then 'flagged' else 'tested_not_flagged' end GUNC_status,
 case when w.CA_class='gamma'then 'HHH'else a.ligand_observed end model_ligand_text,
 case when w.CA_class='gamma'then 'HHH'when w.CA_class='alpha'then 'HHH'else 'CHC'end supported_triad,
 a.dyad_observed,case when a.lane='alpha' then b.triad else a.sites end mapped_residues,
 a.v1_strict,a.v2_core,a.old_status,a.new_status,a.old_lwr,a.new_lwr,a.min_margin,a.hyd_top,a.best_positive,a.identity_pos,a.coverage_pos,a.best_competitor,
 a.pos_score,a.comp_score,a.extra_competing,a.additional_search,
 case when w.CA_class='gamma'then 'COG0663+cd00710' else w.model end family_screen,
 case when w.CA_class='gamma'then 'gamma_CA_like' when w.CA_model_subclass='beta_CsoSCA'then 'CsoSCA' else w.CA_class end as family,
 case when w.CA_class='gamma' then 'left_handed_beta_helix'else w.CA_class||'_like'end as fold,w.CA_class literature_class,
 a.activity_evidence,'not_inferred_from_neighborhood' as complex_role
 from w join a using(shard,query_id)left join b using(shard,query_id) join q on w.mag_key=q.mag_key where w.anchor_tier='strict_main'""")
assert e("select count(*),count(distinct mag_key),count(distinct aa_sha256) from main").fetchone()==(100332,78091,73835)
dump(c,"select * replace(case when additional_search then 'COG0663+cd00710'else model end as model,case when CA_class='gamma' then NULL else model_ligand_text end as model_ligand_text,case when CA_model_subclass='beta_CsoSCA' then NULL else mapped_residues end as mapped_residues) from main order by shard,query_id",'deliverables/final_anchor_table.tsv')
dump(c,"select * exclude(GUNC_evaluable,GUNC_sensitivity_flag) from w where anchor_tier='hydrolase_negative' order by shard,query_id",'deliverables/hydrolase_control.tsv')
dump(c,"""select m.source_catalogue,m.CA_class,m.GUNC_status,count(*)loci,count(distinct m.mag_key)mags,countif(representative_main70_5 and full_window_both_sides)w70,countif(representative_sensitivity90_5 and full_window_both_sides)w90 from main m group by all order by 1,2,3""",'deliverables/gunc_by_source.tsv')
dump(c,"""select source_catalogue,count(*)mags_70,countif(GUNC_evaluable)tested,countif(not GUNC_evaluable) unknown_count,countif(GUNC_evaluable and GUNC_sensitivity_flag)flagged,countif(quality_90_5) mags_90 from s group by all order by 1""",'deliverables/gunc_coverage.tsv')
dump(c,"""with mag as (select mag_key,count(*) n from main group by all)
select coalesce(n,0) n_anchors,count(*) mags from q left join mag using(mag_key)group by all order by 1""",'deliverables/multiplicity.tsv')
dump(c,"""select case when a.strict_context then a.lane else coalesce(a.v1_class,a.lane) end class_name,a.v1_strict,a.v2_core,a.strict_context, count(*) loci,countif(a.r70 and a.full_window)w70,countif(a.r90 and a.full_window)w90 from a where a.strict_context or a.v1_strict or a.v2_core group by all order by 1,2,3""",'deliverables/v1_v2_v3.tsv')
dump(c,"""select lane,result,count(*) loci,countif(site_ok) mapped,countif(site_conflict) discordant,countif(v1_strict) previous_strict from a where lane in ('theta_LCIB','zeta') and v2_inclusive group by all""",'deliverables/noncore_geometry.tsv')
for p in ['context/s1_anchors/QA.json','context/s2_mags/QA.json','controls/BLOCKED.json','controls/FROZEN.json','gamma/CORRECTION.json']:
 x=Path(p);(Path(dest)/(x.parent.name+'_'+x.name)).write_bytes(x.read_bytes())
print(e('select GUNC_status,count(*)from main group by all').fetchall())
put('ANCHOR_DELIVERY.json',dict(utc=now(),main_file='deliverables/final_anchor_table.tsv',rows=100332,median_positive_MAG=1,maximum=7,median_all=0,sha256=hashlib.sha256(Path('deliverables/final_anchor_table.tsv').read_bytes()).hexdigest()))
