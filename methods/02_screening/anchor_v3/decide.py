from features import *
assert Path('controls/CHECKED.json').exists()
c=db(10);e=c.execute
def t(n,q):e(f'create temp table {n} as '+q)
def v(n,q):e(f'create temp view {n} as '+q)
v('a',f"select * from '{D}/anchors_v2.parquet'")
v('ft',"select * from 'features.parquet'")
t('st',"select * from read_csv_auto('beta/stability.tsv',header=true,delim='\t') where length(id)=64")
assert e("select count(*) from st").fetchone()[0]==3190
v('ga',"select * from 'gamma/aligned.parquet' where partial='00' and not old_extended")
t('pool',"""select coalesce(a.shard,g.shard) shard, coalesce(a.query_id,g.query_id) query_id,coalesce(a.aa_sha256,g.aa_sha256) aa_sha256,coalesce(a.mag_key,g.mag_key) mag_key,
coalesce(a.contig,g.contig) contig,coalesce(a.cds_from,g.cds_from) cds_from,coalesce(a.cds_to,g.cds_to) cds_to,
coalesce(a.strand,g.strand) strand,coalesce(a.partial,g.partial) as partial,coalesce(a.aa_len,g.aa_len) aa_len,coalesce(a.ord0,g.ord0) ord0,coalesce(a.n_after,g.n_after) n_after,
coalesce(a.full_window,g.ord0>=10 and g.n_after>=10) full_window,a.lane prior_lane,a.decision prior_call,coalesce(a.v1_strict,false) v1_strict,
coalesce(a.v2_core,false) v2_core,coalesce(a.v2_inclusive,false) v2_inclusive,coalesce(a.v2_extended,false) v2_extended,
a.v1_class,a.v1_subclass,a.v1_tier,a.CA_subgroup,a.subgroup_representative_AA,a.old_status,a.new_status,a.old_lwr,a.new_lwr,a.model,a.env_from,a.env_to,a.ligand_observed,a.dyad_observed,
a.gamma_diagnostic,a.m1,a.m2,a.gamma_dual, g.shard is not null additional_search,
greatest(g.cog_start,g.cdd_start) overlap_start,least(g.cog_end,g.cdd_end) overlap_end,
case when g.shard is not null and not coalesce(a.v2_inclusive,false)then 'gamma' else a.lane end lane,
a.transferase_alert prior_competitor,a.ccmM_signal prior_scaffold,coalesce(a.n_lanes,0) n_lanes
from a full join ga g on a.shard=g.shard and a.query_id=g.query_id""")
assert e('select count(*)=count(distinct(shard,query_id)) from pool').fetchone()[0]
v('tax',f"""select mag_key,genus,phylum,study_id,representative_main70_5 r70,representative_sensitivity90_5 r90,species_cluster,species_cluster_sensitivity90_5,quality_70_5,quality_90_5,GUNC_sensitivity_flag,GUNC_evaluable from '{W}/MAG_quality_taxonomy_species.parquet'""")
t('f',f"""select p.*,ft.*exclude(lane,aa_sha256),st.CA_edge,st.hyd_edge,st.hyd_top,st.ambiguous,st.min_margin,st.max_margin,tax.*exclude(mag_key),
coalesce(p.prior_competitor,sv.competitor,false) transferase,coalesce(p.prior_scaffold,sv.ccmM_signal,false) scaffold,
case when p.additional_search then try_cast(split_part(sites,',',1)as int)>=overlap_start and try_cast(split_part(sites,',',3)as int)<=overlap_end else true end within_both
from pool p left join ft using(lane,aa_sha256) left join st on st.id=p.subgroup_representative_AA and p.lane='beta' left join tax using(mag_key)
left join '{V2}/screen_features.parquet' sv using(shard,query_id)""")
assert e('select count(*)=(select count(*) from pool) from f').fetchone()[0]
t('judge',"""select *,case
when partial!='00' then 'partial'
when lane='alpha' and v2_core then 'alpha_confirmed'
when lane='beta' and model in ('PF00484','PF20686') and ligand_observed='CHC' then
 case when 'hydrolase_negative' in (old_status,new_status) then 'historical_hydro_veto'
 when dyad_observed is distinct from 'DR' then 'dyad_unclear'
 when not coalesce(support,false) then 'no_positive_margin'
 when model='PF20686' and best_positive in ('CAref_HnCsoSCA','CAref_CyCsoSCA','test_Tcr0841')then 'beta_CsoSCA'
 when model='PF20686' then 'CsoSCA_unconfirmed'
 when not coalesce(site_ok,false)then 'nonconcordant_structure'
 when hyd_top is distinct from 0 then 'sensitive_to_reference'
 when 'not_reference_hydrolase' in (old_status,new_status) then 'beta_native'
 when min_margin>=ln(100) then 'beta_directional'
 else 'beta_uncertain' end
when lane='gamma' and (v2_extended or additional_search) then
 case when transferase or gamma_diagnostic='transferase'then 'transferase_alert'
 when scaffold then 'scaffold_layer'
 when not coalesce(site_ok and within_both,false)then 'no_shared_geometry'
 when not coalesce(support,false)then 'no_positive_margin'
 when n_lanes>1 then 'multiclass_review'
 when additional_search then 'gamma_extended_region'
 else 'gamma_legacy_region' end
when v2_inclusive and lane in ('DabA','CupAB')then 'complex'
when v2_inclusive then 'special'
else 'outside' end as result from f""")
dest='deliverables/anchor_decisions.parquet'
dump(c,"""select *,result in ('alpha_confirmed','beta_native','beta_directional','beta_CsoSCA','gamma_extended_region','gamma_legacy_region') as v3_strict,
result in ('special','complex') as separate_role, 'unmeasured_in_MAG' as activity_evidence from judge""",dest)
v('d',f"select * from '{dest}'")
assert e('select sum(v1_strict),sum(v2_core),sum(v2_inclusive),sum(v2_extended),countif(v3_strict and partial!=\'00\') from d').fetchone()==(99094,49417,77732,202586,0)
for by,name in [('lane,v1_strict,v2_core,v3_strict','transition'),('lane,result','decisions'),('lane,best_positive,sensitivity50,sensitivity60','strict_sensitivity')]:
 dump(c,f"""select {by},count(*) loci,count(distinct aa_sha256) proteins,count(distinct mag_key) mags,countif(r70 and full_window) window70,countif(r90 and full_window) window90 from d {'where v3_strict' if 'sensitivity' in name else ''} group by all order by 1,2""",'deliverables/'+name+'.tsv')
print(e("select result,count(*),countif(v2_core),countif(v1_strict),countif(r70 and full_window) from d where v3_strict group by all").fetchall())
print(e("select count(*),count(distinct mag_key),count(distinct aa_sha256),countif(v1_strict),countif(v2_core) from d where v3_strict").fetchall())
print(e("select count(*),countif(v3_strict),countif(v2_core) from d where lane='gamma' and gamma_diagnostic='conditional_non_detection'").fetchall())
put('PROVISIONAL.json',dict(utc=now(),method_sha=hashlib.sha256(Path('METHOD_LOCK_CN.md').read_bytes()).hexdigest(),verify_before_context=True,raw_counts=e('select count(*),countif(v3_strict)from d').fetchone()))
