from base import *
assert Path('VALIDATED.json').exists()
c=db(8);e=c.execute
def v(n,q):e('create or replace temp view '+n+' as '+q)
def t(n,q):e('create or replace temp table '+n+' as '+q)
v('s1',f"select * from '{S}/s1_anchor_layers.parquet'")
v('tax',f"select mag_key,genus,phylum,study_id,representative_main70_5 r70,representative_sensitivity90_5 r90,species_cluster,species_cluster_sensitivity90_5,quality_70_5,quality_90_5 from '{W}/MAG_quality_taxonomy_species.parquet'")
v('broad',"select * from 'tmp/ingest/b*.parquet'")
v('cup',"select * from "+tsv('cup_meta.tsv'))
t('ga',"""select * from (values ('PF10563',26.3),('PF18484',29.2),('PF27546',27),('PF00194',27),('PF00484',25.7),('PF20686',21.5),('PF18599',25),('PF10070',25),('PF06426',25),('PF12464',22.1)) as q(sig,ga)""")
v('d',"""select *,full_bits>=ga and dom_bits>=ga and cov>=.60 passed from 'domains.parquet' left join ga using(sig)""")
if not Path('screen_features.parquet').exists():
 dump(c,"""select shard,query_id,
 bool_or(sig='PF10563' and passed) delta_hit,bool_or(sig='PF18484' and passed) zeta_hit,bool_or(sig='PF27546' and passed) iota_hit,
 bool_or(sig='PF06426' and passed or sig='PF12464' and passed) competitor,
 bool_or(sig='PIRSF037250' and evalue<=1e-5 and cov>=.6) ccmM_signal,
 bool_or(sig='COG3338' and evalue<=.01) cog_alpha,bool_or(sig='COG0288' and evalue<=.01)cog_beta,
 count(*) filter(sig in ('PF00484','PF20686') and passed) beta_domains,
 count(*) filter(sig='PF18484' and passed) zeta_domains,
 count(*) filter(sig='PF00194' and passed) alpha_domains,
 count(*) filter(sig='PF27546' and passed) iota_domains,
 string_agg(distinct sig,',' order by sig) signatures,
 bool_or(sig in('PF00194','PF00484','PF20686','PF10070','PF18599','PF10563','PF18484','PF27546','COG4337') or (sig in('COG3338','COG0288') and evalue<=0.01)) targeted
 from d where sig not in ('TIGR01172','PIRSF000441','COG4875','PF08332') group by shard,query_id""",'screen_features.parquet')
v('ft',"select * from 'screen_features.parquet'")
t('gg',"""select shard,query_id,aa_sha256,m1::int m1,m2::int m2,COG0663::double cg,cd00710::double cd,partial='00' and COG0663 is not null and cd00710 is not null g_pass from """+tsv(P/'gamma_loci.tsv'))
assert e("select count(*) from gg where g_pass").fetchone()[0]==124982
v('mm',"select * from 'module_domains.parquet'")
t('ms',"""select shard, query_id,bool_or(accession='PF10216' and cov>=.60) cup_hit,bool_or(accession='PF00916' and cov>=.60) sulp_hit, bool_or(accession='PF01740' and cov>=.60) stas_hit from mm group by all""")
t('pa','select shard,query_id,register_flag::int register_flag,match_count_in_envelope::int ps00162 from '+tsv(H/'PS00162_loci.tsv'))
t('tr','select representative_AA,old_status,new_status,old_LWR::double old_lwr,new_LWR::double new_lwr,old_edge,new_edge from '+tsv(T/'representative_transition.tsv'))
print(e("select sum(delta_hit),sum(zeta_hit),sum(iota_hit) from ft").fetchone(),flush=True)
assert e("select sum(delta_hit),sum(zeta_hit),sum(iota_hit) from ft").fetchone()==(2303,131,6202)
if not Path('selected_input.parquet').exists():
 t('ids',"""select shard,query_id from ft where targeted union select shard,query_id from s1 union select shard,query_id from gg union select shard,query_id from cup""")
 dump(c,"""select b.* from broad b semi join ids using(shard,query_id) anti join cup using(shard,query_id)
 union all select shard,query_id,mag_key,aa_sha256,contig,cds_from::int,cds_to::int,strand,partial,aa_len::int,ord0::int,n_after::int from cup""",'selected_input.parquet')
 assert e("select count(*) from ids").fetchone()==e("select count(*) from 'selected_input.parquet'").fetchone()
v('p',"select * from 'selected_input.parquet'")
assert e('select count(*) from s1 anti join p using(shard,query_id,aa_sha256)').fetchone()==(0,)
assert e('select count(*) from gg anti join p using(shard,query_id,aa_sha256)').fetchone()==(0,)
if not Path("evidence_join.parquet").exists():t('topd',"""select shard,query_id,sig,ali_start,ali_end,hmm_lo,hmm_hi,hmm_len,full_bits,dom_bits,cov,env_lo,env_hi from d where sig in ('PF10563','PF18484','PF27546','PF00194','PF00484','PF20686','PF18599','PF10070','COG0663','COG3338','COG0288','COG4337','cd00710')
qualify row_number()over(partition by shard,query_id order by passed desc nulls last,case sig when 'PF10563' then 1 when 'PF18484' then 2 when 'PF27546' then 3 when 'COG0663' then 5 else 4 end,sig,cov desc,ali_start)=1""")
q="""select p.*, ord0>=10 and n_after>=10 full_window, s1.CA_class v1_class,s1.CA_model_subclass v1_subclass,coalesce(s1.anchor_tier,'not_in_S1') v1_tier,s1.anchor_tier is not distinct from 'strict_main' v1_strict,
 s1.CA_subgroup,s1.subgroup_representative_AA,old_status,new_status,old_lwr,new_lwr,old_edge,new_edge,
 coalesce(s1.model,case when cu.accession is not null then 'PF10216' else td.sig end) model,
 coalesce(s1.env_from,cu.envelope_from::int,td.env_lo,td.ali_start) env_from,coalesce(s1.env_to,cu.envelope_to::int,td.env_hi,td.ali_end) env_to,
 coalesce(s1.ali_from,cu.alignment_from::int,td.ali_start) ali_from,coalesce(s1.ali_to,cu.alignment_to::int,td.ali_end) ali_to,
 coalesce(s1.hmm_from,cu.hmm_from::int,td.hmm_lo) hmm_from,coalesce(s1.hmm_to,cu.hmm_to::int,td.hmm_hi) hmm_to,
 coalesce(s1.HMM_length,cu.model_length::int,td.hmm_len) hmm_length,coalesce(s1.HMM_coverage,cu.cov,td.cov) hmm_coverage,
 coalesce(s1.sequence_score,cu.full_bits::double,td.full_bits) sequence_bits,coalesce(s1.domain_score,cu.domain_bits::double,td.dom_bits) domain_bits,
 s1.ligand_observed,s1.ligand_status,s1.dyad_observed,s1.dyad_status,pa.register_flag,pa.ps00162,gg.m1,gg.m2,gg.cg,gg.cd,coalesce(g_pass,false) gamma_dual,
 sm.triad,sm.n_concordant,sm.n_alternative,coalesce(ft.competitor,false) transferase_alert,coalesce(ft.ccmM_signal,false) ccmM_signal,
 coalesce(ms.sulp_hit,false) same_ORF_SulP,ms.stas_hit,coalesce(ms.cup_hit,false) cup_hit,
 ft.*exclude(shard,query_id,competitor,ccmM_signal),tax.*exclude(mag_key)
 from p left join s1 using(shard,query_id,aa_sha256,mag_key) left join tr on s1.subgroup_representative_AA=tr.representative_AA
 left join ft using(shard,query_id) left join topd td using(shard,query_id) left join pa using(shard,query_id) left join gg using(shard,query_id,aa_sha256)
 left join ms using(shard,query_id) left join (select * from mm where accession='PF10216') cu using(shard,query_id,aa_sha256)
 left join 'structure_map.parquet' sm on sm.aa_sha256=p.aa_sha256
 left join tax on p.mag_key=tax.mag_key"""
if not Path('evidence_join.parquet').exists():dump(c,q,'evidence_join.parquet')
v('ev',"select * from 'evidence_join.parquet'")
print(e("select count(*),count(distinct (shard,query_id)),sum(v1_strict),sum(gamma_dual),sum(cup_hit),sum(v1_strict and v1_class='beta' and old_status is null) from ev").fetchone(),flush=True)
assert e('select count(*),count(distinct (shard,query_id)),sum(v1_strict),sum(gamma_dual) from ev').fetchone()==(e("select count(*) from p").fetchone()[0],)*2+(99094,124982)
v('cls',"""select *,case when v1_class='beta' then 'beta' when v1_class='alpha' then 'alpha' when v1_class='DabA' then 'DabA'
 when v1_class='theta_LCIB' then 'theta_LCIB' when v1_class='iota_COG4337' then 'iota_MICAH' when v1_class='gamma' then 'gamma'
 when cup_hit or model='PF10216' then 'CupAB' when delta_hit then 'delta' when zeta_hit then 'zeta' when iota_hit then 'iota_MICAH'
 when gamma_dual then 'gamma' when model='PF10563' then 'delta' when model='PF18484' then 'zeta' when model in ('PF27546','COG4337') then 'iota_MICAH'
 when model in ('PF00194','COG3338') then 'alpha' when model in ('PF00484','PF20686','COG0288') then 'beta' when model='PF18599' then 'theta_LCIB' when model='PF10070' then 'DabA' else 'gamma_motif' end lane,
 case when n_concordant=4 then split_part(triad,',',2)::int-split_part(triad,',',1)::int=2 and split_part(triad,',',3)::int-split_part(triad,',',2)::int between 14 and 28 else false end rescue_map,
 coalesce(delta_hit::int,0)+coalesce(zeta_hit::int,0)+coalesce(iota_hit::int,0)+cup_hit::int+gamma_dual::int+case when v1_class in ('alpha','beta','theta_LCIB','DabA') then 1 else 0 end n_lanes
 from ev""")
v('decision',"""select *,case
 when partial!='00' then 'partial'
 when n_lanes>1 then 'multiple_families'
 when lane='alpha' and v1_strict and n_concordant>=2 then 'core_retained'
 when lane='alpha' and v1_class='alpha' and not v1_strict and rescue_map then 'core_recovered'
 when lane='alpha' and ligand_observed='HHQ' then 'alpha_like_HHQ_not_eta'
 when lane='alpha' and v1_class is not null then 'alpha_unresolved'
 when lane='beta' and v1_strict and old_status='not_reference_hydrolase' and old_status=new_status then 'core_retained'
 when lane='beta' and old_status='hydrolase_negative' and old_status=new_status then 'hydrolase_supported'
 when lane='beta' and old_status is not null then 'beta_uncertain'
 when lane='beta' and v1_class is not null then 'ligand_unresolved'
 when lane='gamma' and transferase_alert then 'competitor'
 when lane='gamma' and gamma_dual and v1_strict then 'core_retained'
 when lane='gamma' and gamma_dual and n_concordant=3 then 'gamma_compatible'
 when lane='gamma' and gamma_dual then 'gamma_unresolved'
 when lane='DabA' and v1_strict or lane='CupAB' and cup_hit then 'complex_homolog'
 when lane='theta_LCIB' and v1_strict or lane='iota_MICAH' and iota_hit or lane='delta' and delta_hit or lane='zeta' and zeta_hit then 'special_homolog'
 else 'recall_only' end decision from cls""")
dump(c,"""select *,decision in ('core_retained','core_recovered') v2_core,decision in ('core_retained','core_recovered','special_homolog','complex_homolog') v2_inclusive,
 decision in ('core_retained','core_recovered','special_homolog','complex_homolog','gamma_compatible','gamma_unresolved') v2_extended,
 case when decision='core_retained' then 'retained_core' when decision='core_recovered' then 'recovered_core'
 when decision in ('special_homolog','complex_homolog') then if(v1_strict,'retained_separate','added_separate')
 when decision='hydrolase_supported' then 'excluded_hydrolase' when v1_strict then 'strict_to_uncertain'
 when decision in ('gamma_compatible','gamma_unresolved') then 'expanded_uncertain' else 'other_uncertain' end transition,
 case when decision in ('core_retained','core_recovered')then 'A_sequence' when decision in ('complex_homolog','special_homolog','gamma_compatible') then 'B_family' when decision='hydrolase_supported' then 'X_alternative' else 'U' end evidence_grade,
 case when decision in ('partial','recall_only','multiple_families') then 'unresolved' when model='PF20686' then 'CsoSCA' else lane end as "family",
 case when decision in ('partial','recall_only','multiple_families')then null when lane in ('beta','theta_LCIB') then 'beta_like_inferred' when lane='gamma' then 'left_handed_beta_helix_inferred' when lane='alpha' then 'alpha_like_inferred' else null end as "fold",
 case when lane='theta_LCIB' then 'theta/LCIB (reference only)' when model='PF20686' then 'beta/CsoSCA (historical epsilon)' when lane not in ('DabA','CupAB','gamma_motif')then lane end literature_class,
 'unmeasured_in_MAG' activity_evidence, case when lane='DabA' then 'DabA_like_component' when lane='CupAB' then 'CupA_or_B_not_resolved' when ccmM_signal then 'CcmM_profile_signal_only' end complex_role,
 case when decision not in ('core_retained','core_recovered')then decision end uncertainty_reason,
 case when lane='alpha' then aa_len>450 or aa_len<180 or (aa_len-(env_to-env_from+1)>120) end length_architecture_review
 from decision""",'anchors_v2.parquet')
v('a',"select * from 'anchors_v2.parquet'")
agg="count(*) loci,count(distinct aa_sha256) amino_acid_sequences,count(distinct mag_key) MAGs,count(distinct genus) genera_with_taxonomy,count(distinct phylum) phyla_with_taxonomy,count(distinct study_id) registered_projects,countif(r70) rep70_loci,countif(r90) rep90_loci"
dump(c,"select lane,model,v1_tier,decision,transition,"+agg+" from a group by all order by all",'transition_by_class.tsv')
dump(c,"select lane,decision,v1_strict,"+agg+" from a where v1_strict or v2_extended or decision in ('hydrolase_supported','beta_uncertain') group by all order by all",'class_summary.tsv')
dump(c,"select model,old_status,new_status,"+agg+" from a where lane='beta' and old_status is not null group by all order by all",'tree_transitions.tsv')
dump(c,"select shard,query_id,aa_sha256,mag_key,ligand_observed,triad,n_concordant,ps00162,register_flag,decision,aa_len,env_from,env_to from a where lane='alpha' and (decision='core_recovered' or v1_strict and not v2_core or register_flag=1)",'alpha_review.tsv')
dump(c,"select shard,query_id,aa_sha256,mag_key,contig,cds_from,cds_to,strand,aa_len,ord0,n_after,full_window,r70,r90,genus,phylum,study_id,lane,v1_class,v1_tier,v1_strict,v2_core,v2_inclusive,v2_extended,decision,model,transition from a where v1_class is not null or gamma_dual or cup_hit or delta_hit or zeta_hit or iota_hit",'pair_input.parquet')
put('ANCHORS.json',dict(utc=now(),rows=e("select count(*) from a").fetchone()[0],totals={k:e('select '+agg+' from a where '+k).fetchdf().to_dict('records')[0] for k in ['v1_strict','v2_core','v2_inclusive','v2_extended','v1_strict and not v2_inclusive','not v1_strict and v2_inclusive']}))
print(Path('ANCHORS.json').read_text()[:620])

