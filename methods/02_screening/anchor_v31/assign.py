from base import *
c=db(8);e=c.execute;X.mkdir(exist_ok=True)
w=J/'classify'
assert (w/'iota/projected/DONE.json').exists()and(w/'iota/map_gap/DONE.json').exists()
assert not (X/'ASSIGNED.json').exists()
e(f"create view av as from '{A3}/anchors_v3.parquet'")
e("create view pos as from 'inputs/positions.parquet'")
e(f"""create table u as select *from {tsv(w/'iota/projected/calls.tsv')} union all by name select *from {tsv(w/'iota/map_gap/calls.tsv')}""")
e("""create view dd as select d.*,m.* exclude(qid),v.stable as hmm_projection,p.stable as mafft_projection,coalesce(p.stable,v.stable,'not_comparable') as support0,p.reversed as mafft_reversal, v.reversed as hmm_reversal,
 coalesce(v.stable in ('hub','MICAH') and p.stable='LCIP',false) as projection_conflict,
 (m.competitive::bool and starts_with(m.pt,'TY') and d.lc_recall::bool) as eligible,
 (m.alt_competitive::bool and starts_with(m.bn,'TY')and d.micah_recall::bool) as micah_competitive_pocket
 from 'classify/iota/domains.parquet'd join 'classify/iota/valid.parquet'm using(qid) left join 'classify/iota/phylo/calls.parquet'v using(qid) left join u p using(qid)""")
assert e("select count(*)from dd where eligible and mafft_projection is null").fetchone()[0]==0
dump(c,"""select *,eligible and support0='LCIP' and not projection_conflict and not alt_competitive::bool as pass_domain,
 case when not lc_recall::bool then 'no_public_recall' when not competitive::bool then 'no_comparable_target_or_rival_close' when not starts_with(pt,'TY') then 'TY_absent_or_ambiguous' when projection_conflict then 'projection_conflict' when support0!='LCIP' then 'branch_not_stable' when alt_competitive::bool then 'competing_subfamily'else 'domain_supported'end as domain_call,
 case when micah_recall::bool and lc_recall::bool then case when competitive::bool and support0='LCIP' and not projection_conflict then 'LCIP' when alt_competitive::bool and support0='MICAH' then 'MICAH' else 'unresolved'end else 'no_double_match'end as dual_call
 from dd""","results/iota_domains.parquet")
dump(c,"""with g as (select query_id,count(*) domains,bool_or(lc_recall::bool) as recalled,bool_or(pass_domain) domain_supported,bool_or(pass_domain and pt='TYHS') strict4,bool_or(eligible) as eligible,bool_or(projection_conflict) as conflict,
 bool_or(starts_with(bn,'TY')and micah_recall::bool) as TY_MICAH,bool_or(bn='TYHS'and micah_recall::bool)as TYHS_MICAH,bool_or(dual_call='unresolved') as dual_uncertain,bool_or(dual_call='LCIP')as reclassified_domain,
 bool_or(support0='hub' and not competitive::bool) as hub_direction, max(score::int) max_target, string_agg(distinct domain_call,','order by domain_call) reasons from 'results/iota_domains.parquet'group by 1)
 select g.*,p.*exclude(query_id),coalesce(a.lane='iota_MICAH'and a.final_layer='special',false)as old_micah,domain_supported and p.partial='00' as accepted,case when accepted then 'COG4875_exploratory' when old_micah and dual_uncertain then 'MICAH_historical_subfamily_uncertain'when old_micah then 'COG4337_MICAH'else 'pending'end iota_subfamily,'untested' metal_dependence,false as dedicated_calibrated,false as enhanced from g join pos p using(query_id) left join av a using(query_id)""","results/lcip.parquet")
dump(c,"""select query_id,mag_key,aa_sha256,domains,r70,r90,full_window,strict4,genus,phylum,study_id,old_micah,GUNC_evaluable,GUNC_sensitivity_flag,conflict from 'results/lcip.parquet'where accepted order by query_id""",'results/LCIP_centers.tsv')
dump(c,"""select d.*,m.*exclude(qid),p.*exclude(qid),a.final_layer,
 case when m.competitive::bool and p.stable='CupA'then 'CupA'when m.alt_competitive::bool and p.stable='CupB'then 'CupB'else 'unresolved'end as cup_type from 'classify/cup/domains.parquet'd join 'classify/cup/matches.parquet'm using(qid)left join 'classify/cup/phylo/calls.parquet'p using(qid)join av a using(query_id)
 where a.lane='CupAB' and a.final_layer='complex'""","results/cup_domains.parquet")
dump(c,"""with z as (select d.*,m.*exclude(qid),null::varchar as stable,'zeta' lane from 'classify/zeta/domains.parquet'd join 'classify/zeta/valid.parquet'm using(qid) union all by name select d.*,m.*exclude(qid),p.stable,'theta_LCIB' lane from 'classify/theta/domains.parquet'd join 'classify/theta/valid.parquet'm using(qid)left join 'classify/theta/phylo/calls.parquet'p using(qid))
 select z.*,a.site_ok as v3_mapped,a.site_conflict as v3_conflict,a.votes as v3_votes,a.sites as v3_sites from z join av a using(query_id,lane)where a.final_layer='special'""","results/chc_domains.parquet")
dump(c,"""select query_id,lane,first(v3_mapped)old_ok,first(v3_conflict)old_conflict,bool_or(chc_groups='1') remapped,bool_or(chc_groups::int>1) remap_conflict,
 bool_or(stable='LCIB_positive'and chc_groups='1') theta_consistent,bool_or(stable='LCIB_ND') theta_ND,bool_or(tie is not null) any_tie, count(*) domains from 'results/chc_domains.parquet'group by all""",'results/chc_sites.parquet')
dump(c,"""select h.*,d.qid,d.aa_from,d.aa_to,m.score,m.other,m.ref,m.rival,m.alt_ref,m.alt_score,m.competitive,m.positions,pp.stable,pp.reversed,false as dedicated_calibrated,false as eta_accepted
 from 'inputs/hhq/mapped.parquet'h left join 'classify/eta/domains.parquet'd on d.query_id=h.query_id and d.lead='PF00194' left join 'classify/eta/matches.parquet'm on d.qid=m.qid left join 'classify/eta/phylo/calls.parquet'pp on d.qid=pp.qid
 qualify row_number()over(partition by h.query_id order by abs(d.aa_from::int-h.env_from)+abs(d.aa_to::int-h.env_to),d.qid)=1""",'results/eta_sites.parquet')
summ={}
for k,q in {
 'lcip':"select accepted,old_micah,count(*) n,count(distinct aa_sha256) aa,countif(strict4)tyhs,countif(ty_micah)ty_micah,countif(dual_uncertain)u,countif(full_window and r70)full70,countif(full_window and r90)full90 from 'results/lcip.parquet'group by all",
 'mapping':"select lane,count(*),countif(old_ok),countif(old_conflict),countif(remapped),countif(old_ok<>remapped),countif(theta_consistent),countif(theta_ND)from 'results/chc_sites.parquet'group by all",
 'cup':"select cup_type,count(*),count(distinct query_id)from 'results/cup_domains.parquet'group by all",
 'eta':"select HHQ_eligible,stable,count(*)from 'results/eta_sites.parquet'group by all",
 'projection':"select hmm_projection,mafft_projection,count(*)from dd where eligible group by all"}.items():
 summ[k]=e(q).fetchall();print(k,summ[k]);dump(c,q,'results/'+k+'_audit.tsv')
assert e("select count(*)from 'results/lcip.parquet'where old_micah").fetchone()[0]==5960
assert e("select count(distinct query_id)from 'results/cup_domains.parquet'").fetchone()[0]==2913
assert e("select count(*)from 'results/eta_sites.parquet'").fetchone()[0]==17207
assert e("select count(*)from 'results/chc_sites.parquet'").fetchone()[0]==2064
put(X/'ASSIGNED.json',dict(utc=now(),summary=summ))

