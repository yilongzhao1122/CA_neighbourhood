from statlib import *
c,e,save=setup(11,36)
# Restrict to the original positional definition BEFORE resolving alternative slots.
# This coexists with (and does not override) the shift-inclusive readout.
save("""with u as (select pid,oid,aid,rid,mode,core,orient,native_match,occupant,ref_wid,agree_mask,wrap,flank_matches,strength,support,complete,uncertain,iloc,tied
 from 'occ2/*/reverse.parquet'where native_match),
 a as(select *,max(flank_matches)over(partition by pid,core)best from u)
 select *,count(*)over(partition by pid,core) alternatives_native
 from a where flank_matches=best""",'native_slots0')
save("""select pid,oid,aid,mode>2 is_gap,occupant,bool_or(mode=2)opposite,
 max(flank_matches) flank_n,max(strength) strength,max(support)support,count(*)instances
 from native_slots0 where alternatives_native=1 and complete and not uncertain group by 1,2,3,4,5""",'native0')
save("""select q.upid pid,oid,aid,is_gap,occupant,bool_or(opposite)opposite,
 max(flank_n)flank_n,max(strength)strength,max(support)support,sum(instances)::bigint instances
 from native0 s join qmap q using(pid)group by 1,2,3,4,5""",'native_union')
e("create view u0 as from native0 union all from native_union")
save(f"""select pid,occupant,{sizes('r_','(oid,is_gap)')},countif(opposite)opposite_n,countif(strength=2)core_identical,countif(support=3)additional_flank,
 countif(exposure='other_source')other_source
 from u0 join cohort using(aid)group by 1,2""",'native_counterexamples')
save(f"""select pid,{sizes('r_','(oid,is_gap)')},countif(occupant='ordinary')ordinary_n,countif(occupant='no_annotated_CDS')gap_n,
 countif(occupant='pseudogene')pseudo_n,countif(occupant in('unknown','uncertain'))unknown_n,countif(occupant in('DabA','CupAB'))system_n,
 countif(occupant not in('unknown','uncertain','pseudogene','ordinary','no_annotated_CDS','DabA','CupAB'))ca_n,
 countif(opposite)opposed_n,countif(exposure='other_source')other_slots,countif(strain_rep)rep_slots
 from u0 join cohort using(aid)group by 1""",'native_totals')
save("""select pid,occupant,exposure,count(*) n,count(distinct aid)assemblies,count(distinct sid)strains,count(distinct named_species)species,count(distinct genus)genera,count(distinct project)projects,countif(strain_rep)representatives
 from u0 join cohort using(aid)group by 1,2,3""",'native_sources')
save("""with x as(select pid,occupant,named_species,count(*) n,sum(count(*))over(partition by pid,named_species)den from u0 join cohort using(aid)where named_species is not null group by 1,2,3)
 select x.pid,x.occupant,sum(x.n/x.den)/max(t.r_species)species_equal from x join native_totals t using(pid)group by 1,2""",'native_equal')
save("""select z.*,pp.panel,c.accession,c.sid,c.exposure from native_slots0 z join (select distinct pid,panel from qmap where panel<>'C24')pp using(pid) join cohort c using(aid) order by panel,pid,oid""",'native_panel')
a=e("select sum(r_sites),sum(ordinary_n+gap_n+pseudo_n+unknown_n+system_n+ca_n),(select sum(r_sites) from native_counterexamples) from native_totals").fetchone()
assert len(set(a))==1,a
put(D/'NATIVE.json',dict(utc=now(),site_sums=a,script=sha(__file__)))
