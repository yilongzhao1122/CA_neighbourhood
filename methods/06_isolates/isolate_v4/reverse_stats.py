from statlib import *
c,e,save=setup(12,38)
# Every reported slot has support on both arms, two different homolog families, full core in the same old target template.
e("create view z as select * from 'occ2/*/reverse.parquet' where first_record")
save("""select pid,count(*) potential,countif(not identified)multi_slot,countif(identified and not informative)not_visible,
 countif(informative and occupant in('unknown','uncertain')) undecided,countif(informative) informative_blocks
 from z group by 1""",'slot_review')
# positive at a slot counted once even for duplicated partner copies.
save("""select pid,oid,aid,mode>2 as is_gap,occupant,bool_or(native_match) fixed_here,bool_or(mode=2) opposite,
 max(flank_matches) flank_n,max(strength) strength,max(support) support,count(*) block_instances
 from z where informative group by 1,2,3,4,5""",'slots')
save("""select q.upid pid,oid,aid,is_gap,occupant,bool_or(fixed_here)fixed_here,bool_or(opposite)opposite,
 max(flank_n)flank_n,max(strength)strength,max(support)support,sum(block_instances)::bigint block_instances
 from slots s join qmap q using(pid)group by 1,2,3,4,5""",'union_slots')
e("create view u0 as from slots union all from union_slots")
# Cross-stratum matches preserve other centres whether or not they were in the original positive strata.
save(f"""select pid,occupant,{sizes('r_','(oid,is_gap)')},countif(fixed_here)exact_position,
 countif(opposite)opposite_n,countif(strength=2)core_identical,countif(support=3)additional_flank,
 countif(exposure='other_source')other_source
 from u0 join cohort using(aid)group by 1,2""",'counterexamples')
save(f"""select pid,{sizes('r_','(oid,is_gap)')},countif(occupant='ordinary')ordinary_n,countif(occupant='no_annotated_CDS')gap_n,
 countif(occupant='pseudogene')pseudo_n,countif(occupant in('unknown','uncertain'))unknown_n,
 countif(occupant in('DabA','CupAB'))system_n,
 countif(occupant not in('unknown','uncertain','pseudogene','ordinary','no_annotated_CDS','DabA','CupAB'))ca_n,
 countif(fixed_here) native_slots,countif(opposite)opposed_n,
 countif(exposure='other_source')other_slots, countif(strain_rep)rep_slots
 from u0 join cohort using(aid)group by 1""",'slot_totals')
save("""select pid,occupant,exposure,count(*) n,count(distinct aid)assemblies,count(distinct sid)strains,count(distinct named_species)species,
 count(distinct genus)genera,count(distinct project)projects,countif(strain_rep)representatives
 from u0 join cohort using(aid)group by 1,2,3""",'slot_sources')
save("""with x as (select pid,occupant,named_species,count(*) n,sum(count(*))over(partition by pid,named_species)den from u0 join cohort using(aid)where named_species is not null group by 1,2,3)
 select x.pid,x.occupant,sum(x.n/x.den)/max(t.r_species)species_equal from x join slot_totals t using(pid) group by 1,2""",'slot_equal')
save("""select z.pid,z.oid,z.aid,z.rid,z.mode,z.occupant,z.core,z.orient,z.shift_l,z.shift_r,z.flank_matches,z.ref_wid,z.native_match,z.alternatives,z.informative,
 z.identified,z.tied,z.support,z.strength,z.wrap,z.iloc,pp.panel,c.accession,c.sid,c.exposure
 from z join (select distinct pid,panel from qmap where panel<>'C24')pp using(pid) join cohort c using(aid) order by panel,pid,oid""",'panel_counterexamples')
a=e('select sum(r_sites),sum(ordinary_n+gap_n+pseudo_n+unknown_n+system_n+ca_n),(select sum(r_sites)from counterexamples)from slot_totals').fetchone()
assert len(set(a))==1,a
print(now(),a,e("select count(*)from slots").fetchone())
put(D/'REVERSE.json',dict(utc=now(),site_sums=a,script=sha(__file__)))
