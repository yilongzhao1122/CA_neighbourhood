from statlib import *
c,e,save=setup(14,45)
# One row per stratum, with assembly, strain and taxon opportunities fixed before joining positives.
save(f"""with a as(select stratum,count(*) total,countif(not callable) missing_window from targets group by 1),
 b as(select stratum,{sizes('t_')},countif(strain_rep)t_strain_rep_n,countif(exposure='other_source'and prior_ref is null)t_other_n,
 countif(iloc='Plasmid')t_plasmids,countif(wrap)t_cross from targets where callable group by 1),
 v as(select stratum,sum(ordinary)::bigint b_sites,sum(ordinary_all-ordinary)::bigint b_missing_window,sum(safe)::bigint safe_sites,
 countif(ordinary>0) b_assemblies,count(distinct sid)filter(where ordinary>0) b_strains,count(distinct named_species)filter(where ordinary>0)b_species,
 count(distinct genus)filter(where ordinary>0)b_genera,count(distinct project)filter(where ordinary>0)b_projects,
 sum(ordinary)filter(where sid is null)b_no_strain,sum(ordinary)filter(where named_species is null)b_no_species,
 sum(ordinary)filter(where genus is null)b_no_genus,sum(ordinary)filter(where project is null)b_no_project,
 sum(ordinary)filter(where strain_rep)b_strain_rep_n,sum(ordinary)filter(where exposure='other_source')b_other_n
 from hosts group by 1)
 select *from a left join b using(stratum)left join v using(stratum)""",'denominators')
save("""select stratum,named_species,count(*)n from targets where callable and named_species is not null group by 1,2""",'stn')
save("""select stratum,named_species,sum(ordinary)::int n from hosts where ordinary>0 and named_species is not null group by 1,2""",'sbn')
save("""select kid,countif(callable and orig)nt0,countif(callable and orig and q=2)identical,countif(callable and orig and q>=1)strong,
 countif(callable and orig and support>=2)two_arms,countif(callable and orig and copies>1)multiple,
 countif(callable and near1)near_count,countif(callable and shifted)any_shift,countif(callable and gaps)internal_indel,
 countif(callable and not orig and near1)only_near,countif(callable and not orig and not near1 and shifted)only_far,
 countif(callable and not orig and not shifted and gaps)only_gaps,countif(not callable and orig)partial_positive,
 countif(callable and orig and iloc='Plasmid') plasmid_positive,countif(callable and orig and wrap)origin_positive,
 countif(callable and orig and used_ref)prior_reference
 from target_hits group by kid""",'tiers')
save(f"""select kid,{sizes('ty_')},countif(strain_rep)ty_strain_rep,countif(x.exposure='other_source' and not x.used_ref)ty_other,
 sum(1.0/n)filter(where y.named_species is not null)ty_species_sum
 from target_hits x join cohort y using(aid) left join stn s using(stratum,named_species)where callable and orig group by 1""",'ty')
# All-host background and non-excluding pool.
save("""select pid,aid,countif(orig)::int y,countif(orig and eligible)::int ye,countif(near1)::int y_near,
 countif(shifted)::int y_shift,countif(orig and q=2)::int y_exact,countif(orig and q>=1)::int y_strong
 from h where central='ordinary'and callable group by pid,aid""",'ordinary_by_assembly')
save("""select pid,sum(y)::int whole,countif(y>0)assemblies,sum(ye)::int safe_whole,sum(y_shift)::int whole_shift
 from ordinary_by_assembly group by 1""",'whole')
save("""select k.kid,y.aid,y.y,y.ye,y.y_near,y.y_shift,y.y_exact,y.y_strong from ordinary_by_assembly y
 join keys0 k using(pid)semi join hosts s on k.stratum=s.stratum and s.aid=y.aid""",'same_pool')
save("""select x.kid,sum(y)::bigint by_sites,countif(y>0)by_assemblies,count(distinct sid)filter(where y>0)by_strains,
 count(distinct named_species)filter(where y>0)by_species,count(distinct genus)filter(where y>0)by_genera,count(distinct project)filter(where y>0)by_projects,
 sum(y)filter(where sid is null)by_no_strain,sum(y)filter(where named_species is null)by_no_species,
 sum(y)filter(where genus is null)by_no_genus,sum(y)filter(where project is null)by_no_project,
 sum(y)filter(where strain_rep)by_strain_rep,sum(y)filter(where exposure='other_source')by_other,
 sum(y/n)filter(where named_species is not null) by_species_sum,sum(ye)::bigint safe_positive,sum(y_near)::bigint near_b,sum(y_shift)::bigint shift_b,
 sum(y_exact)::bigint exact_b,sum(y_strong)::bigint strong_b
 from same_pool x join cohort using(aid)join keys0 using(kid) left join sbn s using(stratum,named_species)group by 1""",'by0')
save("""select kid,exposure,sum(y) b_positive,sum(ye) safe_positive,countif(y>0)b_positive_assemblies,count(distinct sid) filter(where y>0)b_positive_strains,
 count(distinct named_species)filter(where y>0)b_positive_species,count(distinct genus)filter(where y>0)b_positive_genera,count(distinct project)filter(where y>0)b_positive_projects
 from same_pool x join cohort using(aid) group by 1,2 having sum(y)>0""",'b_exposure')
save(f"""select kid,x.exposure,{sizes('ty_')},countif(used_ref)reference_y from target_hits x join cohort c using(aid)where orig and callable group by 1,2""",'t_exposure')
save(f"""select * from (select stratum,exposure,{sizes('t_')},count(prior_ref) reference_n from targets where callable group by 1,2) a full join
 (select stratum,exposure,sum(ordinary) b_sites,sum(safe)safe_sites,count(*)b_assemblies,count(distinct sid)b_strains,
 count(distinct named_species)b_species,count(distinct genus)b_genera,count(distinct project)b_projects from hosts where ordinary>0 group by 1,2)b using(stratum,exposure)""",'exposure_den')
# Focal tier memberships include all matched and nested positive sites.
a=e("""select sum(ty_sites),(select count(*) from target_hits where callable and orig),sum(nt0)from ty join tiers using(kid)""").fetchone()
assert len(set(a))==1,a
b=e('select sum(by_sites),(select sum(y)from same_pool)from by0').fetchone()
assert b[0]==b[1]
print(now(),a,b)
put(D/'RATES.json',dict(utc=now(),target=a,ordinary=b,script=sha(__file__)))
