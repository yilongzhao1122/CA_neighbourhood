from statlib import *
c,e,save=setup(12,42)
for f in ['MASTER','RATES','TESTS','REVERSE','NATIVE']:assert (D/(f+'.json')).is_file()
for n in 'denominators tiers ty by0 whole slot_review native_totals slot_totals native_counterexamples match_den effects multiplicity'.split():e(f"create view {n} as from '{D}/{n}.parquet'")
dcols='total missing_window t_sites t_assemblies t_strains t_species t_genera t_projects t_no_strain t_no_species t_no_genus t_no_project t_strain_rep_n t_other_n t_plasmids t_cross b_sites b_missing_window safe_sites b_assemblies b_strains b_species b_genera b_projects b_no_strain b_no_species b_no_genus b_no_project b_strain_rep_n b_other_n'.split()
def nums(a,fields,if0='true'):
 return ','.join(f'if({if0},coalesce({a}.{f},0)::bigint,null) as {f}'for f in fields)
units='sites assemblies strains species genera projects no_strain no_species no_genus no_project'.split()
tc=['ty_'+u for u in units]+['ty_strain_rep','ty_other']
bc=['by_'+u for u in units]+'by_strain_rep by_other safe_positive near_b shift_b exact_b strong_b'.split()
tiers='identical strong two_arms multiple near_count any_shift internal_indel only_near only_far only_gaps partial_positive plasmid_positive origin_positive prior_reference'.split()
rc=['r_'+u for u in units]+'ordinary_n gap_n pseudo_n unknown_n system_n ca_n opposed_n other_slots rep_slots'.split()
for n,type0 in [('a','design'),('b','comparable')]:
 e(f"create view {n}d as from match_den where subset_name='{type0}'")
 e(f"create view {n}e as from effects where subset_name='{type0}'")
def tests(x,p):
 return ','.join(f'{x}d.{f} as {p}_{f}'for f in ['nt','nb'])+','+','.join(f'if({x}d.nt>0,coalesce({x}e.{f},0),null) as {p}_{f}'for f in ['ty','by0','target_pct','control_pct','delta_pp','info'])+','+','.join(f'{x}e.{f} as {p}_{f}'for f in ['or_mle','ci_low','ci_high','interval_type','se_pp'])
save(f"""select k.*,{nums('d',dcols)},
 {nums('t',tc,'d.t_sites>0')},{nums('b',bc,'d.b_sites>0')},{nums('a',tiers,'d.t_sites>0')},
 if(d.t_sites>0,coalesce(ty_sites,0)/d.t_sites,null)as target_fraction,if(d.b_sites>0,coalesce(by_sites,0)/d.b_sites,null)as background_fraction,
 if(d.t_species>0,coalesce(t.ty_species_sum,0)/d.t_species,null)t_species_equal,if(d.b_species>0,coalesce(b.by_species_sum,0)/d.b_species,null)b_species_equal,
 coalesce(w.whole,0)as all_ordinary_positive,coalesce(w.safe_whole,0)as all_safe_positive,
 case when d.t_sites is null then 'no_callable_target'when coalesce(ty_sites,0)>0 then 'native'
 when coalesce(a.any_shift,0)>0 then 'shift_only' when coalesce(a.internal_indel,0)>0 then 'internal_gap_only'
 when coalesce(a.partial_positive,0)>0 then 'partial_only' else 'not_seen_in_callable' end verdict,
 case when d.b_sites is null then 'no_host_pool'when coalesce(w.whole,0)=0 then 'absent_in_all_callable_ordinary'
 when coalesce(b.by_sites,0)=0 then 'other_hosts_only' when coalesce(b.safe_positive,0)=0 then 'lost_after_exclusion'else 'pool_positive'end zero_audit
 from keys0 k left join denominators d using(stratum)left join tiers a using(kid)left join ty t using(kid)left join by0 b using(kid)left join whole w using(pid) order by kid""",'prevalence')
save(f"""select k.kid,{tests('a','paired')},{tests('b','comparable')},
 be.log_p,be.p,be.log_min,m.tests,m.log_bh,m.log_by,m.isolate_bh,m.isolate_by,
 case when k.mult_group is null then 'descriptive'when k.exclusion_risk then 'exclusion_risk'when bd.nt is null then 'no_comparable_group'
 when coalesce(be.info,0)=0 then 'no_informative_group'else 'conditional'end inference
 from keys0 k left join ad using(stratum)left join ae using(kid)left join bd using(stratum)left join be using(kid)left join multiplicity m using(kid)order by kid""",'inference')
save(f"""select k.kid,{nums('v',rc,'k.pid>0 or k.pid<=-10000')},
 if(v.r_sites>0,coalesce(z.r_sites,0),null)as same_class_n,
 if(v.r_sites>0,coalesce(z.r_sites,0)/v.r_sites,null)as same_class_fraction,
 s.r_sites shift_inclusive_slots,s.ca_n shift_inclusive_ca,s.ordinary_n shift_inclusive_ordinary,s.gap_n shift_inclusive_gap,
 r.potential,r.multi_slot,r.not_visible,r.undecided from keys0 k left join native_totals v using(pid)
 left join native_counterexamples z on z.pid=k.pid and z.occupant=k.code left join slot_totals s on s.pid=k.pid left join slot_review r on r.pid=k.pid order by k.kid""",'reverse_rates')
save("""select p.*,i.*exclude(kid),s.*exclude(kid) from prevalence p join inference i using(kid)join reverse_rates s using(kid)order by kid""",'per_pattern')
save("select *from per_pattern where key_level='union'order by panel,stratum",'per_question')
save("""select k.*,m.selected_because,m.pos_t,m.n_t,m.pos_b,m.n_b,m.projects_t,m.genera_t,m.phyla_t,m.by_q as mag_by,m.bh as mag_bh,m.primary_zero_state,m.primary_display,m.partner_hashes,m.household,m.unknowns
 from keys0 k join 'panel/candidate_manifest.parquet'm using(stratum,pid)where k.key_level in ('main','branch')order by k.kid""",'trace')
for label,query in [('per_question',"from per_question"),('panel_detail',"from per_pattern where panel is not null and key_level<>'direct' order by panel,pid,stratum"),
 ('direct',"select o.*,p.*exclude(pid,stratum)from 'panel/controls/direct.parquet'o join per_pattern p using(pid,stratum)")]:
 export(e,query,label)
a=e("""select count(*),count(distinct kid),sum(ty_sites),sum(by_sites),countif(t_sites<ty_sites or b_sites<by_sites),
 countif(ty_sites>0 and ty_sites!=nt0) from per_pattern left join tiers using(kid)""").fetchone()
print(a);assert a[0]==a[1]==load(D/'MASTER.json')['n']and a[2]==load(D/'RATES.json')['target'][0]and a[3]==load(D/'RATES.json')['ordinary'][0]and not any(a[4:])
print(e("select key_level,verdict,count(*)from per_pattern group by 1,2 order by 1,2").fetchall())
put(D/'PER_PATTERN.json',dict(utc=now(),checks=a,script=sha(__file__)))
