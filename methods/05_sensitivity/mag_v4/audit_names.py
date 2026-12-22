from common import *
from post import waitstage
waitstage('finish_ko');waitstage('extra_ko')
d=Path('s5/functional');d.mkdir(exist_ok=True)
c=db(5,13);e=c.execute
kfs=[str(f)for f in sorted(Path('s5').glob('annotation*/KOfam/t*/by_member.parquet'))]
assert len(kfs)==6
e(f"""create table ko as from read_parquet({kfs})""")
e("""create table req as select aa_sha256,tier from 's5/annotation/requests.parquet' union all select aa_sha256,tier from 's5/annotation_extra/requests.parquet'""")
e("""create table m as select r.*,a.tags,a.ko_pass as prior_ko,a.ko_conflict prior_multi,a.house,a.known,a.profiles historical_profiles,p.*exclude(aa_sha256),k.*exclude(aa_sha256),
 case when p.aa_sha256 is null and k.aa_sha256 is null then 'neither' when p.aa_sha256 is null then 'KO_only' when k.aa_sha256 is null then 'Pfam_only' else 'both' end coverage,
 case when a.ko_pass is null then 'no_prior_KO' when k.accepted_ko is null then 'no_current_pass'
 when list_sort(list_distinct(regexp_extract_all(a.ko_pass,'K[0-9]{5}')))=list_sort(string_split(k.accepted_ko,'|')) then 'same_set' when list_has_any(regexp_extract_all(a.ko_pass,'K[0-9]{5}'),string_split(k.accepted_ko,'|')) then 'partial_overlap' else 'disjoint' end prior_match
 from req r left join 's5/architecture/profiles.parquet'p using(aa_sha256) left join ko k using(aa_sha256) left join 's5/members/annot.parquet'a using(aa_sha256)""")
stats=e("""select count(*),count(distinct aa_sha256),count(architecture),count(accepted_ko),countif(n_ko>1),countif(coverage='neither'),countif(prior_match='disjoint')from m""").fetchone()
assert stats[:2]==(341705,341705),stats
print(now(),stats,flush=True)
if not (d/'members.parquet').exists():dump(c,'from m',d/'members.parquet')
if not (d/'coverage.tsv').exists():dump(c,"""select tier,count(*) aa,count(architecture) pfam,count(accepted_ko) ko,countif(coverage='both') both_pass,countif(coverage='neither')neither,
 countif(n_ko>1)multi_ko,countif(overlapping_domains>0)overlap_domains,countif(min_hmm_cov<0.5)short_domain,count(prior_ko)had_ko,countif(prior_match='same_set')same_ko,countif(prior_match='partial_overlap')partial_ko,countif(prior_match='disjoint') disjoint_ko,countif(prior_match='no_current_pass')lost_ko
 from m group by grouping sets ((tier),())order by 1""",d/'coverage.tsv')
e("""create table a as select *exclude(tier),1 t from 's5/annotation/evidence.parquet' union all select *,0 t from 's5/annotation_extra/controls.parquet'""")
assert e("select count(*)from a anti join m using(aa_sha256)").fetchone()[0]==0
dump(c,"""with ag as (select stratum,pid,t,relative_ORF,fid,same_strand,count(*) windows_observed,count(distinct a.aa_sha256) protein_sha,countif(partial<>'00')partial_orfs,
 countif(excluded=1) excluded_members,median(center_gap_bp)med_center_bp,median(adjacent_gap_bp)med_adjacent_bp,min(adjacent_gap_bp)min_gap,max(adjacent_gap_bp)max_gap,
 min(aa_len) min_aa,max(aa_len)max_aa,count(architecture) ga_pass,count(distinct architecture)architecture_n,
 count(accepted_ko) ko_pass,count(distinct accepted_ko) ko_set_n,countif(n_ko>1)multi_ko,countif(coverage='neither')no_model,
 countif(prior_match='disjoint')historic_disagreement,countif(min_hmm_cov<0.5)short_domain,countif(overlapping_domains>0)overlap_domains,
 min(min_hmm_cov)min_profile_coverage,case when ko_pass=count(*) and ko_set_n=1 and multi_ko=0 then min(accepted_ko||' '||accepted_defs) end uniform_ko,
 case when ga_pass=count(*) and architecture_n=1 then min(labels) end uniform_domain
 from a join m using(aa_sha256) group by 1,2,3,4,5,6)
 select ag.*,family_id,coalesce(uniform_ko||' 同源注释',uniform_domain||' 域架构',if(no_model=windows_observed,'未注释家族','匿名家族（成员注释不完整或不一致）')) member_name
 from ag join 's2/union/dict.parquet'using(fid)""",d/'positions.parquet')
e(f"create view x as from '{d}/positions.parquet'")
dump(c,"""select stratum,t,count(*) positions,sum(windows_observed) member_rows,sum(no_model)no_model,sum(multi_ko) multi_ko_rows,countif(ko_set_n>1)heterogeneous_ko,countif(architecture_n>1) heterogeneous_architecture,
 countif(uniform_ko is not null)uniform_ko,countif(uniform_domain is not null)uniform_domain,sum(partial_orfs)partial_rows from x group by 1,2 order by 1,2""",d/'position_summary.tsv')
dump(c,"""select x.*,a.aa_sha256,a.target,a.wid,a.neighbor_id,a.mag_key,a.study_id,a.center_gap_bp,a.adjacent_gap_bp,a.partial,a.aa_len,a.excluded,m.coverage,m.architecture,m.labels,m.positions_aa,m.prior_ko,m.prior_match,m.accepted_ko,m.accepted_defs from x join a using(pid,stratum,t,relative_ORF,fid,same_strand) join m using(aa_sha256) where pid in(__CA_PATTERN_001__,__CA_PATTERN_002__,__CA_PATTERN_003__,__CA_PATTERN_004__,__CA_PATTERN_005__,__CA_PATTERN_006__)order by pid,stratum,t desc,a.target,a.wid,relative_ORF""",d/'six_members.tsv')
e("create table titles(stratum varchar,cn varchar)")
c.executemany('insert into titles values(?,?)',[(k,v['label'])for k,v in load('CA_context_v4/inputs/design.json')['existing_class_mapping'].items()])
dump(c,"""with lines as (select pid,stratum,t,relative_ORF rel,if(relative_ORF>0,'+','')||relative_ORF||' '||member_name||' ['||family_id||'] '||if(same_strand=1,'→','←') txt from x
 union all select distinct pid,stratum,t,0,if(t=1,cn,'普通匹配中心')||' →'from x join titles using(stratum)),
 att as (select pid,stratum,t,countif(no_model>0) unknown_positions,countif(ko_set_n>1 or multi_ko>0) ambiguous_ko_positions,countif(architecture_n>1) multi_architecture_positions,countif(historic_disagreement>0) prior_ko_conflict_positions,countif(partial_orfs>0) partial_positions from x group by 1,2,3)
 select pid,stratum,t,string_agg(txt,' / ' order by rel) full_arrangement,att.*exclude(pid,stratum,t)
 from lines join att using(pid,stratum,t)group by all""",d/'titles.parquet')
b=e(f"""select count(distinct(pid,stratum)),count(*),countif(full_arrangement is null) from '{d}/titles.parquet'""").fetchone()
assert b[0]==544136 and b[2]==0
dump(c,f"""select t.*,s.pos_t,s.n_t,s.pos_b,s.n_b,s.delta_pp,s.bh,s.by_q from '{d}/titles.parquet't join 's5/fixed/book.parquet's using(pid,stratum) where pid in (__CA_PATTERN_001__,__CA_PATTERN_002__,__CA_PATTERN_003__,__CA_PATTERN_004__,__CA_PATTERN_005__,__CA_PATTERN_006__)order by 1,2,3 desc""",d/'six_titles.tsv')
put(d/'DONE.json',dict(utc=now(),members=stats,titles=b,rules='Member joins via AA SHA, single KO definition only if all actual copies pass with one identical accepted KO. Otherwise a fully shared GA architecture is stated as domain evidence; unresolved families retain SHA. Heterogeneity includes nonexclusive assignments; KO differences and overlapping models do not by themselves establish functional conflict. Target and ordinary roles separate.'))
