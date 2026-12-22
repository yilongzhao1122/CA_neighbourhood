from common import *
d=Path('s5/shared');d.mkdir(exist_ok=True)
def main():
 c=db(4,14);e=c.execute
 def tbl(n,query):
  path=d/(n+'.parquet')
  if not path.exists():dump(c,query,path)
  e(f"create view {n} as from '{path}'");print(now(),n,e(f"select count(*) from {n}").fetchone(),flush=True)
 e("create temp table cohort as select * from 's5/fixed/book.parquet' where repeated_classes>=2 and pos_t>=2")
 assert e("select count(*),count(distinct pid) from cohort").fetchone()==(712,353)
 e("create table sel as select distinct pid from cohort")
 tbl('observed',"""select v.*,a.labels,a.architecture,a.positions_aa,a.min_hmm_cov,k.accepted_ko,k.accepted_defs,ta.tags,ta.profiles,
 regexp_matches(lower(coalesce(k.accepted_defs,'')||' '||coalesce(a.labels,'')||' '||coalesce(ta.tags,'')),
 'transport|permease|symport|antiport|channel|porter|membrane|abc_tran|sbt|sulp|snf|mfs|ndhf|ndhd|bpd_transp|pst[abcs]|terc|bestrophin|mrp|cbi[qm]') as transport_label
 from 's5/annotation/evidence.parquet' v left join 's5/annotation/Pfam/t1/by_member.parquet' a using(aa_sha256)
 left join 's5/annotation/KOfam/t1/by_member.parquet' k using(aa_sha256)
 left join 's5/members/annot.parquet' ta using(aa_sha256)
 where tier=1""")
 tbl('summary_member',"""select pid,stratum,relative_ORF,fid,count(distinct aa_sha256) n_members,count(distinct aa_sha256)filter(where labels is not null) pfam_n,
 count(distinct aa_sha256)filter(where accepted_ko is not null) ko_n,
 count(distinct aa_sha256)filter(where transport_label) transport_n,
 count(distinct architecture) architectures,count(distinct accepted_ko) ko_variants,
 string_agg(distinct labels,' | ' order by labels) domain_names,string_agg(distinct accepted_ko,' | ' order by accepted_ko) ko,
 string_agg(distinct accepted_defs,' | ' order by accepted_defs) definitions,string_agg(distinct tags,' | ' order by tags) marker_tags,
 min(aa_len) min_len,max(aa_len) max_len,min(adjacent_gap_bp) min_gap,max(adjacent_gap_bp) max_gap,
 countif(partial<>'00') partial_n,countif(excluded=1) exclusion_n
 from observed group by 1,2,3,4""")
 tbl('shared',"""select c.*,z.* exclude(pid,stratum) from cohort c join (select pid,stratum,countif(transport_n>0) transport_components,
 countif(pfam_n=0) no_pfam,countif(architectures>1) mixed_arch,countif(exclusion_n>0) with_exclusions,countif(partial_n>0) with_partial,
 string_agg(relative_ORF||' '||coalesce(ko,domain_names,marker_tags,'?'),'; ' order by relative_ORF) predicted from summary_member group by 1,2)z using(pid,stratum)""")
 dump(c,"""select pid,stratum,arrangement,pos_t,n_t,pos_b,n_b,projects_t,genera_t,phyla_t,delta_pp,info,bh,by_q,transport_components,no_pfam,mixed_arch,with_exclusions,with_partial,predicted from shared order by pid,stratum""",d/'all_pairs.tsv')
 dump(c,"""with z as (select pid,string_agg(stratum,',' order by stratum) pair,
 min(pos_t) low_support,max(pos_t) high_support,min(transport_components) transport_min,max(transport_components) transport_max,max(with_exclusions) excl
 from shared group by 1) select pair,count(*) n,countif(transport_min>=1) at_least_one_each,countif(transport_min>=2) two_each,countif(excl>0) exclusion_risk,max(low_support) max_lesser_support from z group by 1 order by 2 desc""",d/'classes.tsv')
 # All assessed windows, both target and original same-MAG backgrounds, with no selective tag restriction.
 tbl('all_occurrences',"""select h.*,k.center_query_id,a.CA_class,a.CA_subgroup,a.aa_sha256,a.mag_key,a.genus,a.phylum,a.study_id,a.ord0,a.contig,a.strand,a.full_window,a.species_cluster,a.r70,a.r90 from 's2/union/hits.parquet' h semi join sel using(pid)
 join 's2/union/key.parquet' k using(wid) left join 's1/anchors.parquet' a on k.center_query_id=a.query_id""")
 tbl('all_CA',"""select pid,CA_class,count(distinct center_query_id) sites,count(distinct aa_sha256) proteins,count(distinct mag_key) mags,count(distinct study_id) projects,count(distinct species_cluster) clusters,count(distinct genus) genera,count(distinct phylum) phyla,countif(full_window) full_n from all_occurrences where CA_class is not null group by 1,2""")
 tbl('groups',"""with a as (select pid,list_sort(list(distinct wid)) wids from all_occurrences where CA_class is not null group by 1)
 select pid,sha256(array_to_string(wids,',')) set_id,len(wids) all_centers,count(*) over(partition by wids) identical_sets from a""")
 # Preserve both input definition and the member calls. A label match is a search index, not transport proof.
 dump(c,"""select pid,set_id,identical_sets,n_core,leftmost,rightmost,stratum,pos_t,n_t,pos_b,n_b,genera_t,projects_t,predicted,transport_components,with_exclusions,with_partial from shared join groups using(pid)
 where pid in (select pid from shared where transport_components>0) order by set_id,n_core desc,pid,stratum""",d/'transporter_review.tsv')
 put(d/'DONE.json',dict(utc=now(),n=353,groups=712,positive_sets=e("select count(distinct set_id) from groups").fetchone()[0],all_primary_asserted=e("select count(*) from shared").fetchone()[0],label_flag='search aid only, text matches alternate functions and non-membrane subunits also; does not filter catalogue',sha=digest(d/'all_pairs.tsv')))
if __name__=='__main__':main()
