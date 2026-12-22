from base import *
import fcntl
out=J/'windows'
lk=open(out/'build.lock','a');fcntl.flock(lk,fcntl.LOCK_EX|fcntl.LOCK_NB)
assert not(out/'WINDOWS.json').exists()
c=db(10);e=c.execute
e(f"""create view tax as select distinct mag_key,new_genus,new_phylum from {tsv(A3/'taxonomy_delta.tsv')}""")
e("""create view z as select i.*replace(coalesce(i.genus,t.new_genus)as genus,coalesce(i.phylum,t.new_phylum)as phylum) from 'windows/finish/inputs.parquet'i left join tax t using(mag_key)""")
e("create view y as from 'history/retained.parquet'")
e("create view match0 as from 'windows/*/match.parquet'")
e(f"""create view old_f as select locus_id,feasible_control_centers as prior_feasible from '{F}/unmatched_anchor_sets.parquet'""")
e("""create table f0 as with m as (select matched_anchor_locus_id, count(y.window_id) as prior_pairs,countif(f.center_query_id<>y.center_query_id) as changed_order,countif(f.center_query_id not in (select y2.center_query_id from y y2 where y2.matched_anchor_locus_id=f.matched_anchor_locus_id)) as changed_center from 'windows/*/centers.parquet'f left join y using(window_id,matched_anchor_locus_id)group by 1)
 select z.*,z.r70::int main70_5,z.r90::int sensitivity90_5,
 case when todo='reuse'then true else coalesce(mq.matched='1',false)end paired,
 case when todo='reuse'then 'retained' when todo='match' and prior_pairs>0 then case when mq.matched!='1'then 'lost_after_repair'when changed_center>0 then 'rematched' when changed_order>0 then 'same_controls_reordered'else 'same_controls' end else coalesce(mq.reason,todo) end comparison,
 coalesce(mq.feasible::int,prior_feasible::int)feasible,prior_pairs,changed_center,
 nullif(trim(z.genus),'')is not null and nullif(trim(z.study_id),'')is not null as resolved,
 case when z.GUNC_evaluable then case when z.GUNC_sensitivity_flag then 'flagged' else 'tested_not_flagged'end when quality_70_5 then 'unknown'else 'out_of_scope'end as GUNC_status
 from z left join match0 mq on mq.anchor_query=z.query_id left join m on m.matched_anchor_locus_id=z.locus_id left join old_f on z.locus_id=old_f.locus_id""")
assert e("select count(*),count(distinct query_id)from f0").fetchone()==(149664,149664)
assert not e("select count(*)from f0 where todo='old_unmatched'and feasible is null").fetchone()[0]
dump(c,"""select f.*,s.diagnostic_support,s.gamma_robust,s.gamma_multiblock,f.analysis_layer='strict_CA'as strict_deconflicted,
 i.ty_micah,i.tyhs_micah,i.dual_uncertain,i.reclassified_domain,i.strict4,i.accepted as lcip_accepted,
 t.old_ok,t.old_conflict,t.remapped,t.remap_conflict,t.theta_consistent,t.theta_ND,cu.cup_type,
 case when f.analysis_layer='strict_CA'then 'primary'when f.analysis_layer='hydrolase_negative'then 'control' else 'exploratory'end use_in_analysis
 from f0 f left join 'inputs/main.parquet's using(query_id)left join 'results/lcip.parquet'i using(query_id) left join 'results/chc_sites.parquet't using(query_id)left join 'results/cup_domains.parquet'cu using(query_id)""",'windows/anchors.parquet')
print('anchors',now(),e("select comparison,count(*)from f0 group by 1").fetchall())
dump(c,"""select *from 'windows/anchors.parquet' where prior_pairs>0""",'results/repair.tsv')
e("""create table cent as select window_id,matched_anchor_locus_id,center_locus_id,center_query_id,y.mag_key,y.contig,center_start,center_end,center_strand,center_AA_length,edge_distance_bp,is_anchor,null::varchar center_hash,null::int center_ord from y semi join (select locus_id from f0 where todo='reuse')b on y.matched_anchor_locus_id=b.locus_id
 union all select window_id,matched_anchor_locus_id,center_locus_id,center_query_id,mag_key,contig,center_start::bigint,center_end::bigint,center_strand,center_AA_length::int,edge_distance_bp::bigint,is_anchor::int,center_hash,center_ord::int from 'windows/*/centers.parquet'""")
dump(c,f"""select r.*exclude(center_hash,center_ord),coalesce(r.center_hash,case when r.is_anchor=1 then a.aa_sha256 end)center_hash,coalesce(r.center_ord,case when r.is_anchor=1 then a.ord0 end)center_ord,a.*exclude(locus_id,contig,mag_key,cds_from,cds_to,partial,strand,aa_len,aa_sha256),a.aa_sha256 as center_anchor_aa,g.species_cluster_size,g.species_cluster_size_sensitivity90_5,g.source_catalogue,g.study_project_evidence_route,g.study_registration_status,g.completeness,g.contamination,g.genome_id
 from cent r join 'windows/anchors.parquet'a on r.matched_anchor_locus_id=a.locus_id join '{W}/MAG_quality_taxonomy_species.parquet'g on r.mag_key=g.mag_key""",'windows/centers.parquet')
e("create view w as from 'windows/centers.parquet'")
dump(c,"select *from w where paired",'windows/paired.parquet')
print(now(),e("select paired,full_window,count(*),count(distinct window_id),countif(is_anchor=1) from w group by all").fetchall())
bad=e("""select count(*)from (select matched_anchor_locus_id from w group by 1 having count(*)<>count(distinct center_query_id) or count(*)<>case when bool_or(paired)then 6 else 1 end or countif(is_anchor=1)<>1 or count(distinct mag_key)<>1 or count(distinct center_strand)<>1)""").fetchone()[0]
assert not bad,bad
assert not e("""select count(*)from w a join w b using(matched_anchor_locus_id)where a.is_anchor=1 and b.is_anchor=0 and (5*b.center_AA_length not between 4*a.center_AA_length and 6*a.center_AA_length or 5*b.edge_distance_bp not between 4*a.edge_distance_bp and 6*a.edge_distance_bp)""").fetchone()[0]
dump(c,"""select cohort,analysis_layer,CA_class,count(*) as loci,count(distinct aa_sha256)aa,countif(rep)representative,countif(rep and full_window)full_windows,countif(rep and paired)matched_sets,countif(rep and paired and resolved)comparable,count(distinct mag_key)filter(where rep and paired and resolved)as mags,count(distinct genus)filter(where rep and paired and resolved) as genera,count(distinct phylum)filter(where rep and paired and resolved) as phyla,count(distinct study_id)filter(where rep and paired and resolved)projects from (select *, '70' as cohort,r70 as rep from f0 union all select *,'90',r90 from f0) group by all order by 1,2,3""",'results/flow.tsv')
if not(out/'current_neighbors.parquet').exists():
 dump(c,"""with ng as (select r.window_id,r.neighbor_locus_id,r.query_id,r.mag_key,r.contig,r.aa_sha256,r.aa_length::int aa_length,r.relative_ORF::int as genomic_offset,r.neighbor_start::int neighbor_start,r.neighbor_end::int neighbor_end,r.neighbor_strand,r.same_strand::int same_strand,r.intergenic_gap_bp::int center_gap_bp,r.partial,w.center_strand,w.center_start,w.center_end,w.center_query_id,w.matched_anchor_locus_id,w.paired,w.is_anchor,w.full_window from 'windows/current_raw.parquet' r join w using(window_id)),
 u as (select *,genomic_offset*case when center_strand='-'then -1 else 1 end as relative_ORF,case when genomic_offset>0 then neighbor_start-coalesce(lag(neighbor_end)over(partition by window_id,genomic_offset>0 order by genomic_offset),center_end)-1 else coalesce(lead(neighbor_start)over(partition by window_id,genomic_offset>0 order by genomic_offset),center_start)-neighbor_end-1 end as adjacent_gap_bp from ng)
 select *from u""",'windows/current_neighbors.parquet')
e("create view n as from 'windows/current_neighbors.parquet'")
bad=e("""select count(*)from (select w.window_id,any_value(w.full_window)f,count(n.query_id)ct,count(distinct n.relative_ORF) ords,countif(n.query_id=w.center_query_id or n.contig!=w.contig or n.mag_key!=w.mag_key or n.relative_ORF=0 or abs(n.relative_ORF)>10 or n.same_strand!=(n.neighbor_strand=w.center_strand)::int)errors from w left join n using(window_id)group by w.window_id having errors>0 or (f and ct<>20)or ct!=ords or (not f and ct>=20))""").fetchone()[0];assert not bad,bad
summary=dict(utc=now(),n=e("select count(*) from w").fetchone()[0],positions=e("select count(*)from n").fetchone()[0],reps=e("select count(*)from f0 where r70 or r90").fetchone()[0],comparisons=e("select comparison,count(*)from f0 group by 1").fetchall(),controls=e("select count(*),count(distinct center_query_id)from w where is_anchor=0").fetchone(),flow=list(rows('results/flow.tsv')))
put(out/'WINDOWS.json',summary);print(Path('results/flow.tsv').read_text()[:900])

