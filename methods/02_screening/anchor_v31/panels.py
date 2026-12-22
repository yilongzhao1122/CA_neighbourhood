from base import *
d=J/'delivery';c=db(12);e=c.execute
e("create table u as from 'results/complete_pairs.parquet'")
e("create view n as from 'results/window_neighbors.parquet'")
e("create view r as from 's6/relations.parquet'")
dump(c,"""with p as (select r.fid,r.window_id,r.neighbor_locus_id,r.is_anchor,r.relative_ORF,r.center_gap_bp,r.study_id,r.phylum,r.genus,r.mag_key,r.CA_class,bool_and(n.same_strand=1)all_same,max(n.adjacent_gap_bp)max_step,count(*)steps from r join n on r.window_id=n.window_id and r.relative_ORF*n.relative_ORF>0 and abs(n.relative_ORF)<=abs(r.relative_ORF)group by all)select *,all_same and max_step<100 as tight100,all_same and max_step<200 as possible200 from p order by fid,window_id,relative_ORF""",'delivery/operon.tsv')
dump(c,"""select a.fid first_family,b.fid second_family,count(distinct a.window_id)windows,count(distinct a.study_id)projects,count(distinct a.genus)genera from r a join r b using(window_id) where a.is_anchor=1 and a.fid<b.fid group by 1,2 order by 3 desc""",'delivery/cooccurrence.tsv')
e("""create table ex as select fid as panel,example as row_id,role,window_id,neighbor_locus_id focus_locus from 's7/examples.parquet'""")
# Representative and counterexample, selected by stable keys after stratification.
for pattern,cls in [('beta_order','beta'),('daba_order','DabA')]:
 for j,cond in enumerate([f'{pattern}and is_anchor=1',f'not {pattern}and is_anchor=1',f'{pattern} and is_anchor=0']):
  cond=cond.replace('orderand','order and')
  e(f"""insert into ex select 'order_{cls}',{j*5}+row_number()over(order by window_id),'{['positive','absence','background_hit'][j]}',window_id,NULL from(select window_id from 'order/flags.parquet'where CA_class='{cls}' and main70_5=1 and paired and resolved and {cond} qualify row_number()over(partition by phylum order by window_id)=1 order by window_id limit {4 if j==0 else 1})""")
e("""insert into ex with a as (select case when CA_class='CupAB' then cup_type when CA_class='beta' and CsoSCA_control_stratum=1 then 'CsoSCA'else CA_class end cls,window_id from u where is_anchor=1 and main70_5=1 and resolved and analysis_layer in ('strict_CA','complex','special')qualify row_number()over(partition by cls order by window_id)=1)
 select 'atlas',row_number()over(order by cls),cls,window_id,NULL from a""")
e("""insert into ex select 'theta_all',row_number()over(order by is_anchor desc,phylum,genus,window_id),if(is_anchor=1,'positive','background_hit'),window_id,neighbor_locus_id from r where fid='ec53a9947218'""")
e("""create table g as select x.*,u.center_query_id,u.CA_class,u.mag_key,u.contig,u.genus,u.phylum,u.study_id,u.center_strand,u.center_start,u.center_end,u.is_anchor,u.cup_type from ex x join u using(window_id)""")
dump(c,"""select g.*,n.relative_ORF,n.query_id,n.neighbor_start,n.neighbor_end,n.neighbor_strand,n.center_gap_bp,n.adjacent_gap_bp,n.family_id,n.accessions,n.orf_tags,n.aa_sha256,n.neighbor_locus_id=g.focus_locus chosen from g join n using(window_id)order by panel,row_id,relative_ORF""",'delivery/plot_data.tsv')
dump(c,"""select r.window_id,r.fid,r.aa_sha256,r.CA_class,r.relative_ORF,r.same_strand,r.neighbor_locus_id,r.center_gap_bp,r.adjacent_gap_bp,r.study_id,r.genus,r.phylum,r.is_anchor,a.v3_sites,a.remapped,a.theta_consistent,a.theta_ND,a.old_conflict,a.CA_subgroup from r join 'delivery/anchors_v31.parquet'a on r.matched_anchor_locus_id=a.locus_id where fid='ec53a9947218' order by r.is_anchor desc,phylum,genus""".replace('desc,phylum,genus','desc,r.phylum,r.genus'),'delivery/theta_bestrophin.tsv')
dump(c,"""select r.fid,r.window_id,r.is_anchor,r.neighbor_locus_id,r.relative_ORF,n.query_id as other_id,n.relative_ORF as other_ord,n.same_strand,n.aa_sha256,n.family_id,n.accessions,n.orf_tags from r join n using(window_id)where r.is_anchor=1 and r.fid in ('634beb91b406','4d52781a7b2d','ec53a9947218','0240e79ac000','efb27e148f0a')""",'delivery/supporting_contexts.tsv')
print(e("select count(*)from ex").fetchone())
put(d/'PANELS.json',dict(utc=now(),panels=e("select panel,count(*)from ex group by 1").fetchall()))

