from common import *
c=db(4,10);e=c.execute
d=Path('s5/controls')
e(f"""create table h as select *,split_part(historical_beta_locus_id,':',2) ca,split_part(historical_SbtA_locus_id,':',2) p1,split_part(historical_PII_locus_id,':',2) p2
 from read_csv('{D}/legacy312.tsv',all_varchar=true,delim='\t',header=true)""")
e("""create table observed as select l.center_query_id ca,l.neighbor_id obs1,r.neighbor_id obs2,l.same_strand s1,r.same_strand s2,l.aa_sha256 sha1,r.aa_sha256 sha2,l.fid fid1,r.fid fid2,l.adjacent_gap_bp gap1,r.adjacent_gap_bp gap2
 from 's5/members/local.parquet' l join 's5/members/local.parquet' r using(wid) semi join h on h.ca=l.center_query_id where l.relative_ORF=1 and r.relative_ORF=2""")
dump(c,"""with z as (select center_query_id ca,max(has_both::int)filter(where scope0='quality_90')quality90,max(has_both::int)filter(where scope0='primary_70')main_call,
 max(has_both::int)filter(where scope0='v31') old_call,max(has_both::int)filter(where scope0='all_70')any70 from 's5/controls/sbtA_pii.parquet' where is_anchor group by 1)
 select h.segment_id,h.ca,h.p1,h.p2,h.comparison previous_call,h.v31_class,h.v31_layer,h.beta_order,h.main70_5_current_native_triplet old_native,
 a.CA_class,a.strand,a.r70,a.paired,a.full_window,a.contig,a.mag_key,a.aa_sha256,a.GUNC_status,a.study_id,o.*exclude(ca),z.* exclude(ca),case when a.query_id is null then 'outside_frozen_sites' when a.CA_class<>'beta' then 'different_class' when obs1 is null then 'not_visible' when p1<>obs1 or p2<>obs2 or s1<>1 or s2<>1 then 'position_or_strand_disagreement' else 'identical_loci_same_order' end mapping_status
 from h left join observed o using(ca) left join z using(ca) left join 's1/anchors.parquet' a on a.query_id=h.ca order by 1""",d/'legacy312.tsv')
a=e(f"""create view segments as from read_csv('{d}/legacy312.tsv',delim='\t',header=true,nullstr='NA')""")
assert e('select count(*) from segments').fetchone()[0]==312
dump(c,"""select mapping_status,previous_call,count(*) segments,count(distinct ca)unique_ca,countif(old_call=1)legacy_comparable,countif(main_call=1)primary_retained,countif(quality90=1)q90_retained from segments group by grouping sets((mapping_status,previous_call),())order by 1,2""",d/'legacy312_summary.tsv')
print(now(),'legacy complete',flush=True)
e(f"""create table win as select window_id,mag_key,center_query_id,is_anchor::int t,matched_anchor_locus_id grp,genus,study_id from '{D}/windows_v31.parquet' where paired and analysis_layer='hydrolase_negative' and main70_5=1""")
e(f"""create table h0 as select w.*,n.query_id,n.relative_ORF rel,n.same_strand,n.aa_sha256,n.family_id prior_fid,n.accessions,n.orf_tags
 from win w join '{D}/neighbors_v31.parquet' n using(window_id)""")
e("""create table x as select h0.*,f.family_id,d.fid from h0 left join 's2/dictionary/union/members.parquet' f using(aa_sha256) left join 's2/union/dict.parquet' d using(family_id)""")
assert e("select count(*),count(distinct (window_id,rel)) from x").fetchone()==(66360,66360)
dump(c,'from x',d/'hydrolase_aux.parquet')
dump(c,"""select t,count(distinct window_id) windows_n,count(distinct mag_key)mags,count(*)members,count(fid)assigned,count(distinct fid)families from x group by 1""",d/'hydrolase_coverage.tsv')
e("""create table masks as select window_id,t,sum(if(fid is null,0,1<<(if(rel<0,rel+10,rel+9))))::int mapped_mask from x group by 1,2""")
e("""create table f as select pid,pos_t,pos_b,n_t,n_b,n_core,bh,by_q,mask from 's5/fixed/book.parquet' b join (select distinct pid,mask from 's5/relations/set1.parquet')s using(pid) where stratum='beta'""")
e("""create table den as select mask,countif(t=1) ht,countif(t=0)hb from masks cross join (select distinct mask from f) where (mask & mapped_mask)=mask group by 1""")
e("""create table occ as with z as (select f.pid,n_core,window_id,x.t from 's5/fixed/tokens.parquet' b join f using(pid) join x using(rel,fid) where b.orientation=if(x.same_strand=1,1,-1) group by 1,2,3,4 having count(*)=n_core)
 select pid,sum(t)::int hx,sum(1-t)::int hy from z group by 1""")
dump(c,"""select f.*,coalesce(ht,0)hyd_t,coalesce(hb,0)hyd_b,coalesce(hx,0)positive_hyd_t,coalesce(hy,0)positive_hyd_b from f left join den using(mask)left join occ using(pid)""",d/'hydrolase_fixed.parquet')
dump(c,f"""select count(*) hypotheses,countif(hyd_t=0)missing_all,countif(positive_hyd_t>0) any_control_center,countif(positive_hyd_t>0 and pos_t>=2) shared_with_repeated_beta,countif(positive_hyd_t>0 and bh<=0.05) shared_with_BH from '{d}/hydrolase_fixed.parquet'""",d/'hydrolase_summary.tsv')
dump(c,"""select k.stratum,k.kind,coalesce(n.prior_house>0,false) house,coalesce(n.prior_marker>0,false) marker,count(*) n,countif(k.bh<=0.05)bh05,countif(k.by_q<=0.05)by05,countif(k.bh<=0.01)bh01,countif(k.bh<=0.01 and k.genera_t>=5 and k.phyla_t>=3)old_breadth from (from 's3/union/primary/class/single.parquet' union all from 's3/union/primary/class/fixed.parquet')k join 's5/primary_names/part_*.parquet'n using(pid,stratum) group by 1,2,3,4 order by 1,2,3,4""",d/'historical_flags.tsv')
put(d/'CONTROL_TRACE.json',dict(utc=now(),legacy_sha=digest(D/'legacy312.tsv'),scope='Auxiliary, historical, no statistical pooling. CS2/COS hydrolase controls are comparison labels only. Original 70/5 complete paired groups before disjoint selection. Require complete SHA assignment at every required position for comparison. House and marker flag positive when any member of the anonymous family carries the existing flag.'))
