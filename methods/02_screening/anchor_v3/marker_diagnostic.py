from base import *
from collections import Counter
root=B/'context';F=root/'s3_families';A0=root/'analysis_input';de=B/'deliverables'
assert json.load(open(A0/'VERIFIED.json'))['passed']
assert not (de/'MARKER_DIAGNOSTIC.json').exists()
c=db(12);e=c.execute
e("""create table m as select * from 'deliverables/site_review.parquet' where strict_context""")
e("""create temp table allmarkers as select distinct family_tag tag from 'context/s3_families/AA_family_tags.parquet' where role='known_carbon_metal_marker'""")
nm=e("select count(*) from allmarkers").fetchone()[0];assert nm>=20
for ver,folder,windows in [('v1',O/'s3_families',W),('v3',F,A0)]:
 e(f"""create temp table {ver} as select window_id,mag_key,center_query_id,matched_anchor_locus_id as setid,is_anchor,CA_class as cl,CsoSCA_control_stratum special,main70_5 main,sensitivity90_5 sens,
 (nullif(trim(genus),'')is not null and nullif(trim(study_id),'')is not null)resolved from '{windows}/matched_center_windows.parquet'where analysis_layer='strict_CA'and CA_class in ('alpha','beta','gamma')""")
 e(f"""create temp table {ver}_hits as select n.window_id,t.family_tag tag,min(abs(relative_ORF)) dist,max(if(abs(relative_ORF)=1 and same_strand=1,1,0)) same_adj
 from '{folder}/neighbor_window_relations.parquet'n join '{folder}/AA_family_tags.parquet't using(aa_sha256) semi join {ver} w using(window_id)
 where t.role='known_carbon_metal_marker'group by all""")
e("""create temp table maj as select distinct p.window_id,t.family_tag tag from 'context/s3_families/window_family_presence.parquet'p join 'context/s3_families/family_marker_tags.parquet't using(family_id) where t.role='known_carbon_metal_marker' and t.family_tag_accepted""")
e("""create temp table raw as select coalesce(h.window_id,m.window_id)window_id,coalesce(h.tag,m.tag)tag,h.dist,h.same_adj,m.tag is not null majority from v3_hits h full join maj m using(window_id,tag)""")
e("""create temp table tags as select z.setid,z.mag_key,z.center_query_id,z.cl,z.special,z.main,z.sens,z.resolved,m.GUNC_status,m.block_n,m.strict_deconflicted,m.member_call,m.result,m.gamma_multiblock,m.genus,m.phylum,m.study_id,
 v.setid is not null prev_matched,coalesce(v.resolved,false)prev_resolved,w.same_control_set
 from v3 z join m on z.mag_key=m.mag_key and z.center_query_id=m.query_id
 left join v1 v on v.mag_key=z.mag_key and v.center_query_id=z.center_query_id and v.is_anchor=1
 left join 'deliverables/window_changes.parquet'w on w.mag_key=z.mag_key and w.query_id=z.center_query_id where z.is_anchor=1""")
assert e('select count(*)=21772 and count(distinct setid)=21772 from tags').fetchone()[0]
e("""create temp table w3 as select q.*,z.window_id,z.is_anchor from tags q join v3 z using(setid)""")
e("""create temp table strata as select quality,scope,stratum,x.window_id,x.is_anchor,x.genus,x.phylum,x.study_id,x.mag_key from w3 x
 cross join (values ('70/5'),('90/5')) l(quality) cross join (values('alpha'),('beta'),('gamma'),('CsoSCA')) st(stratum)
 cross join (values('all_matched'),('primary'),('paired_v1'),('new_or_newly_resolved'),('same_five'),('no_direct_conflict'),('beta_two_nonhydro'),('gamma_multiple'),('gamma_one'),('GUNC_assessed'),('GUNC_unflagged'),('GUNC_unknown')) sc(scope)
 where ((quality='70/5' and main=1)or(quality='90/5'and sens=1))
 and (cl=stratum or(stratum='CsoSCA'and special=1))
 and (scope='all_matched'or(resolved and case scope
 when 'primary'then true when 'paired_v1'then prev_resolved when 'new_or_newly_resolved'then not prev_resolved when 'same_five'then prev_resolved and same_control_set
 when 'no_direct_conflict'then cl='beta' and strict_deconflicted
 when 'beta_two_nonhydro'then cl='beta'and member_call='two_nonhydro'
 when 'gamma_multiple'then cl='gamma' and gamma_multiblock when 'gamma_one'then cl='gamma'and not gamma_multiblock
 when 'GUNC_assessed'then GUNC_status<>'unknown'when 'GUNC_unflagged'then GUNC_status='tested_not_flagged'when 'GUNC_unknown'then GUNC_status='unknown'else false end))""")
e("""create temp table den as select quality,scope,stratum,is_anchor,count(*)n,count(distinct mag_key)mags,count(distinct genus)genera,count(distinct study_id)projects from strata group by all""")
e("""create temp table num as select quality,scope,stratum,is_anchor,tag,count(dist)aa_positive,countif(dist=1)adjacent,countif(same_adj=1)same_adj,countif(majority)majority_positive,count(distinct genus)filter(where majority)positive_genera,count(distinct phylum)filter(where majority)positive_phyla from strata join raw using(window_id)group by all""")
e("""create temp table res as select d.*,k.tag,coalesce(aa_positive,0)raw_positive,coalesce(adjacent,0)adjacent,coalesce(same_adj,0)same_direction_adjacent,coalesce(majority_positive,0)family_positive,coalesce(positive_genera,0)positive_genera,coalesce(positive_phyla,0)positive_phyla
 from den d cross join allmarkers k left join num using(quality,scope,stratum,is_anchor,tag)""")
e("""create temp table rates as select x.quality,x.stratum,x.scope,x.tag,x.n anchors,y.n controls,x.mags,x.genera,x.projects,x.raw_positive raw_a,y.raw_positive raw_c,x.adjacent adjacent_a,y.adjacent adjacent_c,x.same_direction_adjacent same_a,y.same_direction_adjacent same_c,x.family_positive family_a,y.family_positive family_c,x.positive_genera,x.positive_phyla,
 100*(x.raw_positive/x.n-y.raw_positive/y.n) raw_difference_pp,100*(x.family_positive/x.n-y.family_positive/y.n) family_difference_pp
 from res x join res y using(quality,stratum,scope,tag)where x.is_anchor=1 and y.is_anchor=0""")
assert e('select count(*)from rates where controls<>5*anchors').fetchone()[0]==0
dump(c,"select * from rates order by 1,2,3,4",'deliverables/known_marker_rates.tsv')
# Pair windows across versions by exact MAG, ORF and orientation; window IDs can be regenerated.
e("""create temp table common as select x.cl,x.setid,x.main,x.sens,x.prev_resolved,x.resolved,x.same_control_set,x.is_anchor,x.window_id new_win,y.window_id old_win
 from w3 x join v3 a using(window_id) join v1 y on x.mag_key=y.mag_key and a.center_query_id=y.center_query_id and a.is_anchor=y.is_anchor
 join v1 b on b.mag_key=x.mag_key and b.center_query_id=x.center_query_id and b.is_anchor=1 and b.setid=y.setid""")
err=e("""select count(*)from (select new_win,old_win,tag from common join v1_hits on window_id=old_win except select new_win,old_win,tag from common join v3_hits on window_id=new_win)""").fetchone()[0]
err2=e("""select count(*)from (select new_win,old_win,tag from common join v3_hits on window_id=new_win except select new_win,old_win,tag from common join v1_hits on window_id=old_win)""").fetchone()[0]
base=e("select count(*),countif(is_anchor=1),countif(is_anchor=0),countif(same_control_set and is_anchor=1) from common").fetchone()
put(de/'MARKER_DIAGNOSTIC.json',dict(utc=now(),tags=nm,paired=base[0],paired_anchors=base[1],paired_controls=base[2],same_five=base[3],missing_raw=err,added_raw=err2,definition='One count per window per tag, including raw and >=50% family tags. Paired key includes the original anchor and window center. Not individual-family significance. Only predeclared known tags included.'))
print(base,err,err2);print(e("""select stratum,scope,tag,anchors,raw_a,raw_c,family_a,family_c,round(family_difference_pp,3) from rates where quality='70/5'and ((stratum='beta'and tag='CynS'and scope in ('primary','no_direct_conflict','beta_two_nonhydro','paired_v1','GUNC_assessed','GUNC_unflagged'))or(stratum='gamma'and tag='SulP'and scope in ('primary','gamma_multiple','gamma_one')))order by 1,2""").fetchall())

