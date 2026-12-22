from common import *
d=Path('s5/controls');d.mkdir(exist_ok=True)
def main():
 c=db(4,11);e=c.execute
 e("create view x as from 's2/union/index.parquet'")
 e("create view n as from 's1/original_neighbors.parquet'")
 e("create view a as from 's1/anchors.parquet'")
 e("""create table marker as select v.window_id,relative_ORF,v.query_id neighbor,same_strand,v.center_gap_bp,
 v.aa_sha256,v.family_id as orig_cluster,f.family_id as current_cluster,v.accessions
 from n v join 's2/dictionary/union/members.parquet' f using(aa_sha256)
 where same_strand=1 and ((relative_ORF=1 and contains(accessions,'PF05982')) or (relative_ORF=2 and contains(accessions,'PF00543')))""")
 e("""create table hit as select p.window_id,p.neighbor as gene1,q.neighbor as gene2,p.aa_sha256 as sha1,q.aa_sha256 as sha2,p.orig_cluster as old1,q.orig_cluster as old2,p.current_cluster as new1,q.current_cluster as new2,p.center_gap_bp gap1,q.center_gap_bp gap2
 from (from marker where relative_ORF=1) p join (from marker where relative_ORF=2) q using(window_id)""")
 e("""create table sets0 as select 'v31' scope0,window_id from x join a using(query_id) where comparable70 and a.CA_class='beta'
 union all select 'all_70',window_id from x join a using(query_id) where a.main70_5 and a.CA_class='beta'
 union all select 'primary_70',x.window_id from x join 's3/union/primary/class/membership.parquet' c on x.query_id=c.target and x.wid=c.wid where stratum='beta'
 union all select 'quality_90',x.window_id from x join 's3/union/quality90/class/membership.parquet' c on x.query_id=c.target and x.wid=c.wid where stratum='beta'""")
 e("""create table calls as select w.scope0,x.window_id,x.center_query_id,x.is_anchor,x.mag_key,x.wid,x.genus,x.phylum,x.study_id,h.* exclude(window_id),h.gene1 is not null as has_both
 from sets0 w join x using(window_id) left join hit h using(window_id)""")
 dump(c,"from calls",d/'sbtA_pii.parquet')
 q="""select scope0,is_anchor,count(*) windows_n,countif(has_both) positive,count(distinct mag_key)filter(has_both)mags,
 count(distinct old1) old1_clusters,count(distinct old2) old2_clusters,count(distinct (old1,old2))filter(has_both) old_combinations,
 count(distinct new1)new1_clusters,count(distinct new2)new2_clusters,count(distinct (new1,new2))filter(has_both) new_combinations from calls group by 1,2 order by 1,2"""
 dump(c,q,d/'sbtA_pii.tsv');res=dicts(e(q))
 assert [(r['windows_n'],r['positive'])for r in res if r['scope0']=='v31']==[(79680,1),(15936,198)]
 dump(c,"""with k as(select * from 's5/fixed/tokens.parquet' where rel=1 and orientation=1),
   j as(select k.pid,k.fid as f1,t.fid as f2 from k join 's5/fixed/tokens.parquet' t using(pid) join 's5/fixed/book.parquet' b using(pid) where t.rel=2 and t.orientation=1 and stratum='beta' and n_core=2),
   a as(select j.pid,u.family_id new1,v.family_id new2 from j join 's2/union/dict.parquet' u on u.fid=f1 join 's2/union/dict.parquet' v on v.fid=f2)
   select z.*,a.pid,b.pos_t,b.pos_b,b.n_t,b.n_b,b.bh,b.by_q,b.info from calls z left join a using(new1,new2) left join (from 's5/fixed/book.parquet' where stratum='beta') b using(pid) where has_both""",d/'sbtA_anonymous.parquet')
 dump(c,f"""select scope0,is_anchor,pid,new1,new2,count(*) marker_windows,any_value(pos_t) anonymous_pos_t,any_value(pos_b) anonymous_pos_b,any_value(bh) bh,any_value(by_q) by_q
 from '{d}/sbtA_anonymous.parquet' group by 1,2,3,4,5 order by 1,2,6 desc""",d/'sbtA_link.tsv')
 # Complete post hoc marker controls. Preserve a separate denominator of windows with the original protein evidence.
 dump(c,"""with k as(select n.window_id,unnest(string_split(orf_tags,';')) tag0 from n where orf_tags is not null)
 select CA_class,is_anchor,tag0,count(distinct x.window_id)positive from x join k using(window_id) group by 1,2,3 order by 1,2,3""",d/'historical_tags.tsv')
 put(d/'DONE.json',dict(utc=now(),title='β-CA → SbtA 样蛋白 → PII 样蛋白',marker1='PF05982 at +1, same strand',marker2='PF00543 at +2, same strand',membership=res,explanation='Full old ORF tag inventory (not the separate Ndh panel); anonymous key includes exact signed positions, so marker and cluster calls can differ. The old 312-fragment review is not pooled.'))
if __name__=='__main__':main()
