from common import *
def main():
 u=Path('s2/union');d=Path('s5/inventory');d.mkdir(parents=True,exist_ok=True)
 parts=d/'part';parts.mkdir(exist_ok=True)
 m=load(u/'FREEZE.json');assert m['annotation_invariance']
 c=db(5,18);e=c.execute
 e("""create table a as select wid,query_id,CA_class stratum,mag_key,aa_sha256,study_id,species_cluster,genus,phylum,ord0,n_after,r70,r90,main70_5,
 least(ord0,10) l0,least(n_after,10) r0,if(strand='+',l0,r0) ll,if(strand='+',r0,l0) rr from 's1/anchors.parquet' join 's2/union/key.parquet' on query_id=center_query_id""")
 assert e("select count(*),count(distinct wid),countif(ll=10 and rr=10) from a").fetchone()==(110679,110679,37830)
 e("create table den as select stratum,l,r,count(*) eligible,count(distinct mag_key) eligible_mags,countif(r70::bool) eligible70,countif(r90::bool) eligible90 from a cross join range(11) x(l) cross join range(11) y(r) where ll>=l and rr>=r group by 1,2,3")
 dump(c,'from den order by 1,2,3',d/'observability.tsv')
 e("create view pat as from 's2/union/patterns.parquet'")
 e("create view hit as from 's2/union/hits.parquet'")
 for lo in range(1,m['n_patterns']+1,1500000):
  hi=min(lo+1499999,m['n_patterns']);f=parts/f'p{lo:09}.parquet'
  if f.exists():continue
  # For freely located or insertion-tolerant signatures absence is assessed only on complete windows. Local observations remain catalogued.
  q=f"""with h as (select distinct pid,wid from hit where pid between {lo} and {hi}),
  x as (select pid,kind,mask,bit_count(mask) size_n,
  if(kind in(2,3,4),case when (mask&1023)=0 then 0 else 10-floor(log2(mask & -cast(mask as bigint)))::int end,10) need_l,
  if(kind in(2,3,4),greatest(0,floor(log2(mask))::int-9),10) need_r from pat where pid between {lo} and {hi}),
  y as(select pid,stratum,count(*)::int n_loci,count(distinct mag_key)::int mags,count(distinct aa_sha256)::int proteins,count(distinct study_id)::int projects,
   countif(study_id is null)::int missing_project,count(distinct species_cluster)::int approx_clusters,count(distinct genus)::int genera,count(distinct phylum)::int phyla,
   countif(ll=10 and rr=10)::int full_pos,countif(r70::bool)::int pos70,countif(r90::bool)::int pos90,countif(main70_5=1)::int paired_pos,
   countif(r70 and ll=10 and rr=10)::int full70,countif(r90 and ll=10 and rr=10)::int full90,
   min(ll) minl,min(rr) minr,min(wid)::int example_wid from h join a using(wid) group by 1,2)
  select y.* exclude(minl,minr),kind,size_n,need_l,need_r,if(kind in(2,3,4),n_loci,full_pos) as obs_pos,
  if(kind in(2,3,4),pos70,full70) as obs_pos70,if(kind in(2,3,4),pos90,full90) as obs_pos90,
  if(kind in(2,3,4),minl>=need_l and minr>=need_r,true) visible_check,mags>=2 as repeated
  from y join x using(pid)"""
  dump(c,q,f)
  ck=e(f"select count(*),countif(not visible_check or mags>n_loci or obs_pos>n_loci) from '{f}'").fetchone()
  assert not ck[1],ck
  print(now(),lo,hi,ck[0],flush=True)
 e(f"create view rows0 as from '{parts}/p*.parquet'")
 dump(c,"""select stratum,kind,count(*) explicit_positive,countif(repeated) repeated_mag,countif(projects>=2) multistudy,countif(approx_clusters>=2) multi_cluster,
 countif(repeated and full_pos=0) short_only,countif(not repeated) case_rows,max(mags) max_mags from rows0 group by 1,2 order by 1,2""",d/'summary.tsv')
 ck=e("""select count(*),countif(not visible_check or obs_pos>eligible or obs_pos70>eligible70 or obs_pos90>eligible90) from rows0 join den on rows0.stratum=den.stratum and need_l=l and need_r=r""").fetchone()
 assert not ck[1]
 put(d/'DONE.json',dict(utc=now(),rows=ck,scope='all loci by group and explicit pattern. Fixed observability by required left and right span, flexible by complete +/-10 only. Positive observations in short windows retained separately. Unmaterialized singleton instances decoded directly from matrix.',sha=digest(d/'summary.tsv')))
if __name__=='__main__':main()
