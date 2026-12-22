from probability import *
def main(src,cohort,level):
 post=Path('s3')/src/cohort/level;post.mkdir(parents=True,exist_ok=True)
 d=Path('s2')/src
 assert (d/'FREEZE.json').exists()
 c=db(4,14);e=c.execute
 e(f"create view ix as from '{d}/index.parquet'")
 e(f"create view ht as from '{d}/hits.parquet'")
 e(f"create view pat as from '{d}/patterns.parquet'")
 e("create view design as from read_csv('replay/design70.tsv.gz',header=true,delim='\t')")
 if cohort=='primary':
  rank="one_per_class_MAG=1" if level=='class' else "true"
  col={'class':'code','subgroup':"code||'/'||coalesce(CA_subgroup,'NA')",'pooled':"'all'"}[level]
  e(f"""create table chosen as with groups0 as (select target,ix.mag_key,code,ix.CA_subgroup,retained_m,retained_controls,ix.matched_anchor_locus_id,{col} stratum from design join ix on target=ix.query_id and ix.is_anchor=1 where {rank})
   select * from groups0 qualify row_number()over(partition by stratum,mag_key order by sha256('CAv4.1|group|'||matched_anchor_locus_id))=1""")
 elif cohort=='quality90':
  e("create table chosen as select * from 's1/design90.parquet' where one_per_class_mag=1")
 else:raise ValueError(cohort)
 e("""create table w as select ix.wid,z.stratum,z.code,z.target,z.mag_key,ix.is_anchor::int t,ix.center_query_id,z.retained_m::int m,ix.genus,ix.phylum,ix.study_id
 from chosen z join ix on ix.query_id=z.target where ix.is_anchor=1 or list_contains(string_split(z.retained_controls,','),ix.center_query_id)""")
 ck=e("select sum(t),sum(1-t),count(distinct target) from w").fetchone()
 print('cohort',ck)
 if cohort=='primary' and level=='class':assert src=="symmetric" and 0<ck[0]==ck[2]<21528
 assert not e("select stratum,mag_key from w group by 1,2 having sum(t)<>1 or count(*)<>1+max(m) limit 1").fetchall()
 dump(c,'from w',post/'membership.parquet')
 e("create table totals as select stratum,sum(t)::int n_t,sum(1-t)::int n_b,count(distinct study_id) n_projects,count(distinct genus)n_genera from w group by 1")
 dump(c,"from totals order by stratum",post/'totals.tsv')
 pre=post/'raw';pre.mkdir(exist_ok=True)
 bounds=e('select kind,min(pid),max(pid),count(*) from pat group by 1 order by 2').fetchall()
 # Blocks and both indel allowances are interleaved. Split parts by numeric ID and retain explicit kind.
 maxpid=e('select max(pid) from pat').fetchone()[0]
 step=1250000
 for f in range(1,maxpid+1,step):
  f2=min(f+step-1,maxpid);path=pre/f'agg{f:09}.parquet'
  if path.exists():continue
  q=f"""with a as (select distinct pid,wid from ht where pid between {f} and {f2}),
  g as (select pid,stratum,target,any_value(m) m,sum(t)::int y,sum(1-t)::int b,any_value(study_id) proj,any_value(genus) gen,any_value(phylum) phy from a join w using(wid) group by 1,2,3),
  s as (select pid,stratum,count(*)::int mags,sum(y)::int pos_t,sum(b)::int pos_b,sum(y-b/m) sd,sum(pow(y-b/m,2)) s2,
   countif(y+b<=m)::int info,sum(y)filter(where y+b<=m)::int obs,
   list_sort(list((100*m+y+b)::smallint)filter(where y+b<=m)) codes,
   count(distinct proj)filter(where y=1) projects_t,countif(y=1 and proj is null) unknown_t,
   count(distinct gen)filter(where y=1) genera_t,count(distinct phy)filter(where y=1) phyla_t from g group by 1,2 having count(*)>=2)
  select s.* exclude(obs,codes),coalesce(obs,0) obs,coalesce(array_to_string(codes,','),'') hist,p.kind::tinyint kind
   from s join pat p using(pid) where p.pid between {f} and {f2}"""
  dump(c,q,path);print(now(),'partition',f,f2,flush=True)
 e(f"create view raw as from '{pre}/agg*.parquet'")
 assert not e('select * from raw where mags<2 or pos_b<0 or pos_t<0 or info<obs limit 1').fetchall()
 qck=qc();print(qck)
 lh=post/'likelihood.tsv'
 if not lh.exists():
  def distribution():
   for obs,hist in e('select distinct obs,hist from raw order by 1,2').fetchall():
    codes=tuple(map(int,hist.split(','))) if hist else ()
    lp,p,mp,mle,lo,hi=likelihood(obs,codes)
    yield dict(obs=obs,hist='x'+hist,log_p=lp,p=p,log_min=mp,OR_mle=mle,OR_lower=lo,OR_upper=hi)
  write(lh,distribution())
 e(f"create table calc as select * replace(substr(hist,2) as hist) from read_csv('{lh}',header=true,delim='\t',types={{'hist':'VARCHAR','OR_mle':'DOUBLE','OR_lower':'DOUBLE','OR_upper':'DOUBLE'}})")
 e("""create view joined as select raw.*,n_t,n_b,pos_t/n_t f_t,pos_b/n_b f_b,100*sd/n_t delta_pp,
  100*sqrt(greatest(0,s2-sd*sd/n_t)/(n_t*(n_t-1))) se_pp,calc.* exclude(obs,hist),
  case when kind in(3,4)then 'fixed' when kind=1 then 'single' when kind=2 then 'single_pos' when kind in (7,8,9) then 'flexible' when kind=5 then 'cooccurrence' else 'order' end as fam
 from raw join totals using(stratum) join calc using(obs,hist)""")
 assert e("select (select count(*) from joined)=(select count(*) from raw)").fetchone()[0]
 # monotone BH and BY in log space, separately per hypothesis family, globally across classes.
 for fam in ['fixed','single','single_pos','flexible','cooccurrence','order']:
  final=post/(fam+'.parquet')
  if final.exists():continue
  size=e(f"select count(*) from joined where fam='{fam}'").fetchone()[0]
  if not size:continue
  Hn=float(special.digamma(size+1)+np.euler_gamma)
  dump(c,f"""with r as (select *,row_number()over(order by log_p,pid,stratum) rr from joined where fam='{fam}'),
  t as (select *,least(0,min(log_p+ln({size}::double/rr))over(order by rr desc rows between unbounded preceding and current row)) log_bh from r)
  select * exclude(sd,s2,rr),{size} n_tests,exp(log_bh) bh,least(1,exp(log_bh)*{Hn}) by_q,delta_pp-1.95996398454*se_pp ci_lo,delta_pp+1.95996398454*se_pp ci_hi,
  if(info=0,'uninformative',if(obs=0 or info=obs,'one-sided 95%','two-sided 95%')) as or_interval,if(pos_b=0,'pending_design_audit','observed') zero_type from t""",final)
  print(now(),fam,size,flush=True)
 paths=[str(post/(k+'.parquet')) for k in ['fixed','single','single_pos','flexible','cooccurrence','order'] if (post/(k+'.parquet')).exists()]
 dump(c,f"select stratum,fam,kind,count(*) tested,countif(pos_t>=2) repeated_target,countif(bh<=.05) bh05,countif(by_q<=.05) by05,countif(bh<=.01) bh01,countif(pos_b=0) zero_bg from read_parquet({paths}) group by 1,2,3 order by 1,2,3",post/'summary.tsv')
 put(post/'DONE.json',dict(utc=now(),qc=qck,n=ck,version=src,cohort=cohort,level=level,hashes={p:digest(p) for p in paths}))
if __name__=='__main__':main(*sys.argv[1:])
