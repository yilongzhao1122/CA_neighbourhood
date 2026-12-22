from probability import *
def main(policy):
 validate=Path('s3/symmetric/primary/class');d=Path('s2/symprojection')
 out=Path('s3/sym_validation');out.mkdir(parents=True,exist_ok=True)
 assert (d/'FREEZE.json').exists() and (validate/'DONE.json').exists()
 c=db(8,22);e=c.execute
 families=['fixed','single','single_pos','cooccurrence','order','flexible']
 paths=[str(validate/(f+'.parquet')) for f in families]
 e(f"create view tests as select pid,stratum,kind,fam,bh as discovery_q,delta_pp as discovery_pp from read_parquet({paths})")
 e("""create view p as select pid,kind,rep,mask,if(kind in(2,3,4),mask,1048575) required from 's2/symmetric/patterns.parquet'""")
 e(f"""create view px as from '{d}/patterns.parquet'""")
 e(f"""create view hx as from '{d}/hits.parquet'""")
 e("""create temp table assignment as select a.query_id,a.aa_sha256,a.CA_class,a.CA_subgroup,k.set_id from 's1/anchors.parquet' a join read_csv('s1/split.tsv',delim='\t',header=true) k using(mag_key)""")
 e("""create temp table mw as select w.wid,w.query_id AS target,w.center_query_id,w.mag_key,w.CA_class stratum,w.is_anchor::int t,w.study_id,
   m.missing,m.repeats,m.ties,m.center_leak,
   coalesce((w.CA_class,w.CA_subgroup) in (select row(CA_class,CA_subgroup) from assignment where set_id='discovery'),true) subgroup_leak
   from 's2/symprojection/index.parquet' w join 's2/symprojection/mask.parquet' m on w.query_id=m.target and w.wid=m.wid
   where set_id='holdout'""")
 assert not e("select target from mw group by 1 having sum(t)<>1 or count(*)<2").fetchall()
 if not (out/'crosswalk.OK').exists():
  # An embedding and its kind uniquely identify one signature. Discovery wids are unchanged.
  e("create table relevant as select distinct pid from tests")
  e("create table train as select * from p semi join relevant using(pid)")
  e("""create table candidates as select h.pid as projected_pid,h.wid as rep,h.mask,x.kind from hx h join px x using(pid)
  where h.wid<=(select max(wid) from 's2/symmetric/key.parquet')""")
  dump(c,'select p.*,z.projected_pid from train p join candidates z using(kind,rep,mask)',out/'crosswalk.parquet')
  count=e(f"select count(*),count(distinct pid),count(distinct projected_pid) from '{out}/crosswalk.parquet'").fetchone()
  assert len(set(count))==1 and count[0]==e("select count(*) from relevant").fetchone()[0]
  dump(c,f"""select distinct x.pid,x.required,h.wid from hx h join '{out}/crosswalk.parquet' x on h.pid=x.projected_pid
  semi join mw using(wid)""",out/'hits.parquet')
  dump(c,"from mw order by target,t desc",out/'windows.parquet')
  put(out/'crosswalk.OK',dict(utc=now(),n=count,training=digest(validate/'DONE.json'),projection=digest(d/'FREEZE.json')))
  for tab in ['train','candidates','relevant']:e('drop table '+tab)
 e(f"create view bridge as from '{out}/crosswalk.parquet'")
 e("create table layout as select distinct required from bridge")
 out=out/policy;out.mkdir(exist_ok=True)
 cond={'assigned':'true','clean':'not center_leak and ((repeats|ties)&required)=0','center_block':'not center_leak and not subgroup_leak and ((repeats|ties)&required)=0'}[policy]
 e(f"""create table callable as with cw as (select wid,target,required,stratum,t from mw cross join layout where (missing&required)=0 and {cond})
 select *,sum(1-t)over(partition by target,required)::int m from cw qualify max(t)over(partition by target,required)=1 and m>=1""")
 e("""create table den as select stratum,required,sum(t)::int nt,sum(1-t)::int nb from callable group by 1,2""")
 dump(c,'from den order by 1,2',out/'denominators.tsv')
 dump(c,"""select stratum,count(*) n,sum(t) nt,countif(missing=0) resolved,countif(center_leak and t=1) center_leaks,countif(subgroup_leak and t=1) subgroup_leaks,countif(repeats<>0) partner_leaks,countif(ties<>0) ambiguous from mw group by 1""",out/'leakage.tsv')
 e(f"""create table agg as with a as (select h.pid,w.target,w.stratum,any_value(w.m) m,sum(t)::int y,sum(1-t)::int b
 from 's3/sym_validation/hits.parquet' h join callable w using(required,wid)
 group by 1,2,3)
 select pid,stratum,count(*) mags,sum(y) pos_t,sum(b) pos_b,sum(y-b/m) sd,sum(pow(y-b/m,2)) s2,countif(y+b<=m) info,
 coalesce(sum(y)filter(where y+b<=m),0)::int obs,
 coalesce(array_to_string(list_sort(list((100*m+y+b)::smallint)filter(where y+b<=m)),','),'') hist from a group by 1,2""")
 def calc():
  for obs,hist in e("select distinct obs,hist from agg union select 0,''").fetchall():
   codes=tuple(map(int,hist.split(','))) if hist else ()
   lp,p,mp,mle,lo,hi=likelihood(obs,codes)
   yield dict(obs=obs,hist='x'+hist,log_p=lp,p=p,log_min=mp,OR_mle=mle,OR_lower=lo,OR_upper=hi)
 write(out/'likelihood.tsv',calc())
 e(f"""create table lh as select * replace(substr(hist,2) as hist) from read_csv('{out}/likelihood.tsv',delim='\t',header=true,types={{'hist':'VARCHAR','OR_mle':'DOUBLE','OR_lower':'DOUBLE','OR_upper':'DOUBLE'}})""")
 e("""create view complete as with entire as (select t.*,b.required,coalesce(nt,0) n_t,coalesce(nb,0) n_b,coalesce(a.pos_t,0)::int pos_t,coalesce(a.pos_b,0)::int pos_b,
 coalesce(sd,0) sd,coalesce(s2,0) s2,coalesce(info,0)::int info,coalesce(obs,0) obs,coalesce(hist,'') hist from tests t join bridge b using(pid,kind)
 left join den using(stratum,required) left join agg a using(pid,stratum))
 select entire.*,lh.* exclude(obs,hist),100*sd/nullif(n_t,0) delta_pp,100*sqrt(greatest(0,s2-sd*sd/nullif(n_t,0))/nullif(n_t*(n_t-1),0)) se_pp,
 case when n_t=0 then 'no_callable_group' when pos_t+pos_b=0 then 'observable_zero' when info=0 then 'uninformative' else 'tested' end result
 from entire join lh using(obs,hist)""")
 for fam in families:
  path=out/(fam+'.parquet')
  if path.exists():continue
  n=e(f"select count(*) from tests where fam='{fam}'").fetchone()[0]
  if not n:continue
  harmonic=float(special.digamma(n+1)+np.euler_gamma)
  dump(c,f"""with ranked as (select *,row_number()over(order by log_p,pid,stratum) r from complete where fam='{fam}'),
   q as (select *,least(0,min(log_p+ln({n}::double/r))over(order by r desc rows between unbounded preceding and current row)) log_bh from ranked)
   select * exclude(sd,s2,r),delta_pp-1.95996398454*se_pp ci_lo,delta_pp+1.95996398454*se_pp ci_hi,
   {n} n_tests,exp(log_bh) bh,least(1,exp(log_bh)*{harmonic}) by_q from q""",path)
  assert e(f"select count(*) from '{path}'").fetchone()[0]==n
  print(now(),policy,fam,n,flush=True)
 dump(c,f"""select fam,stratum,result,count(*) hypotheses,countif(discovery_q<=.05) selected,countif(bh<=.05) held_q05,countif(bh<=.05 and discovery_q<=.05) both05,countif(by_q<=.05 and discovery_q<=.05) confirmed_by from '{out}/*.parquet' group by all order by 1,2,3""",out/'summary.tsv')
 put(out/'DONE.json',dict(utc=now(),policy=policy,denominator='all discovery hypotheses retained; p=1 as multiplicity placeholder when no callable group, separate status',hypotheses=e("select count(*) from tests").fetchone()[0],qa=qc(),sha=digest(out/'summary.tsv')))
if __name__=='__main__':
 for policy in ['assigned','clean','center_block']:
  if not Path('s3/sym_validation',policy,'DONE.json').exists():main(policy)
