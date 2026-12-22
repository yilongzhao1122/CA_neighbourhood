from probability import *
def main(src):
 d=Path('s2')/src;r=Path('s3')/src/'primary/class';out=Path('s3')/src/'conditional_order';out.mkdir(exist_ok=True,parents=True)
 assert (r/'DONE.json').exists()
 c=db(5,13);e=c.execute
 e("create table cls as from read_csv('s3/resampling/classes.tsv',delim='\t',header=true)")
 e(f"create view f as from '{r}/fixed.parquet'")
 n=e("select count(*) from f").fetchone()[0]
 b=Path('bin/order.'+digest('bin/order.cpp')[:10])
 if not b.exists():
  subprocess.run(['g++','-std=c++17','-O3','-o',str(b)+'.tmp','bin/order.cpp'],check=True)
  Path(str(b)+'.tmp').replace(b)
 if not (out/'raw.tsv').exists():
  e(f"""copy (select wid,dense_rank()over(order by target) tid,cls,t,m from '{r}/membership.parquet' join cls using(stratum)) to '{out}/groups.tsv'(format csv,delim '\t',header false)""")
  e(f"""copy (select pid,cls,p.rep,p.mask,f.pos_t,f.pos_b from f join cls using(stratum) join '{d}/patterns.parquet' p using(pid) order by pid,cls)
  to '{out}/target.tsv'(format csv,delim '\t',header false)""")
  subprocess.run([b,d/'matrix.tsv',out/'groups.tsv',out/'target.tsv',out/'raw.tmp'],check=True)
  (out/'raw.tmp').replace(out/'raw.tsv')
 e(f"""create table z as select * from read_csv('{out}/raw.tsv',delim='\t',header=true,types={{'hist':'VARCHAR'}}) join cls using(cls)""")
 assert e("""select count(*),count(distinct (pid,cls)),countif(co_t<ordered_t or ordered_t<directed_t or directed_t<fixed_t or co_b<ordered_b or ordered_b<directed_b or directed_b<fixed_b or obs>info) from z""").fetchone()==(n,n,0)
 def calc():
  for obs,hist in e('select distinct obs,hist from z').fetchall():
   lp,p,mp,mle,lo,hi=likelihood(obs,tuple(map(int,hist[1:].split(','))) if hist!='x' else ())
   yield dict(obs=obs,hist=hist,p=p,log_p=lp,log_min=mp,OR_mle=mle,OR_lower=lo,OR_upper=hi)
 write(out/'lh.tsv',calc())
 e(f"""create table lh as from read_csv('{out}/lh.tsv',delim='\t',header=true,types={{'hist':'VARCHAR','OR_mle':'DOUBLE','OR_lower':'DOUBLE','OR_upper':'DOUBLE'}})""")
 h=float(special.digamma(n+1)+np.euler_gamma)
 dump(c,f"""with t as (select z.*,lh.* exclude(hist,obs),row_number()over(order by log_p,pid,cls) r from z join lh using(hist,obs)),
 q as (select *,least(0,min(log_p+ln({n}::double/r))over(order by r desc rows unbounded preceding)) log_bh,
 100*sd/nullif(joint_groups,0) delta_pp,100*sqrt(greatest(0,ss-sd*sd/nullif(joint_groups,0))/nullif(joint_groups::double*(joint_groups-1),0)) se_pp from t)
 select * exclude(r,ss,sd),exp(log_bh) bh,least(1,exp(log_bh)*{h}) by_q,{n} n_tests,delta_pp-1.95996398454*se_pp ci_lo,delta_pp+1.95996398454*se_pp ci_hi,
 co_t-ordered_t other_order_t,co_b-ordered_b other_order_b,ordered_t-directed_t other_direction_t,ordered_b-directed_b other_direction_b,
 directed_t-fixed_t other_spacing_t,directed_b-fixed_b other_spacing_b,
 fixed_t/nullif(co_t,0) share_t,fixed_b/nullif(co_b,0) share_b,
 case when joint_groups=0 then 'no_matched_cooccurrence' when info=0 then 'uninformative' else 'informative' end result from q""",out/'order_above_presence.parquet')
 dump(c,f"""select stratum,result,count(*) n,countif(bh<=.05) bh05,countif(by_q<=.05) by05,sum(info) informative_events from '{out}/order_above_presence.parquet' group by all order by 1,2""",out/'summary.tsv')
 put(out/'DONE.json',dict(utc=now(),n=n,all_fixed_reproduced=True,denominator='every fixed hypothesis, including no matched cooccurrence with placeholder p=1',method='multiset of family IDs must be observable with full multiplicity; conditional on at least one control and the target co-carrying; exact position and direction response; variable m',sha=digest(out/'order_above_presence.parquet')))
if __name__=='__main__':main(sys.argv[1])
