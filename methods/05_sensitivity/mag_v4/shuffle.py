from common import *
from scipy import special
import math
def main(src):
 d=Path('s2')/src;o=Path('s3')/src/'conditional_order';out=o/'null';out.mkdir(exist_ok=True)
 assert (o/'DONE.json').exists()
 b=Path('bin/shuffle.'+digest('bin/shuffle.cpp')[:10])
 if not b.exists():
  subprocess.run(['g++','-std=c++17','-O3','-fopenmp','-o',str(b)+'.tmp','bin/shuffle.cpp'],check=True)
  Path(str(b)+'.tmp').replace(b)
 c=db(4,9);e=c.execute
 if not (out/'PAIRS.json').exists():
  parts=','.join(f"if((p.mask & {1<<i})<>0,abs(p{i}),null)"for i in range(20))
  e(f"""create table f as select pid,cls,stratum,co_t,co_b,fixed_t,fixed_b,p.mask,
  list_sort(list_filter([{parts}], v->v is not null)) bag
  from '{o}/order_above_presence.parquet' a join '{d}/patterns.parquet' p using(pid) join '{d}/matrix.parquet' m on m.wid=p.rep""")
  e("""create table bags as select row_number()over(order by cls,bag)::int bid,* from
   (select cls,stratum,bag,min(co_t) ct,min(co_b) cb,max(fixed_t) best_t,max(fixed_b) best_b,count(*) multiplicity,
     max(co_t)=min(co_t) and max(co_b)=min(co_b) agree from f group by 1,2,3)""")
  assert e("select bool_and(agree) from bags").fetchone()[0]
  dump(c,"from bags order by bid",out/'bags.parquet')
  dump(c,"select pid,stratum,cls,bid,fixed_t,fixed_b,mask from f join bags using(cls,stratum,bag)",out/'members.parquet')
  e(f"""copy(select bid,cls,ct,best_t,len(bag),array_to_string(bag,' ') from bags order by bid)to '{out}/patterns.tsv'(format csv,delimiter '\t',header false)""")
  put(out/'PAIRS.json',dict(utc=now(),n=e('select count(*) from bags').fetchone()[0],seed='mt19937_64(20261216+bid*131072+cls*871)',B='9999 if >=5 co-carriers, otherwise 199 for >=2; if zero observed or <2 no rejection, p=1 retained',models='circular signed rotation with one cut; shuffled family IDs preserve strand positions and copies. Max exact repeated pattern frequency over every compatible layout per target-only multiset; conditional exploratory null separate from primary paired test.'))
 if not (out/'simulation.tsv').exists():
  subprocess.run([b,d/'matrix.tsv',o/'groups.tsv',out/'patterns.tsv',out/'sim.tmp',str(len(os.sched_getaffinity(0)))],check=True)
  (out/'sim.tmp').replace(out/'simulation.tsv')
 n=load(out/'PAIRS.json')['n']
 e(f"""create table sim as select *,max_frequency/nullif(members_t,0) modal_fraction,(rotation_exceed+1)/(B+1) p_rotation,(label_exceed+1)/(B+1) p_shuffle from read_csv('{out}/simulation.tsv',delim='\t',header=true) join '{out}/bags.parquet' using(bid)""")
 assert e("select count(*),count(distinct bid),countif(ct<>members_t or max_frequency<best_t) from sim").fetchone()==(n,n,0)
 Hn=float(special.digamma(n+1)+0.5772156649015329)
 dump(c,f"""with r as (select *,row_number()over(order by p_rotation,bid) i,row_number()over(order by p_shuffle,bid) j from sim),
 u as (select *,least(1,min(p_rotation*{n}/i)over(order by i desc rows unbounded preceding)) q_rotation,
 least(1,min(p_shuffle*{n}/j)over(order by j desc rows unbounded preceding)) q_shuffle from r)
 select * exclude(i,j),least(1,q_rotation*{Hn}) by_rotation,least(1,q_shuffle*{Hn}) by_shuffle,
 sqrt(p_rotation*(1-p_rotation)/nullif(B,0)) mc_se_rotation,sqrt(p_shuffle*(1-p_shuffle)/nullif(B,0)) mc_se_shuffle,
 {n} n_tests from u""",out/'results.parquet')
 dump(c,f"select stratum,B,count(*) n,countif(q_rotation<=.05) rotate_q05,countif(q_shuffle<=.05) shuffle_q05,countif(max_frequency>=2) observed_twice from '{out}/results.parquet' group by all order by 1,2",out/'summary.tsv')
 put(out/'DONE.json',dict(utc=now(),n=n,sha=digest(out/'results.parquet')))
if __name__=='__main__':main(sys.argv[1])
