from common import *
import numpy as np,math
from scipy import sparse,special
def main(src):
 o=Path('s3')/src/'conditional_order/null'
 assert (o/'DONE.json').exists()
 c=db(3,7);e=c.execute
 e(f"create table sim as from '{o}/results.parquet'")
 e(f"create view pairs as from 's3/{src}/primary/class/cooccurrence.parquet'")
 e(f"""create table x as select stratum,mag_key,m.* exclude(wid) from 's3/{src}/primary/class/membership.parquet' w join 's2/{src}/matrix.parquet' m using(wid) where t=1""")
 res=[]
 for (cl,) in e('select distinct stratum from x order by 1').fetchall():
  a=np.abs(np.stack(list(e(f"select * exclude(mag_key,stratum) from x where stratum='{cl}' order by mag_key").fetchnumpy().values()),axis=1).astype('i8'))
  n=len(a);assert (a.shape[1]==20) and np.all(a)
  a.sort(axis=1);rank=np.zeros_like(a)
  for i in range(1,20):rank[:,i]=(a[:,i]==a[:,i-1])*(rank[:,i-1]+1)
  ids,v=np.unique(a*32+rank,return_inverse=True)
  z=sparse.csr_matrix((np.ones(n*20,'u1'),(np.repeat(np.arange(n),20),v.reshape(-1))),shape=(n,len(ids)))
  h=np.zeros(21,'i8')
  for start in range(0,n,1000):
   m=z[start:start+1000]@z.T
   h+=np.bincount(m.data,minlength=21)
  h[20]-=n
  assert np.all(h%2==0);h//=2
  for size in range(2,21):
   cap=int(sum(int(h[i])*math.comb(i,size) for i in range(size,21)))
   cap=min(cap,n*math.comb(20,size)//2)
   num=e(f"select count(*) from pairs where stratum='{cl}' and pos_t>=2").fetchone()[0] if size==2 else cap
   seen=e(f"select count(*) from sim where stratum='{cl}' and len(bag)={size} and ct>=2 and max_frequency>=2").fetchone()[0]
   assert seen<=num<=cap,(cl,size,num,cap,seen)
   res.append(dict(stratum=cl,n=n,length=size,pairs_equal_overlap=int(h[size]),cap=cap,correction_n=num,observed_repeats=seen,method='exact_bags' if size==2 else 'upper_bound_shared_multiset'))
 write(o/'denominator.tsv',res)
 N0=sum(x['correction_n'] for x in res)
 h=float(special.digamma(N0+1)+np.euler_gamma)
 # P=1 for all classes of composition that lack repeated layout, including all those absent from sim. A missed key with repeated layout is impossible in complete windows.
 dump(c,f"""with x as (select *,if(max_frequency>=2 and ct>=2,p_rotation,1.0) pr,if(max_frequency>=2 and ct>=2,p_shuffle,1.0) ps from sim),
 y as (select *,row_number()over(order by pr,bid) r,row_number()over(order by ps,bid) s from x where max_frequency>=2 and ct>=2),
 q as (select bid,least(1,min(pr*{N0}/r)over(order by r desc rows unbounded preceding)) rb,least(1,min(ps*{N0}/s)over(order by s desc rows unbounded preceding)) sb from y)
 select x.* exclude(q_rotation,q_shuffle,by_rotation,by_shuffle),{N0} correction_upper,coalesce(rb,1) bh_rotation,coalesce(sb,1) bh_shuffle,least(1,coalesce(rb,1)*{h}) by_rotation,least(1,coalesce(sb,1)*{h}) by_shuffle from x left join q using(bid)""",o/'corrected.parquet')
 dump(c,f"select stratum,len(bag) partners,count(*) seen,countif(ct>=2 and max_frequency>=2) repeated,countif(bh_rotation<=.05) rotate05,countif(bh_shuffle<=.05) shuffle05 from '{o}/corrected.parquet' group by all order by 1,2",o/'corrected.tsv')
 put(o/'CORRECTION.json',dict(utc=now(),denominator=N0,method='Union across all classes and unordered multisets in >=2 target MAGs. For length two exact. For >=3 sum over unordered MAG pairs C(shared copies, k), capped by half of total windows times C(20,k); missing or nonrepeating arrangements assigned p=1. Bound insensitive to order, sign or spacing. Conditional sensitivity only.',retired='results.parquet and summary.tsv q columns conditional on observed arrangements; do not interpret or cite',hash=digest(o/'corrected.parquet')))
if __name__=='__main__':main(sys.argv[1])
