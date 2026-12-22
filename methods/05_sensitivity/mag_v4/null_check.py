"""Fixed family, full 70/5 design. Reuse exactly the testing frame under relabeling."""
from common import *
import numpy as np,math
from scipy.stats import beta
d=Path('s6/null_check');d.mkdir(exist_ok=True)
c=db(3,8);e=c.execute
def outliers(label):
 f=('ordinary' if label=='ordinary'else 'union')
 view=f's3/calibration/{label}'
 e(f"""create or replace table bad as select * from '{view}_stats.parquet'where bh<=.05 and (method='relabel' or '{label}'='ordinary')""")
 dump(c,f"""with cnt as (select distinct pid,rep,stratum,method,fam,kind,bh,w.target,w.center_query_id,w.mag_key,
 if(method='relabel',shuffled,t) picked
 from 's2/{f}/hits.parquet' h join '{view}_chosen.parquet'w using(wid)join bad a using(rep,pid,stratum)),
 g as (select rep,method,fam,stratum,kind,pid,bh,string_agg(center_query_id,',' order by center_query_id)filter(where picked=1) selected_ids,
 string_agg(target||'='||center_query_id,',' order by target,center_query_id)as all_hits from cnt group by all)
 select *,sha256(all_hits) support_id from g order by 1,2,3,4,5,6""",d/(label+'_affected.tsv'))
 dump(c,f"""with g as (select *from read_csv('{d}/{label}_affected.tsv',header=true,delim='\t',all_varchar=true))
 select rep,method,fam,stratum,kind,selected_ids,support_id,count(*) tests,min(bh::double) q_min,max(bh::double) q_max from g group by all order by 1,2,3,4,5""",d/(label+'_sets.tsv'))
for name in ['ordinary','real']:outliers(name)
e("""create table k as select (row_number()over(order by stratum,pid)-1)::INT id,pid,stratum,hist,obs,p from 's5/fixed/book.parquet'""")
e("""create table role as select (row_number()over(order by stratum,target,t desc,center_query_id)-1)::INT rid,* from 's3/union/primary/class/membership.parquet'""")
e("""create table score as with g as (select id,r.rid,r.target,r.m,count(*)over(partition by id,target) nh
 from 's2/union/hits.parquet'h join role r using(wid)join k using(pid,stratum))
 select id,rid from g where nh<=m""")
tid,ri=e("select id,rid from score order by rid,id").fetchnumpy().values()
n=544136
length=e("select (m+1)::int n from role where t=1 order by rid").fetchnumpy()['n']
assert length.sum()==116736 and len(length)==21528
start=np.r_[0,np.cumsum(length[:-1])].astype(np.int32)
assert np.array_equal(e("select rid from role where t=1 order by rid").fetchnumpy()['rid'],start)
lookup={};vals=[];lst=[]
for hist,obs,p in e("select hist,obs,p from k order by id").fetchall():
 if hist not in lookup:
  a=[] if not hist else list(map(int,hist.split(',')))
  pm=[1];den=1
  for z in a:
   m,b=divmod(z,100);den*=m+1
   pm=[x*(1+m-b)+y*b for x,y in zip(pm+[0],[0]+pm)]
  v=list(__import__('itertools').accumulate(reversed(pm)))
  lookup[hist]=len(vals);vals.extend(j/den for j in reversed(v))
 off=lookup[hist]
 assert abs(vals[off+obs]-p)<1.e-11
 lst.append((off,obs))
offset,orig=np.asarray(lst,dtype=np.int32).T
va,ix=np.unique(vals,return_inverse=True);ix=ix.astype(np.int32)
Hn=np.sum(1./np.arange(1,n+1));rng=np.random.default_rng(2026121504)
def evaluate(seed,choices):
 yes=np.zeros(116736,dtype=bool);yes[choices]=True
 hits=np.bincount(tid[yes[ri]],minlength=n).astype(np.int32)
 if seed==0:assert np.array_equal(hits,orig)
 z=ix[offset+hits]
 counts=np.bincount(z,minlength=len(va));rank=counts.cumsum()
 sig=(counts>0)&(rank>0)
 q=va[sig]*n/rank[sig]
 def size(a):return int(np.max(rank[sig][q<=a+1e-14],initial=0))
 return dict(rep=seed,p_min=float(va[sig].min()),p05=int(counts[va<=.05].sum()),bh05=size(.05),bh01=size(.01),by05=size(.05/Hn),max_multiplicity=int(counts[va<=.05].max(initial=0)))
res=[evaluate(0,start)]
assert [res[0][k]for k in ['bh05','bh01','by05']]==[117309,34767,27999],res
B=1000
for j in range(1,B+1):
 res.append(evaluate(j,start+rng.integers(length,dtype=np.int32)))
 if j%100==0:print(now(),j,flush=True)
write(d/'full_relabel.tsv',res)
a={}
for k in ['bh05','bh01','by05']:
 v=np.array([r[k]for r in res[1:]]);y=int((v>0).sum())
 a[k]=dict(positive_rounds=y,prob=y/B,lo=beta.ppf(.025,y,B-y+1)if y else 0,hi=beta.ppf(.975,y+1,B-y)if y<B else 1,total=v.sum().item(),max=v.max().item(),at=int(v.argmax())+1)
put(d/'DONE.json',dict(utc=now(),seed=2026121504,sample='fixed union 70/5, each class-MAG role group independently assigned one positive center; preserves actual m and all window co-occurrences. The original selection of hypotheses is invariant. Recompute exact conditional tails and BH/BY each round. Row zero is observed. Count rounds with at least one q passing, Clopper-Pearson interval. Internal null diagnostic only.',B=B,groups=len(start),hypotheses=n,observed=res[0],calibration=a))
