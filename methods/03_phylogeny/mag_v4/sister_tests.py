from common import *
from functools import lru_cache
from scipy.stats import hypergeom
import numpy as np,pandas as pd
from post import waitstage
dest=Path('s4/sisters');dest.mkdir(exist_ok=True)
@lru_cache(200000)
def pmf(n,m,k):
 lo=max(0,k-m);hi=min(n,k)
 if hi==lo:return lo,np.ones(1)
 q=hypergeom.pmf(np.arange(lo,hi+1),n+m,n,k);return lo,q/q.sum()
@lru_cache(300000)
def tail(code,x):
 v=np.ones(1)
 for n,m,k in code:
  a,q=pmf(n,m,k);v=np.convolve(v,q);x-=a
 assert 0<=x<len(v)
 return min(1.,2*min(v[:x+1].sum(),v[x:].sum()))
def blocked(meta,y):
 cnt=collections.Counter(meta[i][0]for i in y if i in meta)
 obs=collections.Counter(meta[i][0]for i in y if i in meta and meta[i][1])
 code=[];x=0;diff=0.
 for (b,n,m),k in cnt.items():
  if n and m and k<n+m:
   code.append((n,m,k));x+=obs[(b,n,m)]
   diff+=obs[(b,n,m)]-n*k/(n+m)
 if not code:return 0,0.,1.
 return len(code),diff,tail(tuple(sorted(code)),x)
def index(a):
 den=collections.defaultdict(lambda:[0,0])
 for i,b,v in a:
  if b:den[b][1-v]+=1
 return {i:((b,*den[b]),v) for i,b,v in a if b and min(den[b])>0}
def base():
 e("""create or replace table q as select a.query_id,row_number()over(order by a.query_id)::int ix,mag_key,aa_sha256,genus,phylum,study_id,CA_class,sha256('CAv4.1|group|'||a.locus_id) rank_id
 from 's1/anchors.parquet' a where paired and r70""")
 assert e('select count(*) from q').fetchone()[0]==23826
 dump(c,'from q',dest/'q.parquet')
 e("""create or replace table y as select pid,ix,CA_class from 's3/union/blocks/events.parquet' h join q on q.query_id=h.target where y=1""")
 e("""create or replace table panels as select m.CA_class stratum,m.CA_class,tree,split_id,j,ix,(side=0)::int a from 's4/comparison/*/sister_loci.parquet' m join q using(query_id,CA_class) cross join (values(1),(2))x(j) where side=0 or side=j""")
 # contrast of original site-defined HHQ and its closest masked HHH counterparts. Select neither by context nor significance.
 e("""insert into panels with h as (select unnest([hhh1,hhh2]) leaf from read_csv('s4/alpha_HHQ/local/neighbors.tsv',delim='\t',header=true))
 select distinct 'HHQ_vs_HHH',q.CA_class,'alpha_HHQ','site_near',1,q.ix,(q.CA_class='HHQ')::int from q join 's4/domain_map.parquet' d using(query_id)
 where d.tree='alpha_HHQ' and (q.CA_class='HHQ' or d.leaf in (select leaf from h))""")
 e("""insert into panels with h as (select leaf from read_csv('s4/alpha_HHQ/local/tree_column_audit.tsv',delim='\t',header=true) where observed_at_tree_template_columns='HHH')
 select distinct 'HHQ_vs_HHH',q.CA_class,'alpha_HHQ','site_all',1,q.ix,(q.CA_class='HHQ')::int from q join 's4/domain_map.parquet' d using(query_id)
 where d.tree='alpha_HHQ' and (q.CA_class='HHQ' or d.leaf in (select leaf from h))""")
 e("""create or replace table design as with m as (
 select dense_rank()over(order by stratum,tree,split_id,j)::int contrast,p.*,q.*exclude(ix,CA_class)
 from panels p join q using(ix) qualify row_number()over(partition by stratum,tree,split_id,j,mag_key order by rank_id)=1)
 select *,row_number()over(partition by contrast,aa_sha256 order by rank_id)=1 as sha_pick from m""")
 dump(c,"from design order by contrast,ix",dest/'design.parquet')
 dump(c,"""select contrast,stratum,tree,split_id,j,sum(a) n_a,sum(1-a)n_b,countif(a=1 and sha_pick)sha_a,countif(a=0 and sha_pick)sha_b,count(distinct genus)genera,count(distinct study_id) studies from design group by 1,2,3,4,5 order by contrast""",dest/'contrasts.tsv')
 # Normalization by equal positive sets across all 23826 prior to contrasting. Does not change multiplicity.
 e("""create or replace table pairs as with b as (select pid,CA_class stratum,list(ix order by ix) yy from y group by 1,2 having count(*)>=2
 union all select pid,'HHQ_vs_HHH',list(ix order by ix) from y where CA_class in ('HHQ','alpha') group by 1 having count(*)>=2)
 select *,dense_rank()over(order by stratum,yy)::int sid from b""")
 dump(c,'from pairs',dest/'keys.parquet')
 assert not e('select contrast,mag_key from design group by 1,2 having count(*)>1 limit 1').fetchall()
 put(dest/'BASE.json',dict(utc=now(),n=e('select count(*),count(distinct sid) from pairs').fetchone()))
def screen():
 e(f"create or replace table nt as select sid,stratum,any_value(yy) yy,count(*)::int weight from '{dest}/keys.parquet' group by 1,2")
 e(f"create or replace table pop as from '{dest}/design.parquet'")
 de=e('select distinct contrast,stratum from pop order by 2,1').fetchall()
 sets=None;cache=''
 for j,stratum in de:
  out=dest/'part'/f'c{j:04}.parquet'
  if out.exists():continue
  if stratum!=cache:
   sets=e('select sid,yy,weight from nt where stratum=? order by sid',[stratum]).fetchall();cache=stratum
  mat=e('select ix,a,sha_pick,genus,study_id,phylum from pop where contrast=?',[j]).fetchall()
  first={i for i,a,*_ in mat if a};second={i for i,a,*_ in mat if not a}
  seen=first|second;single={i for i,_,p,*_ in mat if p}
  n,m=len(first),len(second);n1,m1=len(first&single),len(second&single)
  if not n or not m:continue
  blocks=[index([(i,k,a)for i,a,_,g,s,p in mat for k in [f(g,s,p)]])for f in [lambda g,s,p:g,lambda g,s,p:s,lambda g,s,p:(g,s)if g and s else None,lambda g,s,p:p]]
  cols='contrast sid weight n_a n_b x_a x_b pp raw_p sha_a sha_b sha_x_a sha_x_b sha_p'.split()
  for key in ['genus','study','joint','phylum']:cols.extend([key+'_effective',key+'_score',key+'_p'])
  r=[]
  for sid,pos,w in sets:
   yy=seen.intersection(pos);k=len(yy)
   if k<2:continue
   x=len(yy&first);z=yy&single;x1=len(z&first);k1=len(z)
   a=[j,sid,w,n,m,x,k-x,100*(x/n-(k-x)/m),tail(((n,m,k),),x),n1,m1,x1,k1-x1,tail(((n1,m1,k1),),x1)if n1*m1 else 1.]
   for g in blocks:a.extend(blocked(g,yy))
   r.append(a)
  if not r:continue
  frame=pd.DataFrame(r,columns=cols);c.register('frame',frame);dump(c,'from frame',out);c.unregister('frame')
  print(now(),stratum,j,n,m,len(r),flush=True)
def adjust(name,funcs,source):
 e("create or replace table scored as "+source)
 for tag in funcs:
  # Evaluate only distinct p-values, ranks use the full number of hypotheses (including equal event sets)
  e(f"""create or replace table scores as with rows0 as (select {tag}_p pv,sum(weight) w from scored group by 1),
   z as(select pv,sum(w)over(order by pv) r,sum(w)over()nn from rows0)
   select pv {tag}_p,least(1.,min(pv*nn/r)over(order by pv desc)) {tag}_q from z""")
  e(f"create or replace table scored as select * from scored join scores using({tag}_p)")
 n=e("select sum(weight)::bigint from scored").fetchone()[0];by=np.reciprocal(np.arange(1,n+1,dtype=float)).sum()
 dump(c,'select *, '+','.join(f'least(1.,{tag}_q*{by}) {tag}_by'for tag in funcs)+' from scored',dest/(name+'.parquet'))
 dump(c,'select contrast,sum(weight) n_tests,'+','.join(f'sum(weight*({tag}_q<=0.05)::int) {tag}_bh05,sum(weight*({tag}_q*{by}<=0.05)::int) {tag}_by05' for tag in funcs)+' from scored group by 1 order by 1',dest/(name+'_summary.tsv'))
 dump(c,f"""select a.*,p.pid,ct.stratum,ct.tree,ct.split_id,ct.j from '{dest}/{name}.parquet' a join '{dest}/keys.parquet' p using(sid) join read_csv('{dest}/contrasts.tsv',header=true,delim='\t') ct using(contrast,stratum) where p.pid in(__CA_PATTERN_001__,__CA_PATTERN_002__,__CA_PATTERN_003__,__CA_PATTERN_004__,__CA_PATTERN_006__,__CA_PATTERN_005__) order by 1,2""",dest/(name+'_six.tsv'))
 print(now(),name,n,flush=True)
 return n
if __name__=='__main__':
 c=db(4,10);e=c.execute
 if not (dest/'BASE.json').exists():
  waitstage('branch_prepare');base()
 screen()
 put(dest/'DONE.json',dict(utc=now(),n=adjust('main',['raw','sha','genus','study','joint','phylum'],f"from '{dest}/part/c*.parquet'"),method='Within class use two adjacent unrooted sister sides separately, plus two HHQ vs HHH probes. On 70/5 paired select one locus per MAG by hash before observing context. Include >=2 pooled occurrences of fixed-position key in contrast, equally for either side. Conditional on trait margins and block counts, exact two-sided doubled smaller hypergeometric convolution. Block score is observed minus expected on index side summed over informative strata. Unknown blocks not pooled. No information gives p=1 in correction only. SHA sensitivity retains first blinded locus per full CA sequence. BH and BY across all eligible keys x pairs, equal positive-set multiplicity weight. Join keys via sid and design via contrast. Observational only.'))
