from statlib import *
from likelihood import likelihood
from scipy import special
import math
c,e,save=setup(8,17)
save("""with s as (select *, 'design' subset_name from pairs union all select *, 'comparable' from pairs where comparable)
 select stratum,subset_name,count(*) nt,sum(m)::int nb,avg(m) mean_m,min(m) min_m,max(m) max_m,count(distinct project) nprojects,count(distinct sid) nstrains
 from s group by 1,2""",'match_den')
save("""with u as (select *, 'design' subset_name from pair_counts union all select *, 'comparable' from pair_counts where comparable)
 select subset_name,kid,sum(y)::int as ty,sum(b)::int as by0,sum(y-b/m)as dsum,sum((y-b/m)^2)dsq,
 countif(informative)::int as info,countif(informative and y=1)::int as obs,
 list(hist_code order by hist_code)filter(where informative) hist from u group by 1,2""",'hist')
out=[]
for k,subset,o,hh in e("select kid,subset_name,obs,hist from hist where info>0 order by kid,subset_name").fetchall():
 lp,p,mn,OR,lo,hi=likelihood(o,tuple(hh))
 out.append((k,subset,lp,p,mn,None if not math.isfinite(OR)else OR,lo,None if not math.isfinite(hi)else hi,'upper_infinite'if o==len(hh)else 'zero_mle'if o==0 else 'finite'))
print(now(),len(out),likelihood.cache_info())
e("create table ll(kid int,subset_name varchar,log_tail double,tail double,min_log double,or_mle double,ci_low double,ci_high double,interval_type varchar)")
if out:c.executemany("insert into ll values(?,?,?,?,?,?,?,?,?)",out)
# Testable keys use comparable units only, subject to the pre-declared design exclusion flag.
save("""select h.kid,h.subset_name,nt,nb,ty,by0,100*ty/nt target_pct,100*by0/nb control_pct,100*dsum/nt delta_pp,
 if(nt>1,100*sqrt(greatest(0,dsq-dsum^2/nt)/(nt*(nt-1))),null)se_pp,info,obs,hist,or_mle,ci_low,ci_high,interval_type,
 case when h.subset_name='comparable' and k.mult_group is not null and not k.exclusion_risk and h.info>0 then log_tail end log_p,
 case when h.subset_name='comparable' and k.mult_group is not null and not k.exclusion_risk and h.info>0 then tail end p,
 case when h.subset_name='comparable' and k.mult_group is not null and not k.exclusion_risk and h.info>0 then min_log end log_min
 from hist h join keys0 k using(kid)join match_den d using(stratum,subset_name)left join ll l using(kid,subset_name)""",'effects')
save("""with x as (select k.kid,k.mult_group,m.log_p,coalesce(m.log_p,0) v,
 count(*)over(partition by mult_group) tests from keys0 k left join (from effects where subset_name='comparable')m using(kid)where mult_group is not null),
 u as (select *,row_number()over(partition by mult_group order by v,kid)rn from x),
 z as (select *,least(0,min(v+ln(tests/rn))over(partition by mult_group order by rn rows between current row and unbounded following))lbh,
 sum(1.0/rn)over(partition by mult_group)harmonic from u)
 select kid,mult_group,tests,log_p,if(log_p is null,null,lbh)log_bh,if(log_p is null,null,least(0,lbh+ln(harmonic)))log_by,
 exp(log_bh) isolate_bh,exp(log_by) isolate_by from z""",'multiplicity')
a=e("select mult_group,count(*),count(log_p),countif(isolate_bh<=.05),countif(isolate_by<=.05) from multiplicity group by 1").fetchall()
assert sum(x[1]for x in a)==239327+31461
# An independent direct distribution check, using ordinary probabilities for small examples.
import numpy as np
dif=[]
for o,h,lp in e("select obs,hist,log_p from effects where log_p is not null and info between 1 and 100 order by hash(kid)limit 1000").fetchall():
 p=np.array([1.])
 for i in h:
  x=(i%100)/(1+i//100);p=np.convolve(p,[1-x,x])
 dif.append(abs(math.log(sum(p[o:]))-lp))
print(now(),a,len(dif),max(dif,default=0))
assert max(dif,default=0)<1e-9
put(D/'TESTS.json',dict(utc=now(),control=a,cache=str(likelihood.cache_info()),oracle=len(dif),max_error=max(dif,default=0),script=sha(__file__)))
