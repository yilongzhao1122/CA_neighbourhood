from common import *
import numpy as np
from scipy.stats import binom,false_discovery_control
from math import log,exp
from functools import lru_cache
o=Path('s6/numeric');o.mkdir(exist_ok=True)
c=db(3,8);e=c.execute
ps=(__CA_PATTERN_001__,__CA_PATTERN_002__,__CA_PATTERN_003__,__CA_PATTERN_004__,__CA_PATTERN_005__,__CA_PATTERN_006__,__CA_PATTERN_017__,__CA_PATTERN_018__,__CA_PATTERN_019__,__CA_PATTERN_020__,__CA_PATTERN_021__,__CA_PATTERN_008__,__CA_PATTERN_016__,__CA_PATTERN_022__,__CA_PATTERN_023__)
@lru_cache(250000)
def tally(hist,x):
 a=[] if not hist else [int(i) for i in hist.split(',') if i]
 z=[1];den=1;mx=1
 for code in a:
  m,k=divmod(code,100)
  assert 0<k<=m<=5
  den*=m+1;mx*=k
  w=[0]*(len(z)+1)
  for i,n in enumerate(z):w[i]+=n*(m+1-k);w[i+1]+=n*k
  z=w
 assert sum(z)==den and mx==z[-1] and 0<=x<=len(a)
 num=sum(z[x:])
 return log(num)-log(den),log(mx)-log(den),len(a),num/den
e("create table scores as from 's5/fixed/book.parquet'")
q=e("select hist,obs,info,log_p,log_min,p,bh,by_q from scores order by stratum,pid").fetchall()
assert len(q)==544136
check=np.zeros((len(q),7))
for j,(h,x,n,lp,lmin,raw,bh,by)in enumerate(q):
 p,minimum,count,v=tally(h,x)
 assert count==n
 check[j]=p-lp,minimum-(lmin or 0),v-raw,v,bh,by,n
err=np.abs(check[:,:3]).max(axis=0);assert np.isfinite(check).all()and max(err)<1e-8,err
corr=[float(np.abs(false_discovery_control(check[:,3],method=k)-check[:,i]).max())for i,k in enumerate(['bh','by'],4)]
assert max(corr)<1e-8,corr
put(o/'INTEGER.json',dict(utc=now(),n=len(q),errors=err.tolist(),corrections=corr,patterns=tally.cache_info().misses,method='Independent integer generating polynomial. Conditional on (m,k), multiply factors m+1-k+k*z with denominator m+1. Exact right tail and minimum P for every fixed test; BH/BY from expanded SciPy arrays.'))
print(now(),err,corr,flush=True)
dump(c,"""select stratum,n_t,n_b,count(*)n_tests,countif(info>0)informative,countif(info=0)no_information,countif(log_min<=ln(.05))min_raw05,countif(log_min<=ln(.05/544136))min_bonf05,countif(bh<=.05)bh05,countif(by_q<=.05)by05,countif(bh<=.01)bh01,countif(by_q<=.01)by01,countif(isinf(OR_mle))pos_separated,countif(pos_t>=2)repeated,countif(pos_t=0)background_only,countif(pos_b=0)zero_bg,countif(p=0)rounded_to_zero,min(log_p)min_logp from scores group by 1,2,3 order by 1""",o/'resolution.tsv')
pow=[]
for k,nlist in e("""select stratum,list(m order by m)from 's3/union/primary/class/membership.parquet'where t=1 group by 1 order by 1""").fetchall():
 n=len(nlist);counts=collections.Counter(nlist)
 for name,cut in [('raw05',.05),('Bonferroni05',.05/544136)]:
  def threshold(m):
   v=1
   for i,a in enumerate(m,1):
    v*=a+1
    if i>=2 and 1/v<=cut:return i
   return n+1
  best=threshold(nlist[::-1]);worst=threshold(nlist)
  for prob in [.001,.005,.01,.05,.10,.25]:
   pow.append(dict(stratum=k,n=n,m1=counts[1],m2=counts[2],m3=counts[3],m4=counts[4],m5=counts[5],test=name,alpha=cut,positive_target_probability=prob,optimistic_hits=best if best<=n else None,guaranteed_hits=worst if worst<=n else None,power_lower=binom.sf(worst-1,n,prob),power_upper=binom.sf(best-1,n,prob)))
write(o/'ideal_power.tsv',pow)
dump(c,f"""select z.pid,z.stratum,z.pos_t,z.n_t,z.pos_b,z.n_b,z.info,z.delta_pp,z.ci_lo,z.ci_hi,z.log_min,z.log_p,z.p,z.bh,z.by_q,z.OR_mle,z.OR_lower,z.OR_upper,z.or_interval,z.genera_t,z.phyla_t,z.projects_t,z.unknown_t,
 b.blocks studies,b.lo study_lo,b.median study_median,b.hi study_hi,b.positive study_positive_fraction,
 g.blocks genera,g.lo genus_lo,g.hi genus_hi,g.positive genus_positive_fraction,
 v.co_t,v.co_b,v.ordered_t,v.ordered_b,v.directed_t,v.directed_b,v.fixed_t,v.fixed_b,v.joint_groups,v.info as order_info,v.bh as order_bh,
 a.reverse_n,a.positive,a.lo_pp newcenter_min,a.hi_pp newcenter_max,h.positive_classes,h.repeating_classes,h.without_beta_pp,u.n_locus,u.n_mag,u.weighted_pp,u.equal_mag_pp,u.cluster_se_equal
 from scores z left join 's3/union/blocks/study_id/bootstrap/*.parquet'b using(pid,stratum)
 left join 's3/union/blocks/genus/bootstrap/*.parquet'g using(pid,stratum)
 left join 's3/union/conditional_order/order_above_presence.parquet'v using(pid,stratum)
 left join 's3/union/reselect/by_key.parquet'a using(pid,stratum)
 left join 's3/union/interaction/heterogeneity.parquet'h using(pid)
 left join 's3/union/blocks/full_vs_primary.parquet'u using(pid,stratum)
 where z.pid in {ps}order by 1,2""",o/'focus.tsv')
for col in ['genus','study_id','phylum','species_cluster','aa_sha256']:
 dump(c,f"""select *from 's3/union/blocks/{col}/unit_effects.parquet'where pid in {ps} order by pid,stratum,unit""",o/(col+'_units.tsv'))
dump(c,f"from 's3/union/blocks/subset_effects.parquet'where pid in {ps}order by 1,2,3",o/'subsets.tsv')
put(o/'DONE.json',dict(utc=now(),focus=list(ps),power_design='Ideal independent MAG, positive target probability fixed in each scenario, no positive matched controls. Require at least 2 target MAGs. P is product of 1/(1+m_i) in positives. Best and worst attainable with actual m distribution bound rejection probability. BH depends on the full rank vector, Bonferroni is a sufficient threshold only.'))
