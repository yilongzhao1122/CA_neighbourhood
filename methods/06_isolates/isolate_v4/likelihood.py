from core import *
import numpy as np,math,functools
from scipy import special,optimize,stats
@functools.lru_cache(maxsize=250000)
def likelihood(obs,codes):
 n=len(codes);inf=float('inf');nan=float('nan')
 if n==0:return 0.,1.,0.,nan,nan,nan
 a=np.array([x%100 for x in codes],dtype='float64')
 b=np.array([x//100+1 for x in codes],dtype='float64')-a
 assert np.all(a>0) and np.all(b>0) and 0<=obs<=n
 theta=np.log(a/b)
 mn=float(np.log(a/(a+b)).sum())
 if obs==0 or obs==n:
  logp=0. if not obs else mn
  # P(all successes) or P(all failures)=0.05
  g=theta if obs else -theta
  if np.all(g==g[0]):bound=math.exp(-g[0])/math.expm1(-math.log(.05)/n)
  else:bound=math.exp(optimize.brentq(lambda z:special.log_expit(z+g).sum()-math.log(.05),-50,50))
  return logp,math.exp(logp),mn,inf if obs else 0.,bound if obs else 0.,inf if obs else 1/bound
 # State distribution of successful targets under the conditional null, in log space.
 pm=np.array([0.])
 for code,n0 in collections.Counter(codes).items():
  k=code%100;m=code//100
  pp=stats.binom.logpmf(np.arange(n0+1),n0,k/(m+1))
  if len(pm)==1:pm=pp;continue
  if len(pp)>len(pm):pm,pp=pp,pm
  z=np.full(len(pm)+len(pp)-1,-np.inf)
  for i,l in enumerate(pp):z[i:i+len(pm)]=np.logaddexp(z[i:i+len(pm)],l+pm)
  pm=z
 pm-=special.logsumexp(pm);x=np.arange(n+1)
 logp=min(0.,float(special.logsumexp(pm[obs:])))
 def tail(z,high):
  t=pm+z*x;return special.logsumexp(t[obs:] if high else t[:obs+1])-special.logsumexp(t)-math.log(.025)
 mle=math.exp(optimize.brentq(lambda z:special.expit(z+theta).sum()-obs,-50,50))
 lo=math.exp(optimize.brentq(tail,-50,50,args=(True,)))
 hi=math.exp(optimize.brentq(tail,-50,50,args=(False,)))
 return logp,math.exp(logp),mn,mle,lo,hi
