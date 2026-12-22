"""Post hoc only. Equal-cost parsimony on unrooted replicates; binary ML on the original local trees."""
from common import *
import math,itertools
import numpy as np
from scipy.optimize import minimize,minimize_scalar
from Bio import Phylo
d=Path('s4/local_cases');z=d/'analysis'
def read(f):
 with f.open()as h:return list(csv.DictReader(h,delimiter='\t'))
states=read(z/'leaf_states.tsv');roots=read(z/'gains_losses.tsv')
def parsimony(tr,mp):
 # Sankoff recurrence, valid also for multifurcations. Unknown leaf = no contribution.
 q={}
 for u in tr.find_clades(order='postorder'):
  if u.is_terminal():q[u]=mp[u.name];continue
  a=b=0
  for v in u:
   x,y=q.pop(v)
   a=a+np.minimum(x,y+1);b=b+np.minimum(x+1,y)
  q[u]=a,b
 return np.minimum(*q[tr.root])
def rooted(tr,tip):
 ed=collections.defaultdict(dict);r=None;f=None
 for u in tr.find_clades():
  if u.name==tip and u.is_terminal():f=u
  for v in u:ed[u][v]=ed[v][u]=max(0.,v.branch_length or 0.)
 assert len(ed[f])==1
 nn,w=ed[f].popitem();del ed[nn][f]
 ed[r]={f:w*.5,nn:w*.5}
 order=[r];par={r:r};nodes=[]
 for u in order:
  kids=[]
  for v,ln in ed[u].items():
   if v!=par[u]:order.append(v);par[v]=u;kids.append((v,ln))
  nodes.append((u,kids))
 assert len(order)==len(ed)
 return nodes[::-1]
def lhfun(nodes,obs):
 # q01 = v*pi1 and q10 = v*(1-pi1). Stationary root, or fixed states at the same parameters.
 def lh(x):
  v=math.exp(x[0]);p=1/(1+math.exp(-x[1]));n=1-p
  tab={}
  for u,kids in nodes:
   if not kids:
    y=obs[u.name];tab[u]=(float(y!=1),float(y!=0),0.);continue
   u0=u1=1.;s=0.
   for ch,t in kids:
    a,b,sc=tab[ch];u01=-math.expm1(-v*t)
    u0*=a*(1-p*u01)+b*p*u01;u1*=a*n*u01+b*(1-n*u01);s+=sc
   mx=max(u0,u1,1.e-300);tab[u]=(u0/mx,u1/mx,s+math.log(mx))
  a,b,w=tab[None]
  l0,l1=(math.log(max(1e-300,g))+w for g in (a,b))
  return math.log(max(1e-300,n*a+p*b))+w,l0,l1
 return lh
def fit(tr,obs,tips):
 funcs=[lhfun(rooted(tr,t),obs)for t in tips];fun=funcs[0]
 n0,n1=[sum(k==v for k in obs.values())for v in (0,1)];ii=math.log(n1/n0)
 bounds=((-10,10),(-10,10))
 fits=[minimize(lambda x:-fun(x)[0],[x,ii],bounds=bounds,method='L-BFGS-B') for x in (-3.,0.,4.,9.)]
 res=min(fits,key=lambda v:v.fun)
 x=res.x;v=math.exp(x[0]);p=1/(1+math.exp(-x[1]))
 sym=minimize_scalar(lambda u:-fun((u,0.))[0],bounds=(-10,10),method='bounded')
 cond=[f(x) for f in funcs]
 delta=np.ptp([u[0]for u in cond]);assert delta<1.e-6
 fields=dict(q01=v*p,q10=v*(1-p),log_likelihood=-res.fun,symmetric_lnL=-sym.fun,iid_lnL=n0*math.log(n0/(n0+n1))+n1*math.log(n1/(n0+n1)),
 lnL_root_range=delta,converged=bool(res.success),boundary=bool(max(abs(x))>9.99),two_or_fewer_positives=n1<=2)
 return fields,[dict(root_at=t,logL_0=ll0,logL_1=ll1,logL_1_minus_0=ll1-ll0)for t,(_,ll0,ll1) in zip(tips,cond)]
allstats=[];allroots=[];allboot=[]
for g,m in sorted({(r['tree'],r['mask'])for r in states}):
 partial=z/f'trait_{g}_{m}.json'
 if not partial.exists():
  tr=Phylo.read(d/g/(m+'.treefile'),'newick');tips=sorted(t.name for t in tr.get_terminals())
  ss=[r for r in states if (r['tree'],r['mask'])==(g,m)]
  pids=sorted(set(r['pid']for r in ss))
  mat=np.array([[int(r['state']) if r['state']!=''else -1 for r in sorted([r for r in ss if r['pid']==pid],key=lambda v:v['leaf'])]for pid in pids],dtype=np.int32)
  assert all(sorted([r['leaf']for r in ss if r['pid']==pid])==tips for pid in pids)
  mp={t:((x==1).astype(np.int32),(x==0).astype(np.int32))for t,x in zip(tips,mat.T)}
  counts=parsimony(tr,mp)
  boots=[]
  for u in Phylo.parse(d/g/(m+'.ufboot'),'newick'):
   assert sorted(t.name for t in u.get_terminals())==tips
   boots.append(parsimony(u,mp))
  assert len(boots)==1000
  stats=[];rout=[];bout=[]
  for pid,x,observed,boot in zip(pids,mat,counts,np.array(boots).T):
   meta=dict(tree=g,mask=m,pid=pid)
   rr=[v for v in roots if (v['tree'],v['mask'],v['pid'])==(g,m,pid)and v['gain_cost']==v['loss_cost']=='1']
   ts=sorted(set(v['root_at']for v in rr))
   assert len(ts)>=2 and all(min(int(v['min_cost'])for v in rr if v['root_at']==t)==observed for t in ts)
   fields,rows=fit(tr,dict(zip(tips,x)),ts)
   rout.extend([dict(**meta,**r) for r in rows]);bout.extend([dict(**meta,rep=i+1,minimum_changes=int(a))for i,a in enumerate(boot)])
   rng=np.random.default_rng(int(H('|'.join(['CA4','shuffle_trait',g,m,pid]))[:16],16));idx=np.flatnonzero(x>=0);B=9999
   vals=np.broadcast_to(x,(B,len(x))).copy()
   vals[:,idx]=rng.permuted(vals[:,idx],axis=1)
   dist=parsimony(tr,{t:((y==1).astype(np.int32),(y==0).astype(np.int32)) for t,y in zip(tips,vals.T)})
   stats.append(dict(**meta,positive=int(sum(x==1)),negative=int(sum(x==0)),unscored=int(sum(x<0)),minimum=int(observed),resample_q025=float(np.quantile(boot,.025)),resample_median=float(np.median(boot)),resample_q975=float(np.quantile(boot,.975)),shuffle_median=float(np.median(dist)),conditional_fraction_le=(1+int(np.sum(dist<=observed)))/(B+1),**fields))
  put(partial,dict(stats=stats,roots=rout,boots=bout))
 v=load(partial);allstats+=v['stats'];allroots+=v['roots'];allboot+=v['boots'];print(now(),g,m,len(allstats),flush=True)
write(z/'trait_sensitivity.tsv',allstats);write(z/'trait_root.tsv',allroots);write(z/'trait_topologies.tsv',allboot)
put(z/'TRAIT.json',dict(utc=now(),cases=len(allstats),roots=len(allroots),topologies=len(allboot),method='Post-selection, outcome-enriched local trees only. Minimum equal-cost changes on original and all UFBoot trees. Shuffle observed binary leaf states with counts and unknown locations fixed 9999 times on original tree. A descriptive fraction only, not an inference p-value. Stationary two-rate Markov model with branch lengths in substitutions/site. Log total rate and equilibrium log odds in [-10,10]. Conditional likelihoods at same estimated parameters for both states, root inserted at midpoint of listed reference, negative or positive pendant edges. Stationary likelihood root invariance checked, equal-cost counts cross-checked against gain_loss table. Rates cannot be read as per-generation or as observed gain/loss. Unknown leaves, references and mixed leaves unconstrained. No ancestral orientation.'))
