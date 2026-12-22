from branches import *
from functools import lru_cache
from scipy.optimize import minimize_scalar,minimize
from itertools import chain
out=root/'local_cases/analysis';out.mkdir(exist_ok=True)
def traits(tr,scores,roots):
 # Dynamic programming on a binary trait with mixed/unobserved leaves unknown. Root scenarios are sensitivity tests only.
 ed=collections.defaultdict(dict)
 for x in tr.find_clades():
  for y in x.clades:ed[x][y]=ed[y][x]=max(1e-7,y.branch_length or 0.)
 for node,neighbor in roots:
  edges={v:m.copy()for v,m in ed.items()}
  r='ROOT';ln=edges[node].pop(neighbor);edges[neighbor].pop(node)
  edges[r]={node:ln/2,neighbor:ln/2}
  par={r:None};order=[r]
  for u in order:
   for z in edges[u]:
    if z!=par[u]:par[z]=u;order.append(z)
  assert len(order)==len(ed)+1
  def solve(gain,loss):
   dp={}
   for v in order[::-1]:
    if v!=r and v.is_terminal():
     st=scores.get(v.name)
     dp[v]=[(0 if st in(None,i) else 1e9,0,0) for i in range(2)]
     continue
    ans=[]
    for i in range(2):
     cost=ng=nl=0
     for ch in edges[v]:
      if par[v]==ch:continue
      opt=[]
      for j in range(2):
       a,b,c=dp[ch][j];g,l=int(i==0 and j==1),int(i==1 and j==0)
       opt.append((a+g*gain+l*loss,b+g,c+l))
      x,y,z=min(opt)
      cost+=x;ng+=y;nl+=z
     ans.append((cost,ng,nl))
    dp[v]=ans
   return dp[r]
  for ga,lo in [(1,1),(2,1),(1,2)]:
   for state,(score,ng,nl)in enumerate(solve(ga,lo)):
    yield dict(root_at=node.name,root_state=state,gain_cost=ga,loss_cost=lo,min_cost=score,gains=ng,losses=nl)
def tree_analysis(g,key,rows,pid):
 d=root/'local_cases'/g
 tr,total,v=parse(d/(key+'.treefile'))
 groups=collections.defaultdict(list)
 for r in rows:groups[r['leaf']].append(r)
 assert groups.keys()<=total
 HITS=set(k for k in groups if any(r['y']=='1' for r in groups[k]))
 if not HITS:return
 statuses={k:{int(r['y']) for r in z if r['y'] in ('0','1')} for k,z in groups.items()}
 NEG=set(k for k in statuses if statuses[k]=={0});POS=set(k for k in statuses if statuses[k]=={1})
 scores={k:(1 if k in POS else 0 if k in NEG else None)for k in total}
 def stats(s):
  q=list(chain.from_iterable(groups[k] for k in sorted(s)))
  return dict(tips=len(s),pos_loci=sum(x['y']=='1'for x in q),neg_loci=sum(x['y']=='0' for x in q),unseen=sum(x['y'] not in ('0','1')for x in q),mixed_leaves=sum(statuses.get(k)=={0,1} for k in s),unmixed_pos=len(POS&s),unmixed_neg=len(NEG&s),MAG=len(set(r['mag_key']for r in q)),projects=len(set(r['study_id']for r in q if r['study_id'])))
 hdr=dict(tree=g,mask=key,pid=pid)
 comp=[]
 for k,n in sorted(v.items(),key=lambda t:(len(t[0]),sorted(t[0]))):
  if len(k)<2:continue
  a,b=sup(n)
  sr=relations(total,v,total-k)
  if strong(n):
   for i,h in enumerate([k,*sr]):
    comps.append(dict(**hdr,branch=bid(g,k),alrt=a,uf=b,side=i,**stats(h),leaves=','.join(sorted(h))))
   comp.append(k)
 leaves={q.name:q for q in tr.get_terminals()}
 for u in sorted(HITS):
  groups0=[k for k in comp if u in k]
  k=groups0[0] if groups0 else frozenset([u])
  q=relations(total,v,total-k)
  a,b=sup(v[k])
  ntop=len(k)
  pool=(total-k)&NEG
  outside=min(pool,key=lambda w:(tr.distance(leaves[u],leaves[w]),w))if pool else ''
  same=min(NEG&k,key=lambda w:(tr.distance(leaves[u],leaves[w]),w))if NEG&k else ''
  def example(p):
   if not p:return ''
   return sorted([r for r in groups[p] if r['y']=='0'],key=lambda r:(r['full_window']!='True',r['query_id']))[0]['query_id']
  inside=stats(k)
  for z in sorted(groups[u],key=lambda z:z['query_id']):
   if z['y']!='1':continue
   nearest.append(dict(**hdr,leaf=u,query_id=z['query_id'],stratum=z['CA_class'],branch=bid(g,k),has_strong_split=int(ntop>=2),alrt=a,uf=b,**inside,same_leaf_neg=sum(r['y']=='0'for r in groups[u]),
   neg_in_split=example(same),neg_outside_split=example(outside),out_leaf=outside,neg_sister_side=1 if outside in q[0] else 2 if outside in q[1]else None,
   distance=tr.distance(leaves[u],leaves[outside])if outside else None))
 for u in sorted(total):
  mixed.append(dict(**hdr,leaf=u,state=scores[u],**stats({u})))
 rt=sorted(v for v in total if v not in groups)[:1]+sorted(NEG)[:1]+sorted(POS)[:1]
 if NEG and POS:
  picks=[(leaves[k],next(n for n in tr.find_clades() if leaves[k] in n.clades)) for k in rt]
  for rec in traits(tr,scores,picks):gains.append(dict(**hdr,**rec))
def main():
 for g in ['alpha_HHQ','beta','CsoSCA','iota_MICAH']:
  f=root/'local_cases'/g
  t=tsv(f/'leaves.tsv')
  for pid in sorted(set(x['pid']for x in t)):
   rows=[v for v in t if v['pid']==pid]
   for key in ['core50']+(['noHHQ']if g=='alpha_HHQ' else []):tree_analysis(g,key,rows,pid)
 write(out/'terminal_cases.tsv',nearest);write(out/'adjacent_sides.tsv',comps)
 write(out/'gains_losses.tsv',gains);write(out/'leaf_states.tsv',mixed)
 c=db(2,4);e=c.execute
 e(f"create view n as from read_csv('{out}/terminal_cases.tsv',header=true,delim='\t')")
 assert e("select count(distinct query_id) from n where pid in(__CA_PATTERN_001__,__CA_PATTERN_002__,__CA_PATTERN_003__,__CA_PATTERN_004__) and mask='core50'").fetchone()[0]>0
 dump(c,"""select pid,tree,mask,stratum,count(*) n_loci,count(distinct leaf) positive_leaves,sum(has_strong_split) on_strong_side,
 count(distinct branch)filter(where has_strong_split=1) strong_sides,countif(has_strong_split=1 and neg_loci>0) mixed_side_loci,countif(same_leaf_neg>0) mixed_leaf_loci,count(neg_outside_split) with_opposite,median(distance) median_negative_distance from n group by 1,2,3,4 order by 1,2,3,4""",out/'summary.tsv')
 put(out/'DONE.json',dict(utc=now(),occurrences=len(nearest),n_rows=len(comps),sensitivity='Post hoc local trees. For each positive, smallest strong side of the unrooted split containing the tip, otherwise singleton only. Direct flanks of a strong split are the two components at its other end. Negative sister example is a different leaf with no positive and observable negative. Distances in substitutions/site. Rooting at first reference, negative or positive tip is a scenario; gain/loss cost ratios 1,2,0.5; ties favor fewer gains. Mixed and unknown leaves have no constrained state. No timing, probability of events or direction inferred.'))
if __name__=='__main__':
 nearest=[];comps=[];gains=[];mixed=[];main()
