from common import *
from post import waitstage
from tree_compare import tree,rows,ok,priority
import numpy as np
from collections import defaultdict
stage=sys.argv[1]; assert stage in ['full','regional']
if stage=='full':
 waitstage('host');trees={'bac120':'s4/hosts/bac120.nwk','ar53':'s4/hosts/ar53.nwk'}
else:
 for task in ['host_local','host_extra']:waitstage(task)
 trees={k:'s4/hosts/'+k+'/bac120/core.treefile'for k in ['extended','focal']}
z=Path('s4/comparison')/('neighbors_'+stage);z.mkdir(exist_ok=True)
c=db(2,6);e=c.execute
f=rows('s5/regions/ani/focus.tsv');com=rows('s5/regions/closest_other.tsv')
def mag(q):return q.split('_')[0]
def pset(a):return sorted(set(a))
def layer(t):
 order=[];children=defaultdict(list);edges={};idx={}
 for u in t.dep:
  idx[u]=len(order);order.append(u)
 for u in order:
  j=idx[u]
  for ch in u.clades:
   k=idx[ch];children[j].append(k);edges[k]=t.dep[ch]-t.dep[u]
 return order,children,edges,idx
def nearest(valid):
 # Two dynamic passes. The upstream message to child j excludes every descendant of j.
 down=[(float('inf'),'')]*n;up=down.copy()
 for k in range(n-1,-1,-1):
  if k in children:
   down[k]=min((down[ch][0]+edges[ch],down[ch][1])for ch in children[k])
  elif nodes[k].name in valid:down[k]=(0.,nodes[k].name)
 for k,kids in children.items():
  for j in kids:
   b=min([up[k]]+[(down[ch][0]+edges[ch],down[ch][1]) for ch in kids if j!=ch])
   up[j]=b[0]+edges[j],b[1]
 return {m:up[v]for m,v in index.items()}
def all_dist(m):
 # Exact distances to all host leaves for ranking individual comparisons.
 k=index[m];cost={k:0.};stack=[k]
 while stack:
  u=stack.pop()
  for w in adj[u]:
   if w in cost:continue
   cost[w]=cost[u]+edges[max(u,w)];stack.append(w)
 return {v:cost[i]for v,i in index.items()}
def pairsets(key):
 for r in f:
  yield dict(pid=r['pid'],case='different_CA',q=r['q1'],other=r['q2'],context_shared=r['same_tokens'],ani=r['ani'],bridge=r['all_bridge'],adjacent=r['both_flanks'])
 for r in com:
  yield dict(pid=r['pid'],case=r['slot_status'],q=r['carrier'],other=r['comparator'],context_shared=r['n_shared'],ani='',bridge='',adjacent=r['touching'])
def pairrows(key):
 lists=defaultdict(list);recs=list(pairsets(key))
 for r in recs:
  a,b=mag(r['q']),mag(r['other'])
  r.update(tree=key,distance=None,rank_a=None,rank_b=None,sister_tips=None,support=None,strong=None,assess='outside_host_tree')
  if a not in index or b not in index:continue
  if a==b:r.update(distance=0.,assess='same_host');continue
  r['assess']='comparable'
  lists[a].append((b,'a',r));lists[b].append((a,'b',r))
  j,k=index[a],index[b]
  if parents[j]==parents[k]:center=parents[j];r['sister_tips']=1
  else:r['sister_tips']=0;continue
  edge=nodes[center] if center!=0 else next(x for x in nodes[center].clades if x not in (nodes[j],nodes[k]))
  r['support']=edge.confidence if t.fast else edge.name;r['strong']=int(ok(edge,t.fast))
 for m,others in lists.items():
  dc=all_dist(m);ds=np.array(list(dc.values()))
  for g,col,r in others:
   if r['distance']is not None:assert abs(r['distance']-dc[g])<1e-9
   r.update({'rank_'+col:1+sum((ds<dc[g]-1e-10).astype(int))-int(0<dc[g]-1e-10),'distance':dc[g]})
 pairs.extend(recs)
def nearestrows(key):
 e('create or replace table hosts as select unnest(?) as mag_key',[list(index)])
 q="""select pid,CA_class,mag_key,max(y) y,count(*)n,count(y)obs,sum(y)pos,
 min(query_id)filter(where y=1)as hit,min(query_id)filter(where y=0) as miss
 from 's4/atlas/case_states.parquet' semi join hosts using(mag_key) group by 1,2,3"""
 e('create or replace table stats as '+q)
 for pid,k in e("select distinct pid,CA_class from stats where y=1 order by 1,2").fetchall():
  tr=dicts(e('from stats where pid=? and CA_class=? order by mag_key',[pid,k]))
  pos={r['mag_key']:r['hit'] for r in tr if r['y']==1}
  neg={r['mag_key']:r['miss'] for r in tr if r['y']==0 and r['n']==r['obs']}
  diff=dict(e("select mag_key,min(hit)from stats where pid=?and CA_class<>?and y=1 group by 1",[pid,k]).fetchall())
  v=[dict(tree=key,pid=pid,CA_class=k,mag_key=m,positive=pos[m],positive_mags=len(pos),all_observed_negative_mags=len(neg),other_type_positive_mags=len(diff))for m in sorted(pos)]
  for label,a in zip(['positive','negative','other_positive','all'],[pos,neg,diff,index]):
   nn=nearest(a)if a else {}
   for r in v:
    distance,h=nn.get(r['mag_key'],(None,None))
    r[label+'_near']=h if label=='all' else a.get(h)
    r[label+'_dist']=distance if h else None
    assert r['mag_key']!=h
  rec.extend(v)
  qa=(v[0]['mag_key'],v[0]['all_near']) if v else None
  if qa and len(tr)>0:
   dd=all_dist(qa[0]);assert abs(dd[qa[1]]-v[0]['all_dist'])<1e-8
   for label,a in zip(['positive','negative','other_positive','all'],[pos,neg,diff,index]):
    exact=min((dd[other]for other in a if other!=qa[0]),default=None);fast=v[0][label+'_dist']
    assert exact==fast or (fast!=None and abs(exact-fast)<1e-8)
pairs=[];rec=[]
for key,p in trees.items():
 t=tree(p);nodes,children,edges,idx=layer(t);n=len(nodes);index={k:idx[u]for k,u in t.idx.items()}
 parents={ch:k for k,vs in children.items()for ch in vs};adj=defaultdict(list)
 for k,v in parents.items():adj[k].append(v);adj[v].append(k);assert v<k
 nearestrows(key);pairrows(key)
 print(now(),key,n,len(index),len(rec),len(pairs),flush=True)
write(z/'positive_neighbors.tsv',rec);write(z/'paired_hosts.tsv',pairs)
dump(c,f"""select tree,pid,CA_class,count(*)positive_hosts,min(all_observed_negative_mags)negatives,countif(negative_dist<positive_dist)closer_negative,countif(negative_dist>positive_dist)closer_positive,median(positive_dist)med_pos,median(negative_dist)med_neg
 from read_csv('{z}/positive_neighbors.tsv',delim='\t',header=true,sample_size=-1)group by 1,2,3 order by 1,2,3""",z/'summary.tsv')
put(z/'DONE.json',dict(utc=now(),trees=trees,pairs=len(pairs),positive=len(rec),method='All environmental loci in available marker-tree MAGs. Positive = any positive center in that group. Negative requires every such center observable with no instance. Exclude own MAG. Distance is sum of host branch lengths, exact ties use lexicographic MAG ID. Pair ranks count strictly closer other tips. Descriptive, unequal availability. Independent traversal check on one tip per PID, group and tree.'))
