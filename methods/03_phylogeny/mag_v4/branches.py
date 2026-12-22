from ca_tree import *
import io,numpy as np,pandas as pd
def side(s,tot):
 a=frozenset(s);b=tot-a
 return min([a,b],key=lambda s:(len(s),tuple(sorted(s))))
def parse(s):
 if isinstance(s,Path):s=s.read_text()
 s=re.sub(r'\{(\d+)\}',r'[\1]',s)
 t=Phylo.read(io.StringIO(s),'newick')
 total=frozenset(q.name for q in t.get_terminals())
 v={}
 for q in t.find_clades():
  if q==t.root:continue
  keys=side([p.name for p in q.get_terminals()],total)
  assert keys not in v
  v[keys]=q
 assert len(v)==2*len(total)-3,(len(v),len(total))
 return t,total,v
def sup(q):
 if not q or q.is_terminal():return 0,0
 st=str(q.name or '0/0').split('/')
 return float(st[0]),float(st[1])
def strong(q):
 a,b=sup(q);return a>=80 and b>=95
def bid(group,s):return group+'_'+H('|'.join(sorted(s)))[:16]
def relations(total,keys,x):
 candidates=[s if s<x else total-s for s in keys if s<x or (total-s)<x]
 candidates.sort(key=lambda s:-len(s));a=candidates[0];b=x-a
 assert side(b,total) in keys
 return tuple(sorted([a,b],key=lambda t:(len(t),sorted(t))))
def main(g,key='core50'):
 d=root/g;out=d/('branch_'+key);out.mkdir(exist_ok=True)
 p=d/('place_'+key)
 tips=fa(d/(key+'.afa'));qs=fa(d/'remaining.faa')
 assert not qs or (p/'DONE.json').exists()
 tr,total,v=parse(d/(key+'.treefile'))
 s4=set(k for k,q in v.items() if strong(q))
 pairs=sorted(s4,key=lambda t:(len(t),sorted(t)))
 ids={k:bid(g,k) for k in v}
 # Topologically terminal, strongly supported sides are disjoint. No context or labels are considered.
 chosen=[k for k in pairs if not any(t<k for t in pairs)]
 assert sum(map(len,chosen))==len(set().union(*chosen))
 ref={r['leaf']:r['role'] for r in tsv(root/'references.tsv') if r['tree']==g and r['status']=='included'}
 sc={}
 if key=='core50':
  _,univ,z=parse(d/'sites.cf.branch');assert univ==total
  with open(d/'sites.cf.stat') as f:rows={int(r['ID']):r for r in csv.DictReader((l for l in f if not l.startswith('#')),delimiter='\t')}
  sc={k:rows[int(t.confidence)] for k,t in z.items() if not t.is_terminal()}
 detail=[];flanks=[];edges=[]
 for k,node in v.items():
  if node.is_terminal():continue
  a,b=sup(node)
  nr=collections.Counter(ref[u] for u in k if u in ref)
  detail.append(dict(branch=ids[k],tree=g,sh=a,uf=b,scf=sc.get(k,{}).get('sCF','NA'),scf_n=sc.get(k,{}).get('sN','NA'),length=node.branch_length,
    strong=int(k in s4),terminal_strong=int(k in chosen),n_tips=len(k),n_ref=sum(nr.values()),roles=json.dumps(nr,sort_keys=True),tips=','.join(sorted(k))))
  if k in s4:
   for i,s in enumerate([k,*relations(total,v,total-k)]):
    flanks.append(dict(branch=ids[k],side=['inside','sister1','sister2'][i],tips=','.join(sorted(s)),n=len(s),edge=ids[side(s,total)],strong=int(side(s,total)in s4)))
 write(out/'splits.tsv',detail)
 if flanks:write(out/'sisters.tsv',flanks)
 fine={u:ids[k] for k in chosen for u in k}
 if qs:
  et,ev,ek=parse(p/'edge_tree.nwk')
  assert ev==total and set(ek)==set(v)
  nums={k:int(x.comment) for k,x in ek.items()}
  assert set(nums.values())==set(range(len(ek)))
 else:nums={k:j for j,k in enumerate(v)}
 # Each query has a probability mass strictly inside every tested bipartition and strictly inside each sister.
 cuts=[frozenset(r['tips'].split(',')) for r in flanks]
 M=np.zeros((len(v),len(cuts)),dtype='f8')
 terminal=np.zeros((len(v),len(chosen)),dtype='f8')
 for k in v:
  n=nums[k]
  for j,b in enumerate(cuts):
   if k<b or (total-k)<b:M[n,j]=1
  for j,b in enumerate(chosen):
   if k<b or (total-k)<b:terminal[n,j]=1
  edges.append(dict(edge=n,split=ids[k],n=len(k),tips=','.join(sorted(k)),terminal_strong=','.join(ids[b]for b in chosen if k<b or (total-k)<b)))
 assert all(terminal.sum(1)<=1)
 write(out/'edges.tsv',edges)
 assignments=[];links=[];weights=[]
 def assign(u,kind,y,term,w,top=None):
  good=np.where(term>=.7)[0];best=np.argmax(term) if len(term) else None
  assignments.append(dict(tree=g,leaf=u,kind=kind,role=ref.get(u,''),branch=ids[chosen[good[0]]] if len(good) else 'NA',max_inside=max(term,default=0),outside_terminal=max(0.,1.-sum(term)),best_lwr=top if top!=None else 'NA'))
  for j in range(0,len(cuts),3):
   z=y[j:j+3];idx=int(np.argmax(z))
   if z[idx]>=.7:links.append((flanks[j]['branch'],u,idx,float(z[idx]),max(0.,1-sum(z))))
  if w is not None:
   for i in np.where(term>=.001)[0]:weights.append((u,ids[chosen[i]],term[i]))
 for u in sorted(total):assign(u,'reference' if u in ref else 'backbone',[int(u in k) for k in cuts],np.array([int(u in k) for k in chosen]),None)
 if qs:
  for path in sorted(load(p/'DONE.json')['jplace']):
   x=load(Path(path)/'epa_result.jplace');wi=x['fields'].index('like_weight_ratio');ei=x['fields'].index('edge_num')
   labels=[r['n'][0] for r in x['placements']];a=np.zeros((len(labels),len(v)))
   for i,r in enumerate(x['placements']):
    assert len(r['n'])==1
    for h in r['p']:a[i,int(h[ei])]=h[wi]
   assert np.max(abs(a.sum(1)-1))<1e-6
   for u,tm,te,w in zip(labels,a@M,a@terminal,a):assign(u,'placed',tm,te,w,max(w))
   print(now(),path,len(assignments),flush=True)
 got={r['leaf'] for r in assignments};assert len(got)==len(assignments)
 for u in sorted(set(qs)-got):assign(u,'unplaced',np.zeros(len(cuts)),np.zeros(len(chosen)),None)
 write(out/'assignments.tsv',assignments)
 c=db(3,6);e=c.execute
 for name,rows,cols in [('sister_members',links,['branch','leaf','side','mass','unassigned']),('terminal_weights',weights,['leaf','branch','mass'])]:
  frame=pd.DataFrame(rows,columns=cols);c.register('fr',frame)
  dump(c,'from fr',out/(name+'.parquet'));c.unregister('fr')
 e(f"""create table mapping as select * from read_csv('{out}/assignments.tsv',delim='\t',header=true,nullstr='NA')""")
 dump(c,f"""select * from 's4/domain_map.parquet' m join mapping using(tree,leaf) where m.tree='{g}'""",out/'loci.parquet')
 stats=e(f"select count(*),count(distinct query_id),count(branch),count(distinct branch) from '{out}/loci.parquet'").fetchone()
 assert stats[:2]==e(f"select count(*),count(distinct query_id) from 's4/domain_map.parquet' where tree='{g}'").fetchone()
 put(out/'DONE.json',dict(utc=now(),counts=stats,tree=g,mask=key,internal=len(detail),strong=len(s4),terminal_strong=len(chosen),leaves=len(assignments),method='unrooted, smaller-side split, SH>=80 and UFBoot>=95, no proper strong subset; sum LWR strictly inside excludes boundary and unassigned edges, >=0.70; no physiological or class assignment',sha=digest(out/'loci.parquet')))
 print(g,stats,len(s4),len(chosen))
def check_stability(g):
 d=root/g;tr,total,v=parse(d/'core50.treefile');details=[]
 for alt,*_ in load(d/'variants.json')['alternatives']+([['noHHQ']]if g=='alpha_HHQ'else []):
  _,u,z=parse(d/(alt+'.treefile'))
  for k,n in v.items():
   if n.is_terminal():continue
   s=side(k&u,u);identified=len(s)>=2
   q=z.get(s);a,b=sup(q)
   details.append(dict(branch=bid(g,k),alt=alt,main_strong=strong(n),retained_tips=len(u),testable=identified,present=identified and q is not None,sh=a,uf=b,alt_strong=strong(q) if q else False))
 write(d/'stability.tsv',details)
if __name__=='__main__':
 for g in sys.argv[1:]:
  d=root/g
  for mask in ['core50']+(['noHHQ'] if g=='alpha_HHQ' and (d/'place_noHHQ/DONE.json').exists() else []):
   if not (d/('branch_'+mask)/'DONE.json').exists():main(g,mask)
  if (d/'variants.json').exists() and (g!='alpha_HHQ' or (d/'noHHQ.treefile').exists()):check_stability(g)
