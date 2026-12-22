"""Compare induced unrooted splits on the same MAG and center, preserving all ties outside the RF matrix."""
import csv,sys,itertools,hashlib,json,os,math,datetime
from functools import lru_cache
from pathlib import Path
from collections import defaultdict,Counter
from Bio import Phylo
import numpy as np
from scipy.stats import spearmanr
sys.setrecursionlimit(10000)
def rows(path):
 with open(path,encoding='utf-8-sig')as f:return list(csv.DictReader(f,delimiter='\t'))
def out(f,x):
 if not x:return
 dest=d/(f+'.tsv')
 tmp=dest.with_suffix('.pending')
 with tmp.open('w',encoding='utf8',newline='')as h:
  w=csv.DictWriter(h,list(x[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(x)
 tmp.replace(dest)
def hashstr(s):return hashlib.sha256(s.encode()).hexdigest()
def priority(s):return hashstr('v4|tree_compare|'+s)
def canon(a,t):
 b=t-a;return min([a,b],key=lambda k:(len(k),sorted(k)))
def ok(q,fast):
 if q.is_terminal():return False
 if fast:return (q.confidence or 0)>=.95
 ab=(q.name or '').split('/')
 return len(ab)>=2 and float(ab[0])>=80 and float(ab[1])>=95
class Tree:
 def __init__(self,p):
  self.p=str(p);self.fast=str(p).endswith('.nwk')
  tr=Phylo.read(p,'newick');self.root=tr.root;self.idx={};self.up={};self.dep={tr.root:0.}
  for v in tr.find_clades(order='preorder'):
   for u in v.clades:
    self.up[u]=v;self.dep[u]=self.dep[v]+max(0.,u.branch_length or 0.)
   if v.is_terminal():self.idx[v.name]=v
  assert len(self.idx)==len(tr.get_terminals())
 def restrict(self,us):
  t=frozenset(range(len(us)));z=defaultdict(set);anc={}
  for j,u in enumerate(us):
   v=self.idx[u]
   while v!=self.root:z[v].add(j);v=self.up[v]
  mat=np.zeros((len(t),)*2);s=set();strong=set()
  for v,x in z.items():
   l=frozenset(x)
   if not t-l:continue
   if 1<len(l)<len(t)-1:
    h=canon(l,t);s.add(h)
    if ok(v,self.fast):strong.add(h)
   a=np.ix_(list(l),list(t-l));mat[a]+=max(0.,v.branch_length or 0.)
  assert len(s)<=max(0,len(t)-3)
  return s,strong,mat+mat.T
@lru_cache(None)
def tree(p):return Tree(p)
def overlap(s,b,t):return bool(s&b and s-b and b-s and t-(s|b))
def collapse(x):
 z=defaultdict(set)
 for row in x:z[row[0]].add(row[1])
 return z
def mapping(rows0,src):
 z=defaultdict(set)
 for i,u in rows0:
  if u in tree(src).idx:z[i].add(u)
 return z
def both(a,b):
 ca=Counter(u for i in a for u in a[i]);cb=Counter(u for i in b for u in b[i])
 inter=a.keys()&b.keys();mags=Counter(i.split('_')[0] for i in inter)
 available=[];drops={}
 for i in sorted(inter,key=priority):
  mag=i.split('_')[0]
  if len(a[i])!=1 or len(b[i])!=1 or mags[mag]>1:drops[i]='multiple_centers_or_copies';continue
  x,y=next(iter(a[i])),next(iter(b[i]))
  available.append((i,x,y))
 return inter,available,drops
def comp(case,key1,key2,x,y):
 p,a=x;q,b=y;inter,available,drops=both(a,b)
 head=dict(case=case,left=key1,right=key2)
 A=Counter(u for i,u,v in available);B=Counter(v for i,u,v in available)
 for mode in ('blinded','unique'):
  keep=[];used=set();seen=set()
  for i,u,v in available:
   reason='used'
   if mode=='unique'and(A[u]>1 or B[v]>1):reason='nonunique_domain'
   elif u in used or v in seen:reason='shared_domain'
   else:
    keep.append((i,u,v));used.add(u);seen.add(v)
   joins.append(dict(**head,subset=mode,query_id=i,leaf_a=u,leaf_b=v,reason=reason))
  for i,t in drops.items():joins.append(dict(**head,subset=mode,query_id=i,leaf_a=','.join(sorted(a[i])),leaf_b=','.join(sorted(b[i])),reason=t))
  keep.sort();n=len(keep);tot=frozenset(range(n))
  row=dict(**head,subset=mode,common_loci=len(inter),unambiguous=len(available),n=n,A=None,B=None,shared=None,RF=None,nRF=None,A_supported=None,B_supported=None,both_supported=None,conflicting_A=None,conflicting_B=None,same_nearest=None,distance_rho=None,input_a=str(p),input_b=str(q))
  if n>=4:
   h,l,v=tree(p).restrict([u for i,u,w in keep]);g,r,w=tree(q).restrict([w for i,u,w in keep])
   badl={s for s in l if any(overlap(s,b,tot) for b in r)}
   badr={s for s in r if any(overlap(s,b,tot) for b in l)}
   ix=np.triu_indices(n,1)
   rho=spearmanr(v[ix],w[ix]).statistic if np.ptp(v[ix])and np.ptp(w[ix])else None
   np.fill_diagonal(v,np.inf);np.fill_diagonal(w,np.inf)
   near=sum(any(np.isclose(va,va.min(),rtol=1e-8,atol=1e-12)&np.isclose(wa,wa.min(),rtol=1e-8,atol=1e-12)) for va,wa in zip(v,w))
   row.update(A=len(h),B=len(g),shared=len(h&g),RF=len(h^g),nRF=len(h^g)/(len(h)+len(g))if h or g else None,A_supported=len(l),B_supported=len(r),both_supported=len(l&r),conflicting_A=len(badl),conflicting_B=len(badr),same_nearest=near,distance_rho=rho)
   if mode=='blinded':
    for s in sorted(l|r,key=lambda t:(len(t),sorted(t))):
     edges.append(dict(**head,left_strong=int(s in l),right_strong=int(s in r),conflict=int(s in badl or s in badr),side_size=len(s),common_n=n,small_side='|'.join(keep[j][0] for j in sorted(s))))
  results.append(row)
def process(case,sets):
 if hosts:
  labels=set().union(*(set(m)for p,m in sets.values()))
  for name,path in hostpaths.items():
   y=mapping([(u,u.split('_')[0]) for u in labels],path)
   if y:sets[name]=(path,y)
 for (ka,x),(kb,y) in itertools.combinations(sets.items(),2):
  if hosts!=bool(ka.startswith('host')or kb.startswith('host')):continue
  if ka.endswith('.80')or kb.endswith('.80'):
   if hosts or ka.split('.')[0]!=kb.split('.')[0]:continue
  comp(case,ka,kb,x,y)
def main_cases():
 part=Path('s4/expanded_partners');loc=Path('s4/local_cases')
 for pid in sorted({q['pid']for q in rows(part/'jobs.tsv')}):
  sets={}
  for k in sorted(part.glob(pid+'_*')):
   fs=rows(k/'loci.tsv')
   for suf in ['50','80']:
    p=k/('core'+suf+'.treefile');key='pos'+k.name.split('_')[-1]+('.80'if suf=='80'else '')
    sets[key]=(p,mapping([(r['target'],r['leaf'])for r in fs if r['selection']=='tree'],p))
  for k in sorted(loc.glob('*/leaves.tsv')):
   p=k.parent/'core50.treefile'
   sub=[r for r in rows(k) if r['pid']==pid and r['y']=='1']
   if sub:sets[k.parent.name]=(p,mapping([(r['query_id'],r['leaf'])for r in sub],p))
  process(pid,sets)
def nar_cases():
 z=Path('s5/nar');sets={}
 p=z/'CA/core50.treefile';f=rows(z/'focal.tsv')
 sets['beta']=(p,mapping([(r['query_id'],r['leaf'])for r in f],p))
 for k in ['NarG','NarH','NarI','NarK']:
  key=z/k;vals=rows(key/'loci.tsv')
  for suf in ['50','80']:
   p=key/('core'+suf+'.treefile');tag='.80'if suf=='80'else ''
   if k!='NarK':sets[k+tag]=(p,mapping([(r['query_id'],r['leaf']) for r in vals],p));continue
   for idx in [-7,-6]:
    sets[k+str(idx)+tag]=(p,mapping([(r['query_id'],r['leaf'])for r in vals if int(r['relative_ORF'])==idx],p))
  if k=='NarK'and not hosts:
   tips=sorted(tree(p).idx)
   for key in ['core50','core80']:
    base=z/k/(key+'.treefile');alltips=sorted(tree(base).idx);assert alltips==tips
    ids=defaultdict(set)
    for r in vals:
     if r['leaf']in alltips:ids[r['leaf']].add((r['mag_key'],int(r['relative_ORF'])))
    s,strong,mt=tree(base).restrict(alltips)
    for u in sorted(strong,key=lambda a:(len(a),sorted(a))):
     l=[b for j in sorted(u)for b in ids[alltips[j]]];r=[b for j in sorted(set(range(len(alltips)))-u)for b in ids[alltips[j]]]
     multi.append(dict(mask=key,split=hashstr('|'.join(alltips[j]for j in sorted(u)))[:16],n_left=len(u),n_right=len(alltips)-len(u),MAG_overlap=len({a for a,b in l}&{a for a,b in r}),left_7=sum(b==-7 for a,b in l),left_6=sum(b==-6 for a,b in l),right_7=sum(b==-7 for a,b in r),right_6=sum(b==-6 for a,b in r),leaves='|'.join(alltips[j] for j in sorted(u))))
 process('nitrate',sets)
if __name__=='__main__':
 from post import waitstage
 stage=sys.argv[1];hosts=stage in ('host','extended')
 waitstage('expanded_partners')
 if stage=='extended':waitstage('host_extra');waitstage('host_local')
 if stage=='host':waitstage('host')
 hostpaths={'host_bac120':Path('s4/hosts/bac120.nwk'),'host_ar53':Path('s4/hosts/ar53.nwk')} if stage=='host' else {f'host_{key}':Path(f's4/hosts/{key}/bac120/core.treefile') for key in ['focal','extended']}
 d=Path('s4/comparison')/('expanded_'+stage);d.mkdir(parents=True,exist_ok=True)
 results=[];joins=[];edges=[];multi=[]
 if stage in ['pilot','cases','host','extended']:main_cases()

 out('pairs',results);out('correspondence',joins);out('supported_edges',edges);out('copies',multi)
 assert results and all(q['n']<=q['unambiguous']<=q['common_loci']for q in results)
 meta=dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),rows=len(results),estimable=sum(q['n']>=4 for q in results),method='Induced unrooted bipartitions on shared MAG and center IDs; exclude multiple loci per intersecting MAG and ambiguous copies. Keep one representative of identical domain tips by precomputed v4|tree_compare|SHA ordering (blinded) or remove all multiply represented tips (unique). IQ 80/95 both, FastTree local >=.95 separately. Collapsed paths count once with any supported original edge. Conflict requires incompatible supported splits on both trees. nRF = RF / total nontrivial splits. Distances and nearest tie intersections descriptive only. never infer transfer from nRF.')
 (d/'DONE.json').write_text(json.dumps(meta,ensure_ascii=False,indent=1)+'\n',encoding='utf8')
 print(meta)
