"""Recover every anonymous pattern occurrence in one original, all-CA, or ordinary candidate window. No minimum support."""
from common import *
from itertools import combinations
from functools import lru_cache
import math
def pos(j):return j-10 if j<10 else j-9
def limits(a):
 l=sum(bool(x) for x in a[:10]);r=sum(bool(x)for x in a[10:])
 assert [bool(x)for x in a]==[10-l<=i<10+r for i in range(20)]
 return l,r
@lru_cache(None)
def masks(l,r):
 p=list(range(10-l,10+r));v=collections.defaultdict(list)
 for j in p:
  for z in [1,2]:v[z].append((j,))
 for t in combinations(p,2):
  for z in [3,5,6,7]:v[z].append(t)
 for a in range(l+1):
  for b in range(r+1):
   if a+b<3:continue
   inner=tuple(range(10-a,10+b));end=set()
   if a:end.add(10-a)
   if b:end.add(9+b)
   for skip in range(min(2,a+b-3)+1):
    for h in combinations([j for j in inner if j not in end],skip):
     core=tuple(i for i in inner if i not in h)
     for k,g in [(4,0),(8,1),(9,2)]:
      if skip<=g:v[k].append(core)
 return v
def decode(arr,typ,fx,label,ids):
 for k,patterns in sorted(masks(*limits(arr)).items()):
  for t in patterns:
   if typ and k not in typ:continue
   rel=[pos(j)for j in t]
   toks=[arr[j]for j in t]
   fam=[fx[abs(x)] for x in toks];strand=['→' if x>0 else '←' for x in toks]
   items=[(f'{v:+d}' if k in (2,3,4)else '上游' if v<0 else '下游')+' '+f+(' '+s if k in(2,3,4,7,8,9)else '')for v,f,s in zip(rel,fam,strand)]
   if k in (1,5):title=label+' 周围含 '+' 与 '.join(sorted(fam))
   else:
    i=sum(j<0 for j in rel);items.insert(i,label+' →');title=' / '.join(items)
   gaps=max([0]+rel)-min([0]+rel)-len(t)
   if k in (8,9):title+=' （至多插入'+str(k-7)+'个 ORF）'
   yield dict(kind=k,mask=sum(1<<i for i in t),key=ids.get((k,sum(1<<i for i in t)),'singleton_window' if ids else 'lookup_not_requested'),n_core=len(t),copies=len(set(fam))<len(fam),positions=','.join(map(str,rel)),strands=''.join(strand),intervening=gaps,arrangement=title)
def export(q,path,which='union',types=None):
 assert which in ['union','pool','bilateral']
 c=db(3,5);e=c.execute
 base='s2/'+which
 if which=='pool':
  key='s3/resampling/assigned_ids.parquet';alias='cid';name='query_id'
 else:key=base+'/key.parquet';alias='wid';name='center_query_id'
 x=e(f"select {alias} from '{key}' where {name}=?",[q]).fetchone()
 if not x:raise ValueError('Unknown window ID')
 wid=x[0];arr=e(f"select * exclude({alias}) from '{base}/matrix.parquet' where {alias}=?",[wid]).fetchone()
 a=e("select CA_class from 's1/anchors.parquet' where query_id=?",[q]).fetchone()
 label=load('CA_context_v4/inputs/design.json')['existing_class_mapping'][a[0]]['label'] if a else '普通中心'
 di='union' if which=='pool'else which
 ids=tuple(sorted(set([0]+[abs(t)for t in arr])))
 names=dict(e(f"select fid,family_id from 's2/{di}/dict.parquet' where fid in {ids}").fetchall())
 names={n:'匿名家族['+k+']' for n,k in names.items()}
 assigned={}
 if which!='pool':
  rx=e(f"""select kind,mask,h.pid from (select pid,mask from '{base}/hits.parquet' where wid={wid})h join (select pid,kind from '{base}/patterns.parquet')p using(pid)""").fetchall()
  assigned={(k,m):pid for k,m,pid in rx};assert len(rx)==len(assigned)
 rows=[dict(center_query_id=q,source=which,window=wid,**r) for r in decode(arr,types,names,label,assigned)]
 if not rows:
  atomic(path,'center_query_id\tsource\twindow\tkind\tmask\tkey\tn_core\tcopies\tpositions\tstrands\tintervening\tarrangement\n')
 else:write(path,rows)
 if not types:assert not set(assigned)-{(v['kind'],v['mask'])for v in rows}
 return len(rows)
def qc():
 d=Path('s2/recover');d.mkdir(exist_ok=True);c=db(4,7);e=c.execute
 assert len(masks(10,10)[3])==190 and len(masks(10,10)[4])==115
 for l in range(11):
  for r in range(11):
   for z,v in masks(l,r).items():assert len(v)==len(set(v))
 rows=[]
 for scope in ['union','pool']:
  src='s2/'+scope
  a='+'.join(f'(p{i}<>0)::int'for i in range(10));b='+'.join(f'(p{i}<>0)::int'for i in range(10,20))
  err=' or '.join(f'((p{i}<>0)<>(l>={10-i}))' if i<10 else f'((p{i}<>0)<>(r>={i-9}))'for i in range(20))
  stats=e(f"""with x as (select *,({a}) l,({b}) r from '{src}/matrix.parquet') select l,r,count(*),countif({err}) from x group by 1,2""").fetchall()
  assert not sum(m for _,_,_,m in stats)
  write(d/(scope+'_visibility.tsv'),[dict(left_n=l,right_n=r,n=n,**{'kind'+str(k):len(masks(l,r).get(k,()))for k in range(1,10)}) for l,r,n,_ in sorted(stats)])
  counts=dict(e(f"select kind,sum(embeddings) from read_csv('{src}/summary.tsv',header=true,delim='\t')group by 1").fetchall())
  for typ in range(1,10):
   n=sum(len(masks(l,r).get(typ,()))*z for l,r,z,_ in stats)
   assert n>=counts[typ]and(typ>2 or counts[typ]==n)
   rows.append(dict(scope=scope,kind=typ,all_embeddings=n,materialized=counts[typ],recoverable_single_window_embeddings=n-counts[typ]))
 write(d/'accounting.tsv',rows)
 x=export('__CA_LOCUS_002__',d/'worked.tsv')
 n=sum(map(len,masks(10,10).values()));assert x==n
 put(d/'DONE.json',dict(utc=now(),n_patterns_in_full_window=n,meaning='The 20-token matrix + generation rules encode all singleton window embeddings, including multiple alignments per window. Multi-neighbor keys explicitly indexed at >=2 different windows including ordinary centers; family kinds retain every key. No reference to annotation.'))
if __name__=='__main__':
 if sys.argv[1]=='qa':qc()
 else:print(export(sys.argv[1],Path(sys.argv[2]),sys.argv[3]if len(sys.argv)>3 else 'union',set(map(int,sys.argv[4].split(',')))if len(sys.argv)>4 else None))
