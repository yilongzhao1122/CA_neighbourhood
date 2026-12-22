from common import *
import itertools,math,multiprocessing as mp
out=Path('s1/arms');out.mkdir(exist_ok=True)
fields=['original_conditions','nonoverlap','same_preferred','same_only','tol10','tol30','length10','length30','edge10','edge30','GC','density','neighbor_length','local_all','radius10','radius0','radius10_noIntersection','radius0_noIntersection']
def pools(v):
 # Numeric ids are surrogates local to this target. Keep sorted full control ids in candidate_key.
 (t,q,ct,ix,same,over,r20,r10,r0,f10,f20,f30,l10,l30,e10,e30,g,d,a,ed20,ln20)=v
 b=r20 and f20
 return [b,b,b,b and same,r20 and f10,r20 and f30,r20 and l10 and ed20,r20 and l30 and v[19],r20 and e10 and v[20],r20 and e30 and v[20],b and g,b and d,b and a,b and g and d and a,r10 and f20,r0 and f20,r10 and f20 and not over,r0 and f20 and not over]
def maxdis(x,v):
 last={};n=0
 for i in sorted(x,key=lambda i:v[i][2:4]):
  ct,pos=v[i][2:4]
  if pos-last.get(ct,-100)>20:last[ct]=pos;n+=1
 return n
def greedy(rank,v):
 ct_map=collections.defaultdict(list);keep=[]
 for i in rank:
  ct,pos=v[i][2:4];a=ct_map[ct]
  if all(abs(z-pos)>20 for z in a):
   a.append(pos);keep.append(i)
   if len(keep)>=20:break
 return keep
def make(p):
 d=out/p.name;d.mkdir(exist_ok=True);ok=d/'DONE.json'
 if ok.exists():return load(ok)
 assert (p/'DONE.json').exists()
 c=db(1,3);e=c.execute
 e(f"""create table v as select target_id,control_id,c.contig,c.ord0,same_contig,overlaps_target,radius20,radius10,radius0,tol10,tol20,tol30,len10,len30,edge10,edge30,gc_match,dens_match,meanlen_match,(5*abs(c.edge_bp-z.edge_bp)<=z.edge_bp)::int edge20,(5*abs(c.aa_len-z.aa_len)<=z.aa_len)::int len20
 from '{p}/pools.parquet' p join '{p}/centers.parquet' c on c.query_id=p.control_id join '{p}/centers.parquet' z on z.query_id=p.target_id""")
 by=collections.defaultdict(list)
 for row in e('from v order by target_id,control_id').fetchall():by[row[0]].append(row)
 pairs=e(f"""select target_id,n_pool,n_max from '{p}/pairs.parquet' order by 1""").fetchall()
 dump(c,"select target_id,control_id,row_number()over(partition by target_id order by control_id)-1 as local_idx from v",d/'key.parquet')
 count=0;incl=0
 with (d/'design.tmp').open('w') as fd,(d/'sampling.tmp').open('w') as fs:
  fd.write('target_id\tarm\teligible\tmax_available\n')
  fs.write('target_id\tarm\trep\tpick\n')
  for t,nb,mx in pairs:
   v=by[t];g=[[] for _ in fields]
   for i,row in enumerate(v):
    for j,k in enumerate(pools(row)):
     if k:g[j].append(i)
   assert len(g[0])==nb and maxdis(g[0],v)==mx
   for j,F in enumerate(fields):
    fd.write(f'{t}\t{F}\t{len(g[j])}\t{mx if j==1 else len(g[j])}\n')
   for rep in range(1,31):
    pre=f'v4|{rep}|MAGdb_v1.0.0:{t}|'
    keys=[hashlib.sha256((pre+r[1]).encode()).digest() for r in v]
    rank=sorted(g[0],key=keys.__getitem__)
    for j,F in enumerate(fields):
     if j==0:ls=rank[:20]
     elif j==1:ls=greedy(rank,v)
     elif j==2:ls=sorted(rank,key=lambda i:-v[i][4])[:20]
     else:ls=sorted(g[j],key=keys.__getitem__)[:20]
     assert len(ls)==len(set(ls)) and (j==1 or len(ls)==min(len(g[j]),20))
     fs.write(t+'\t'+F+'\t'+str(rep)+'\t'+','.join(map(str,ls))+'\n');count+=1;incl+=len(ls)
 assert count==len(pairs)*len(fields)*30
 if count:
  dump(c,f"from read_csv('{d}/design.tmp',header=true,delim='\t')",d/'design.parquet')
  dump(c,f"select target_id,arm,rep::utinyint rep,coalesce(string_split(pick,',')::integer[],[]::integer[]) as indices from read_csv('{d}/sampling.tmp',header=true,delim='\t',all_varchar=true)",d/'sampling.parquet')
  assert e(f"select count(*),sum(len(indices)) from '{d}/sampling.parquet'").fetchone()==(count,incl)
 else:
  dump(c,"select ''::varchar target_id,''::varchar arm,0::bigint eligible,0::bigint max_available limit 0",d/'design.parquet')
  dump(c,"select ''::varchar target_id,''::varchar arm,1::utinyint rep,[]::integer[] as indices limit 0",d/'sampling.parquet')
 for x in ['sampling.tmp','design.tmp']:(d/x).unlink()
 a=dict(part=p.name,targets=len(pairs),rows=count,selected=incl,utc=now(),files={f.name:digest(f) for f in d.glob('*.parquet')})
 put(ok,a);c.close();return a
if __name__=='__main__':
 pts=sorted(p.parent for p in Path('s1/data').glob('*/DONE.json'))
 put(out/'design.json',dict(arms=fields,nested=[1,3,5,10,20],seeds='sha256(v4|rep|MAGdb_v1.0.0:target_id|control_id), rep 1..30',truncated_to_available=True,max_nonoverlap='earliest interval finish; independent of greedy sample',GC_absolute=.025,density_relative=.1,local_mean_protein_relative=.1,config_sha=digest('CA_context_v4/inputs/design.json')))
 totals=collections.Counter()
 with mp.get_context('fork').Pool(max(1,len(os.sched_getaffinity(0))//2)) as pl:
  for i,r in enumerate(pl.imap_unordered(make,pts),1):
   totals.update({k:r[k] for k in ['targets','rows','selected']});print(now(),i,r['part'],totals,flush=True);put('state/progress_arms.json',dict(utc=now(),parts=i,totals=totals))
 if sys.argv[1]=='full':
  assert Path('state/convert.OK').exists() and totals['targets']==25169
  c=db(4)
  dump(c,"""select arm,k,rep,count(*) n_targets,countif(len(indices)>=k) reached,countif(len(indices)=0) none_available,sum(least(k,len(indices))) selected,countif(len(indices)<k and max_available>=k) greedy_short from 's1/arms/p*/sampling.parquet' join 's1/arms/p*/design.parquet' using(target_id,arm) cross join (select unnest([1,3,5,10,20]) k) group by all order by 1,2,3""",out/'counts.tsv')
  put(out/'FREEZE.json',dict(utc=now(),targets=totals['targets'],rows=totals['rows'],hashes={str(p):digest(p) for p in out.glob('p*/DONE.json')}))
