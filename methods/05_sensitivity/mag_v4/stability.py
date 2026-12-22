from armread import *
import pandas as pd,concurrent.futures as cf
root=d/'stability';root.mkdir(exist_ok=True)
armnames=[r['arm']for r in csv.DictReader((d/'arms.tsv').open(),delimiter='\t')]
m=load(dest/'DONE.json')
cells=[(0,0,k)for k in range(5)]+[(0,a,2)for a in range(1,18)]+[(p,0,k)for p in range(1,4)for k in range(5)]
labels=['p%d_a%d_k%d'%(p,a,K[k])for p,a,k in cells]
def one(s):
 out=root/(s+'.parquet')
 if out.exists():return
 c=db(1,3);e=c.execute
 length,ncell,nbytes=m['files'][s]
 assert (dest/(s+'.zst')).stat().st_size==nbytes and ncell==10800*length
 v=np.empty((len(cells),length),dtype=sm)
 total=0;seen=np.zeros(length,dtype=bool)
 with (dest/(s+'.zst')).open('rb') as f:
  for idx in blocks(s):
   assert idx['offset']==f.tell();i0=idx['first_eid']-1
   n=idx['n']
   for j in range(2):
    skip=int.from_bytes(f.read(8),'little');f.seek(skip,1)
   q=readblock(f,n*360,sm).reshape(n,4,18,5)
   assert f.tell()==idx['offset']+idx['bytes']
   assert i0>=0 and i0+n<=length and not seen[i0:i0+n].any()
   seen[i0:i0+n]=True
   for j,(p,a,k) in enumerate(cells):v[j,i0:i0+n]=q[:,p,a,k]
   total+=n
 assert total==length and seen.all()
 r={'eid':np.arange(1,total+1,dtype=np.uint32)}
 for j,label in enumerate(labels):
  for i in sm.names:
   if j>=5 and i in ('min_pp','max_pp','lowerpos','upperneg','repeated'):continue
   r[label+'_'+i]=v[j][i]
 frame=pd.DataFrame(r);c.register('fr',frame)
 dump(c,'from fr',out)
 print(now(),s,length,out.stat().st_size,flush=True)
 c.close()
if __name__=='__main__':
 assert len(m['files'])==57 and sum(q[1]for q in m['files'].values())==535478731200
 with cf.ThreadPoolExecutor(3)as x:list(x.map(one,sorted(m['files'])))
 put(root/'DONE.json',dict(utc=now(),n=57,cells=labels,query='join audit/k*_results.parquet using(eid) WITHIN shard. All 360 summaries per eid and 10800 cells in results/, armread.py. valid=0 is not a zero.',files={s:(root/(s+'.parquet')).stat().st_size for s in m['files']}))
