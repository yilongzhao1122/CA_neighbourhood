from catalog import *
import pandas as pd
def engine2():
 src=Path('bin/pool.cpp');binary=Path('bin/pool.'+digest(src)[:12])
 if not binary.exists():
  subprocess.run(['g++','-std=c++17','-fopenmp','-O3','-o',str(binary)+'.tmp',src],check=True)
  Path(str(binary)+'.tmp').replace(binary)
 return binary
def runpool(b,d,matrix):
 (d/'raw').mkdir(exist_ok=True)
 subprocess.run([b,matrix,d/'raw',str(min(12,len(os.sched_getaffinity(0))))],check=True)
 assert len(list((d/'raw').glob('*.done')))==57
def qa(b):
 d=Path('s2/pool_verify');d.mkdir(exist_ok=True)
 src=Path('s2/v31/qa')
 a=np.loadtxt(str(src)+'.tsv',dtype='<i4');a[:,1:].tofile(d/'matrix.bin')
 runpool(b,d,d/'matrix.bin')
 def new():
  for p in sorted((d/'raw').glob('*.done')):
   hs=np.fromfile(p.with_suffix('.h'),'<u4').reshape(-1,2)
   z=0
   for k,r,m,n,h in np.fromfile(p.with_suffix('.p'),'<u4').reshape(-1,5).tolist():
    yield (k,r,m,n,h,tuple(map(tuple,hs[z:z+h].tolist())))
    z+=h
   assert z==len(hs)
 def ref():
  with open(str(src)+'.patterns.tsv') as f,open(str(src)+'.hits.tsv') as g:
   next(f);next(g)
   for a in f:
    i,k,r,m,n,h=map(int,a.split())
    v=[tuple(map(int,next(g).split()))for _ in range(h)]
    assert all(x[0]==i for x in v)
    yield (k,r,m,n,h,tuple(x[1:] for x in v))
   assert not g.read()
 def signature(gen):
  h=hashlib.sha256()
  for i,r in enumerate(sorted(gen),1):h.update(str(r).encode())
  return i,h.hexdigest()
 x=signature(ref());y=signature(new());assert x==y,(x,y)
 put(d/'PASS.json',dict(utc=now(),n_windows=len(a),n_signatures=x[0],ref_sha=x[1],sharded_sha=y[1],binary=digest(b),source=digest('bin/pool.cpp')))
 print('oracle',x)
def pack(c,d,stage):
 s=stage.stem;out=d/'parts';out.mkdir(exist_ok=True)
 f=out/(s+'.json')
 if f.exists():return load(f)
 n,m=map(int,stage.read_text().split())
 pat=np.memmap(stage.with_suffix('.p'),mode='r',dtype='<u4',shape=(n,5))
 hit=np.memmap(stage.with_suffix('.h'),mode='r',dtype='<u4',shape=(m,2))
 assert pat[:,4].sum()==m
 P=pd.DataFrame(pat,columns=['kind','rep','mask','nw','ne'],copy=False)
 P['pid']=np.arange(1,n+1,dtype=np.int32)
 c.register('ps',P)
 dump(c,'select pid,kind::utinyint kind,rep,mask,nw n_windows,ne n_embeddings from ps',out/(s+'_patterns.parquet'))
 c.unregister('ps')
 Ht=pd.DataFrame(hit,columns=['cid','mask'],copy=False)
 Ht['pid']=np.repeat(P.pid.to_numpy(),pat[:,4])
 c.register('hh',Ht)
 dump(c,'select pid,cid,mask from hh',out/(s+'_hits.parquet'))
 c.unregister('hh')
 stats=dicts(c.execute(f"select kind,count(*) patterns,sum(n_windows) windows,sum(n_embeddings) embeddings from '{out}/{s}_patterns.parquet' group by 1"))
 ct=c.execute(f"select count(*),min(cid),max(cid) from '{out}/{s}_hits.parquet'").fetchone()
 assert ct[0]==m and 1<=ct[1]<=ct[2]<=2174512
 q=dict(shard=s,patterns=n,hits=m,stats=stats,sha256={p.name:digest(p) for p in [stage.with_suffix('.p'),stage.with_suffix('.h'),out/(s+'_patterns.parquet'),out/(s+'_hits.parquet')]},utc=now())
 put(f,q);print(now(),s,n,m,flush=True);return q
def main():
 b=engine2();src=Path('s2/union');d=Path('s2/pool');d.mkdir(exist_ok=True)
 if not Path('s2/pool_verify/PASS.json').exists():qa(b)
 assert digest(b)==load('s2/pool_verify/PASS.json')['binary']
 if 'test' in sys.argv:return
 assert (src/'input.OK').exists()
 c=db(10,24);e=c.execute
 if not (d/'matrix.json').exists():
  e(f"create view keys0 as select cid as wid from '{src}/centers.parquet'")
  e(f"create table z as select cid as wid,relative_ORF,token from '{src}/by_part/*.parquet'")
  assert e("select count(*) from z").fetchone()[0]==42780859
  pos=list(range(-10,0))+list(range(1,11))
  fields=','.join(f"coalesce(max(token)filter(where relative_ORF={i}),0) p{j}"for j,i in enumerate(pos))
  dump(c,f"select wid as cid,{fields} from keys0 left join z using(wid) group by 1 order by 1",d/'matrix.parquet')
  mat=np.stack(list(e(f"from '{d}/matrix.parquet' order by cid").fetchnumpy().values()),axis=1).astype('<i4')
  assert np.array_equal(mat[:,0],np.arange(2174512)+1)
  assert np.count_nonzero(mat[:,1:])==42780859
  assert not np.any(np.diff((mat[:,1:11]!=0).astype('i'),axis=1)<0) and not np.any(np.diff((mat[:,11:]!=0).astype('i'),axis=1)>0)
  mat[:,1:].tofile(d/'anonymous.tmp');(d/'anonymous.tmp').replace(d/'anonymous.bin')
  put(d/'matrix.json',dict(utc=now(),n=len(mat),sha=digest(d/'anonymous.bin'),dictionary=digest(src/'dict.parquet'),columns='20 signed family IDs, no center information, implicit row index starting at 1'))
 c.close()
 assert digest(d/'anonymous.bin')==load(d/'matrix.json')['sha']
 runpool(b,d,d/'anonymous.bin')
 c=db(6,14)
 r=[pack(c,d,f) for f in sorted((d/'raw').glob('*.done'))]
 write(d/'summary.tsv',({**y,'shard':x['shard']} for x in r for y in x['stats']))
 put(d/'FREEZE.json',dict(utc=now(),binary=digest(b),source=digest('bin/pool.cpp'),windows=2174512,patterns=sum(x['patterns'] for x in r),embeddings=sum(x['hits'] for x in r),partitions=r))
if __name__=='__main__':main()
