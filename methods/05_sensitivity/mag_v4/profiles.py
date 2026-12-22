from common import *
import numpy as np,pandas as pd
from concurrent.futures import ThreadPoolExecutor
d=Path('s3/resampling');out=d/'support';out.mkdir(exist_ok=True)
def engine():
 src=Path('bin/profiles.cpp');b=src.with_name('profiles.'+digest(src)[:10])
 if not b.exists():
  subprocess.run(['g++','-O3','-std=c++17','-o',str(b)+'.tmp',src],check=True)
  Path(str(b)+'.tmp').replace(b)
 return b
def prepare(c):
 e=c.execute
 assert not e(f"""(from '{d}/assigned_ids.parquet' except from 's2/union/centers.parquet') limit 1""").fetchall()
 x=e(f"select cid,coalesce(xmask,0)::int v from '{d}/exclusion_masks/*.parquet'").fetchnumpy()
 xm=np.zeros(2174513,dtype=np.uint32);xm[x['cid']]=x['v']
 xm.tofile(d/'excluded.bin');print('excluded-neighbor',np.count_nonzero(xm),flush=True)
def records(stem,name):
 return Path(str(stem)+'.'+name)
def frames(p,suffix,fields):
 a=fields.split()
 m=np.memmap(records(p,suffix),dtype=np.uint32,mode='r').reshape(-1,len(a))
 return pd.DataFrame(m,columns=a,copy=False)
def run(b,s,src,limit=0):
 p=out/s
 if not records(p,'done').exists():subprocess.run([b,src,p,str(limit)],check=True)
 stats=list(map(int,records(p,'done').read_text().split()));npats,nk,ne,nr=stats
 assert nk>=ne>0 and all(records(p,k).stat().st_size==v for k,v in [('support',4*nr),('map',20*nk),('meta',40*ne)])
 if records(p,'json').exists():return load(records(p,'json'))
 c=db(2,7)
 mp=frames(p,'map','pid cls eid any_excl only_excl')
 assert mp.eid.min()==1 and mp.eid.max()==ne and max(mp.cls)<9 and (mp.only_excl<=mp.any_excl).all()
 mt=frames(p,'meta','cls size mags target_all pos_t pos_b pool_events pool_mags base_events reserved')
 mt['eid']=np.arange(1,len(mt)+1,dtype=np.uint32)
 mt['start0']=mt['size'].to_numpy().cumsum()-mt['size'].to_numpy()
 assert mt['size'].sum()==nr and mt.mags.min()>=2 and (mt.pool_events>=mt.pos_b).all()
 c.register('mp',mp);c.register('mt',mt)
 dump(c,"select * from mp",out/(s+'_map.parquet'))
 dump(c,"select * exclude(reserved) from mt",out/(s+'_profiles.parquet'))
 c.close()
 res=dict(utc=now(),shard=s,pids=npats,classes=nk,support_sets=ne,role_rows=nr,sha={k:digest(records(p,k))for k in ['map','meta','support']})
 put(records(p,'json'),res);print('tables',s,stats,flush=True);return res
def test(b):
 c=db(3,6);prepare(c);e=c.execute
 # Synthetic memberships of real representative groups. Every other test has a duplicated embedding and mixed strata.
 test=out/'verify'
 roles=np.fromfile(d/'roles.bin','<i4').reshape(-1,9)
 ids=np.where(roles[:,8]==1)[0];rng=np.random.default_rng(20261216);hh=[];pp=[];expect={}
 for pid in range(1,501):
  chosen=np.sort(rng.choice(ids,int(rng.integers(2,11)),replace=False))
  obs=sorted([int(roles[i,0])for i in chosen])
  h=[(cid,j) for cid in obs for j in [1,2]];hh+=h;pp.append((3,obs[0],1,len(set(obs)),len(h)))
  t=e(f"select cls,rid,magset,tid from '{d}/roles.parquet' where cid in {tuple(obs)} and main70_5 order by tid,rid").fetchall() if pid<=12 else []
  for g in {a[0]for a in t}:
   u=[a for a in t if a[0]==g]
   if len({a[2]for a in u})>=2:expect[pid,g]=[a[1] for a in u]
 np.asarray(pp,dtype=np.uint32).tofile(records(test,'p'));np.asarray(hh,dtype=np.uint32).tofile(records(test,'h'))
 info=run(b,'verify',test)
 a=np.fromfile(records(test,'map'),'<u4').reshape(-1,5);r=np.fromfile(records(test,'support'),'<u4')
 z=np.fromfile(records(test,'meta'),'<u4').reshape(-1,10);offset=np.r_[0,z[:,1].cumsum()].astype(int)
 actual={(int(p),int(g)):r[offset[i-1]:offset[i]].tolist() for p,g,i,u,v in a if p<=12}
 assert expect==actual and len(expect)>0
 put(out/'VERIFY.OK',dict(utc=now(),source=digest('bin/profiles.cpp'),checked=len(expect),patterns=500,stats=info))
if __name__=='__main__':
 b=engine()
 if not (out/'VERIFY.OK').exists():test(b)
 if 'test' in sys.argv:sys.exit(0)
 assert load(out/'VERIFY.OK')['source']==digest('bin/profiles.cpp')
 src=Path('s2/pool/raw')
 seen=set();checks=[]
 while len(seen)<57:
  files=[f for f in sorted(src.glob('k*.done')) if f.stem not in seen]
  if not files:
   j=load('state/enum_pool.json');assert j['status']=='running'
   time.sleep(22);continue
  with ThreadPoolExecutor(max_workers=3) as pool:
   for v in pool.map(lambda f:run(b,f.stem,f.with_suffix('')),files):
    seen.add(v['shard']);checks.append(v);put('state/progress_support.json',dict(utc=now(),shards=len(seen),expected=57,sets=sum(t['support_sets']for t in checks),records=sum(t['classes']for t in checks)))
 put(out/'SUPPORT.json',dict(utc=now(),n=len(checks),entries=checks))
