from common import *
import numpy as np,ctypes as ct
d=Path('s3/resampling');dest=d/'results';dest.mkdir(exist_ok=True)
z=ct.CDLL('libzstd.so.1');decomp=z.ZSTD_decompress
decomp.argtypes=[ct.c_void_p,ct.c_size_t,ct.c_void_p,ct.c_size_t];decomp.restype=ct.c_size_t
cell=np.dtype([('pos_t','u4'),('pos_b','u4'),('info','u4'),('positive_mags','u4'),('sum','f8'),('ss','f8')])
sm=np.dtype([(k,'f4') for k in ['min_pp','median_pp','max_pp']]+[(k,'u1') for k in ['valid','zero_background','positive','negative','lowerpos','upperneg','observed','repeated']])
K=[1,3,5,10,20]
def readblock(f,size,dtype):
 l=int.from_bytes(f.read(8),'little');b=f.read(l);a=np.empty(size,dtype=dtype)
 assert decomp(a.ctypes.data,a.nbytes,b,l)==a.nbytes
 return a
def read(s,idx):
 with (dest/(s+'.zst')).open('rb') as f:
  f.seek(idx['offset']);n=idx['n']
  stats=readblock(f,idx['n_states'],cell)
  state=readblock(f,n*10800,'u4').reshape(n,4,18,5,30)
  summary=readblock(f,n*360,sm).reshape(n,4,18,5)
  assert f.tell()==idx['offset']+idx['bytes'] and state.max()<len(stats)
 return stats,state,summary
def blocks(s):
 with (dest/(s+'.idx.tsv')).open() as f:
  for v in csv.DictReader(f,delimiter='\t'):yield {k:int(x) for k,x in v.items()}
def denoms():
 c=db(2,2);a=c.execute(f"select nt,nb from '{d}/denominators.parquet' order by cls,panel,arm_id,k,rep").fetchnumpy()
 return np.stack(list(a.values()),axis=1).astype(int).reshape(9,4,18,5,30,2)
def get(s,eid):
 i=next(x for x in blocks(s) if x['first_eid']<=eid<x['first_eid']+x['n'])
 a,b,sm=read(s,i);r=eid-i['first_eid'];met=np.memmap(d/'support'/(s+'.meta'),dtype='<u4',mode='r').reshape(-1,10)[eid-1]
 return a[b[r]],sm[r],denoms()[met[0]]
def export(s,eid,path):
 a,sm,den=get(s,eid)
 arms=[r['arm']for r in csv.DictReader((d/'arms.tsv').open(),delimiter='\t')]
 def rows():
  for p,j,k,r in np.ndindex(a.shape):
   rec=a[p,j,k,r];n,b=map(int,den[p,j,k,r]);v=rec['sum']/n if n else float('nan')
   se=np.sqrt(max(0,rec['ss']-rec['sum']**2/n)/(n*(n-1))) if n>1 else float('nan')
   yield dict(panel=p,arm=arms[j],k=K[k],rep=r+1,nt=n,nb=b,pos_t=rec['pos_t'],pos_b=rec['pos_b'],info=rec['info'],positive_mags=rec['positive_mags'],
   delta_pp=v*100,lower_pp=100*(v-1.95996398454*se),upper_pp=100*(v+1.95996398454*se),**{q:sm[p,j,k][q] for q in sm.dtype.names})
 write(path,rows())
def test():
 s='verify';den=denoms()
 role=np.fromfile(d/'roles.bin','<i4').reshape(-1,9)
 a=np.fromfile(d/'support/verify.meta','<u4').reshape(-1,10)
 ids=np.fromfile(d/'support/verify.support','<u4')
 M=np.fromfile(d/'m.bin',np.uint8).reshape(-1,540);X=np.fromfile(d/'expanded.bin',np.uint8).reshape(-1,540)
 P=np.memmap(d/'pick.bin',dtype='u1',mode='r').reshape(-1,540)
 of=0;ctest=0;umax=0
 for idx in blocks(s):
  vals,links,summary=read(s,idx)
  for i in range(len(links)):
   eid=idx['first_eid']+i;cl,n=a[eid-1,:2];tags=ids[of:of+n];of+=int(n)
   if eid%20:continue
   groups=collections.defaultdict(list)
   for tag in tags:groups[role[tag,1]].append(int(tag))
   for j in [0,1,3,13,15,17]:
    for p in range(4):
     for k,kk in enumerate(K):
      v=[];nz=np.zeros(7,dtype=int)
      for r in range(30):
       t0=j*30+r;nt,nb=den[cl,p,j,k,r];z=vals[links[i,p,j,k,r]]
       t=b=info=hit=0;deltas=[]
       for tid,g in groups.items():
        q=role[tid,-1];m=min(int(M[tid,t0]),kk)
        if not [q and m,q and m==kk and M[tid,r]>=kk,X[tid,t0],q and M[tid,t0]>=20 and M[tid,r]>=20][p]:continue
        y=int(tid in g);u=sum(0<P[inc-25169,t0]<=m for inc in g if inc>=25169)
        deltas.append(y-u/m);t+=y;b+=u;hit+=y+u>0;info+=0<y+u<=m
       assert (t,b,info,hit)==(z['pos_t'],z['pos_b'],z['info'],z['positive_mags'])
       err=abs(sum(deltas)-z['sum'])+abs(sum(x*x for x in deltas)-z['ss']);assert err<1e-10;umax=max(umax,err);ctest+=1
       if nt:
        val=sum(deltas)/nt;v.append(100*val)
        se=(max(0,sum(x*x for x in deltas)-nt*val*val)/(nt*(nt-1)))**.5 if nt>1 else float('nan')
        nz+=[b==0,val>1e-13,val< -1e-13,val>1.95996398454*se,val< -1.95996398454*se,hit>0,hit>=2]
      zz=summary[i,p,j,k]
      assert len(v)==zz['valid']
      if v:
       assert np.allclose([min(v),np.median(v),max(v)],[zz[q]for q in sm.names[:3]],atol=1e-6)
       assert list(nz)==[zz[q]for q in sm.names[4:]],(nz,zz)
 return dict(utc=now(),cells=ctest,max_error=umax,code=digest('bin/armcalc.cpp'))
if __name__=='__main__':export(sys.argv[1],int(sys.argv[2]),sys.argv[3])
