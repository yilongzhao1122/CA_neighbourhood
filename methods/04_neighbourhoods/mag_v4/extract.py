from common import *
import multiprocessing as mp,gzip,random,math,traceback,bisect
from contextlib import ExitStack
assert Path('state/precheck.OK').exists() and Path('state/hhq.OK').exists()
ROOT=Path('s1/raw');ROOT.mkdir(exist_ok=True)
headers={
'genes':'mag_key query_id contig ord0 cds_from cds_to strand partial aa_len aa_sha256 excluded dna_gc sequence',
'centers':'query_id mag_key contig ord0 strand aa_len edge_bp ct_len local_gc genes_per_kb local_mean_AA excluded_nearest visible_left visible_right',
'pools':'target_id control_id tol10 tol20 tol30 radius20 radius10 radius0 same_contig overlaps_target len10 len30 edge10 edge30 gc_match dens_match meanlen_match',
'pairs':'target_id CA_class old_type old_feasible n_pool n_max old_controls resampled status',
'files':'mag_key ncds protein_sha256 assembly_sha256 nt_read protein_bytes genes_kept',
'pseudo':'round pseudo_id donor_CA control_id'}
def init():
 global REG0,ANCH,EX,ORIG,PILOT,ORDER,PSEUDO,parts
 c=db(4);e=c.execute
 REG0={r['mag_key']:r for r in dicts(e("from 's1/registry.parquet' order by mag_key"))}
 ANCH=collections.defaultdict(list)
 for r in dicts(e("select query_id,mag_key,contig,cds_from,cds_to,strand,partial,aa_len,aa_sha256,ord0,n_after,full_window,coalesce(r70 or r90,false) rep,paired,feasible,comparison,CA_class,locus_id from 's1/anchors.parquet' order by query_id")):ANCH[r['mag_key']].append(r)
 EX=collections.defaultdict(set)
 for m,q in e(f"select mag_key,query_id from '{V}/windows/finish/excluded.parquet'").fetchall():EX[m].add(q)
 ORIG={q:ctrl.split(',') for q,ctrl in e(f"select target_id,controls from read_csv('{D}/group_index.tsv',delim='\t',header=true)").fetchall()}
 PILOT=[r[0] for r in e("select * from read_csv('s1/pilot.tsv',header=true) order by 1").fetchall()]
 ORDER=sorted(set(REG0)-set(PILOT),key=lambda k:(not REG0[k]['pool'],H('v4shard|'+k)))
 PSEUDO={m:i%100+1 for i,m in enumerate(sorted([k for k in REG0 if REG0[k]['pool']],key=lambda x:H('v4pseudo|'+x)))}
 # a single pilot list reused verbatim as the first shards in the full pass
 parts=[PILOT[i:i+32] for i in range(0,len(PILOT),32)]+[ORDER[i:i+96] for i in range(0,len(ORDER),96)]
 assert sum(map(len,parts))==83583 and len(set(z for p in parts for z in p))==83583
 c.close()
def maximum(ids):
 last={};n=0
 for g in sorted(ids,key=lambda g:(g[1],g[9])):
  if g[9]-last.get(g[1],-100)>20:last[g[1]]=g[9];n+=1
 return n
def one(m,w):
 info=REG0[m];need=info['pool']; targets=ANCH[m];keep={a['contig'] for a in targets};nt={};ntsha='';ntbytes=0
 if need:
  fna=Path(info['fna_path']).read_bytes();ntsha=H(fna);ntbytes=len(fna)
  assert ntsha==info['sha256'] and ntbytes==info['nbytes'],(m,'FNA checksum')
  for z in fna.split(b'>')[1:]:
   h,seq=z.split(b'\n',1);ct=h.split()[0].decode();assert ct not in nt;nt[ct]=seq.replace(b'\n',b'').replace(b'\r',b'').upper()
  del fna
 faa=Path(info['cache_path']).read_bytes()
 cont=collections.defaultdict(list);ix={};excluded=EX[m];count=0
 for count,z in enumerate(faa.split(b'>')[1:],1):
  header,seq=z.split(b'\n',1);key=header.split(b' ',1)[0].rsplit(b'_',1)[0].decode()
  if not need and key not in keep:continue
  a=header.split(b'#');s,t=int(a[1]),int(a[2]);st='+' if int(a[3])==1 else '-'
  part=a[4].split(b'partial=')[1][:2].decode();sq=seq.replace(b'\n',b'').replace(b'\r',b'').upper().removesuffix(b'*')
  assert len(sq)>0 and part in ('00','01','10','11')
  q=f'{m}_{count:06d}';edge=min(s-1,len(nt[key])-t) if need else None
  assert edge is None or edge>=0
  g=[q,key,s,t,st,part,sq,len(sq),edge];cont[key].append(g)
 assert count==info['ncds'],(m,count,info['ncds'])
 ordinary=[];kept=set();visible=set();features={}
 for ct,gs in cont.items():
  gs.sort(key=lambda g:(g[2],g[3],g[0]))
  ban=[i for i,r in enumerate(gs) if r[0] in excluded]
  for j,g in enumerate(gs):
   g.append(j);ix[g[0]]=g
   dd=min((abs(j-kk) for kk in ban),default=10**9);g.append(dd)
   if need and 10<=j<len(gs)-10 and g[5]=='00' and dd:ordinary.append(g)
 ordinary.sort(key=lambda z:z[0])
 if need:assert excluded.issubset(ix),(m,excluded-set(ix))
 def reveal(g):
  q,ct,s,t,st,_,sq,L,edge,j,dist=g
  if q in features:return features[q]
  gs=cont[ct];block=gs[max(0,j-10):j+11];kept.update(r[0] for r in block)
  u=block[0][2];v=max(x[3] for x in block)
  if need:
   seq=nt[ct][u-1:v];gc=(seq.count(b'G')+seq.count(b'C'))/len(seq);length=len(nt[ct])
  else:gc=length=None
  den=1000*len(block)/(v-u+1);ml=sum(x[7] for x in block)/len(block)
  w['centers']([q,m,ct,j,st,L,edge,length,gc,den,ml,dist if dist!=10**9 else None,min(j,10),min(len(gs)-1-j,10)])
  features[q]=(gc,den,ml);return features[q]
 def overlap(g,r):return g[1]==r[1] and abs(g[9]-r[9])<=20
 def near(g,r,p):return 100*abs(g[7]-r[7])<=p*r[7] and 100*abs(g[8]-r[8])<=p*r[8]
 for a in targets:
  q=a['query_id'];g=ix[q];ct=g[1];j=g[9]
  assert [ct,g[2],g[3],g[4],g[5],g[7],H(g[6]),j,len(cont[ct])-1-j]==[a[z] for z in ('contig','cds_from','cds_to','strand','partial','aa_len','aa_sha256','ord0','n_after')],(m,q,g[:6],a)
  assert q in excluded
  f=reveal(g)
  if not a['full_window'] or not a['rep']:continue
  pool=[];prior=ORIG.get(q,[])
  for r in ordinary:
   if r[4]!=g[4] or not near(r,g,30):continue
   b=near(r,g,20);d=r[10]
   if d<=20 and not b:continue
   if d>20 and b:pool.append(r)
   h=reveal(r)
   w['pools']([q,r[0],int(near(r,g,10)),int(b),1,int(d>20),int(d>10),int(d>0),int(r[1]==ct),int(overlap(g,r)),int(10*abs(r[7]-g[7])<=g[7]),int(10*abs(r[7]-g[7])<=3*g[7]),int(10*abs(r[8]-g[8])<=g[8]),int(10*abs(r[8]-g[8])<=3*g[8]),int(abs(h[0]-f[0])<=.025),int(abs(h[1]-f[1])<=.1*f[1]),int(abs(h[2]-f[2])<=.1*f[2])])
  seed=int(H('20261212|'+a['locus_id'])[:16],16);ids=[r[0] for r in pool]
  rec=random.Random(seed).sample(ids,5) if len(ids)>=5 else []
  status='equal' if prior==rec else ('order' if set(prior)==set(rec) else ('not_eligible' if set(prior)-set(ids) else 'pool_or_legacy_change'))
  for z in prior:reveal(ix[z])
  w['pairs']([q,a['CA_class'],a['comparison'],a['feasible'],len(pool),maximum(pool),','.join(prior),','.join(rec),status])
 if need:
  # pseudo-centres: one per eligible MAG, design independent of functional labels.
  donor=min((a for a in targets if a['rep'] and a['full_window']),key=lambda a:H('pseudoDonor|'+a['query_id']))
  g=ix[donor['query_id']];ok=[r for r in ordinary if r[10]>20]
  pick=[r for r in ok if r[4]==g[4] and near(r,g,20)]
  if pick:
   z=min(pick,key=lambda r:H('pseudo|'+str(PSEUDO[m])+'|'+r[0]))
   pp=[r for r in ok if r[4]==z[4] and not overlap(z,r) and near(r,z,20)]
   if len(pp)>=5:
    reveal(z)
    for r in sorted(pp,key=lambda r:H('pseudoCtl|'+z[0]+'|'+r[0]))[:5]:
     reveal(r);w['pseudo']([PSEUDO[m],z[0],donor['query_id'],r[0]])
 for q in sorted(kept):
  r=ix[q];ct=r[1];gc=None
  if need:
   dna=nt[ct][r[2]-1:r[3]];gc=(dna.count(b'G')+dna.count(b'C'))/len(dna)
  w['genes']([m,q,ct,r[9],*r[2:6],r[7],H(r[6]),int(q in excluded),gc,r[6].decode()])
 w['files']([m,count,H(faa),ntsha,ntbytes,len(faa),len(kept)])

def shard(i):
 dd=ROOT/f'b{i:04d}';dd.mkdir(exist_ok=True);done=dd/'DONE.json';ids=parts[i]
 if not done.exists():
  while True:
   util=psutil.cpu_percent(interval=1.25);mem=psutil.virtual_memory()
   if util<83 and mem.available>mem.total*.15+5*2**30:break
   time.sleep(3+i%6)
 if done.exists():
  a=load(done)
  assert a['members']==ids and all((dd/fn).stat().st_size==sz for fn,sz in a['sizes'].items())
  return i,len(ids),a['rows']
 cnt=collections.Counter();t0=now()
 with ExitStack() as stack:
  w={}
  for table,h in headers.items():
   f=stack.enter_context(gzip.open(dd/(table+'.tmp'),'wt',compresslevel=1,newline=''))
   wr=csv.writer(f,delimiter='\t',lineterminator='\n');wr.writerow(h.split())
   def emit(row,wr=wr,t=table,n=len(h.split())):
    assert len(row)==n,(t,row)
    cnt[t]+=1;wr.writerow(row)
   w[table]=emit
  for m in ids:one(m,w)
 assert cnt['files']==len(ids) and cnt['genes']>=cnt['centers']
 sizes={};hs={}
 for table in headers:
  trg=dd/(table+'.tsv.gz');tmp=dd/(table+'.tmp')
  with gzip.open(tmp,'rb') as f:assert sum(t.count(b'\n') for t in iter(lambda:f.read(1024**2),b''))==cnt[table]+1
  tmp.replace(trg);sz=trg.stat().st_size;sizes[trg.name]=sz;hs[trg.name]=digest(trg)
 put(done,dict(start=t0,end=now(),members=ids,code=digest(__file__),sizes=sizes,hash=hs,rows=cnt))
 return i,len(ids),cnt
if __name__=='__main__':
 init();pilot=sys.argv[1]=='pilot'
 n=(len(PILOT)+31)//32
 if not pilot:assert Path('state/pilot_qa.OK').exists()
 todo=list(range(n if pilot else len(parts)))
 write('s1/shards.tsv',({'part':i,'size':len(a),'pilot':int(i<n),'mag_keys':','.join(a)} for i,a in enumerate(parts)))
 jobs=max(1,len(os.sched_getaffinity(0))-2)
 tot=0;rows=collections.Counter();last=0
 with mp.get_context('fork').Pool(jobs) as pool:
  for step,(j,num,cnt) in enumerate(pool.imap_unordered(shard,todo),1):
   tot+=num;rows.update(cnt)
   if step>=140 and (time.time()-last>=12 or step==len(todo)):
    last=time.time()
    p=dict(utc=now(),pilot=pilot,done=step,planned=len(todo),mags=tot,rows=rows)
    put('state/progress_raw.json',p);print(p,flush=True)
    if step%3==0:subprocess.run([sys.executable,'bin/status.py'],stdout=subprocess.DEVNULL)
    if not pilot and step%10==0:
     g=guard();print(g['load'],g['availGiB'])
     if g['availGiB']<g['totalGiB']*.15:raise RuntimeError('host headroom; resume unverified shards only')
 assert tot==(len(PILOT) if pilot else 83583)
