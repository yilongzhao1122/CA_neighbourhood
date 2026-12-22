from base import *
import fcntl,concurrent.futures as ft
G0=R.parent/'CA_MAG_Alpha_Beta_Gamma_Eta_20261124'
t=I/'eta_delta';t.mkdir(exist_ok=True)
lock=open(t/'run.lock','a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
assert not(t/'DONE.json').exists()
c=db(5);e=c.execute
registry=A/'full_release_ORF_source_registry_v1/MAG_ORF_source_registry.parquet'
e(f"create view env as select *from '{registry}' where old_scope='include' and starts_with(full_scan_shard,'include.')")
e(f"create view old as select *from {tsv(G0/'run/shard_receipts.tsv')}")
assert e("select count(*),sum(cached_cds::bigint) from env").fetchone()==(216744,634368760)
assert not e("select old_scan_shard from env join old on old_scan_shard=shard group by 1 having count(*)<>max(mags::int)or sum(cached_cds::bigint)<>max(proteins::bigint)").fetchall()
data=e("select mag_key,full_scan_shard,cache_path,cached_cds from env anti join old on old_scan_shard=shard order by mag_key").fetchall()
n=sum(int(x[3])for x in data);assert len(data)==27834 and n==80261445
cmd0=G0/'env/bin/python';models=sorted((G0/'models/alpha_eta/fits/homology70/final/model').glob('*_eta_*.hmm'))
assert len(models)==8
tab(t/'models.tsv',(dict(path=f,sha256=hashlib.sha256(f.read_bytes()).hexdigest(),use='recall_only',calibration='unavailable for cross-group classification') for f in models))
put(t/'PLAN.json',dict(utc=now(),eligibility='environment include not already covered by 4287 verified previous batches',prior_MAG=188910,prior_proteins=554107315,delta_MAG=len(data),proteins=n,models=len(models),inference='profile-specific ranking only',z=1000,domZ=1000,E=10,domE=10,seed=42))
def go(i):
 p=t/('delta%04d'%i)
 if p.with_suffix('.json').exists():return json.load(open(p.with_suffix('.json')))
 f=p.with_suffix('.in');tab(f,(dict(mag_key=m,shard=s,cache_path=path,cds=n) for m,s,path,n in data[100*i:100*(i+1)]))
 with open(p.with_suffix('.log'),'a')as log:
  cmd=[str(cmd0),str(J/'code/eta_native.py'),str(p),str(G0)]
  proc=subprocess.Popen(cmd,stdout=log,stderr=log)
  import psutil
  z=psutil.Process(proc.pid);rec=dict(pid=proc.pid,born=z.create_time(),owner=z.username(),cmd=z.cmdline(),cpu=z.cpu_affinity(),utc=now())
  put(p.with_suffix('.handle'),rec)
  rc=proc.wait();rec.update(ended=now(),exit=rc);put(p.with_suffix('.handle'),rec)
  if rc:raise RuntimeError(p.with_suffix('.log').read_text()[-1200:])
 return json.load(open(p.with_suffix('.json')))
ix=list(range((len(data)+99)//100))
print(go(0))
with ft.ThreadPoolExecutor(max_workers=24)as pool:
 done=[]
 for z in pool.map(go,ix):
  done.append(z)
  if len(done)%25==0:print(now(),len(done),sum(q['proteins']for q in done))
assert sum(x['proteins']for x in done)==n
dump(c,"select * from "+tsv(t/'delta*.tsv'),str(t/'all_hits.parquet'))
put(t/'DONE.json',dict(utc=now(),delta_MAG=len(data),delta_proteins=n,all_environment_MAG=216744,all_proteins=634368760,domains=sum(a['domains']for a in done),nonempty_batches=sum(a['domains']>0 for a in done)))
print((t/'DONE.json').read_text())
