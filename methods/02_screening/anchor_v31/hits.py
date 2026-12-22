from base import *
import gzip,fcntl,concurrent.futures as ft
spec=sys.argv[1];assert spec in ('iota','eta')
t=I/spec;t.mkdir(exist_ok=True)
lock=open(t/'hits.lock','a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
assert not (t/'DONE.json').exists()
ab=R.parent/'CA_MAG_Alpha_Beta_Gamma_Eta_20261124'
project=list(rows(R/'inputs/project_profiles.tsv'))
wanted=[p for p in project if p['branch']=='iota4875'];assert len(wanted)==8
tab(t/'profiles.tsv',wanted) if spec=='iota'else None
pieces=[r for r in rows(R/'inputs/full_release_shards.tsv')if r['shard'].startswith('include.')]
allparts=list(rows(ab/'run/shard_receipts.tsv'))
allowed={r['shard']:r for r in pieces}
assert len(allowed)==4044 and len(allparts)==4287
jobs=pieces if spec=='iota'else allparts
def process(i):
 part=jobs[i*24:i*24+24];r=t/('piece%04d.json'%i);file=t/('part%04d.tsv'%i)
 if r.exists():return json.load(open(r))
 lines=[];n=0
 with open(file.with_suffix('.pending'),'wb')as out:
  for a in part:
   sh=a['shard']
   if spec=='iota':
    p=R/'results/project'/sh/'domains.tsv.gz';receipt=json.load(open(p.parent/'receipt.json'))
    assert receipt['manifest_sha256']==a['manifest_sha256']and receipt['exit_code']==0 and receipt['model_count']==1248 and receipt['bank_sha256']=='__CA_SHA256_002__',sh
    buf=p.read_bytes();assert hashlib.sha256(buf).hexdigest()==receipt['output_sha256']['domains.tsv.gz']
    data=gzip.decompress(buf);del buf
    start=data.index(b'\n')+1
    if n==0:out.write(b'shard\t'+data[:start])
    outrows=[sh.encode()+b'\t'+data[data.rfind(b'\n',0,m.start())+1:data.index(b'\n',m.start())+1] for m in re.finditer(b'\tproject\tiota4875_',data)]
    out.writelines(outrows);del data
    lines.append((sh,len(outrows),int(a['proteins'])))
   else:
    p=ab/'run'/a['alpha_eta_screen_domains_path']
    with gzip.open(p,'rb')as f:
     line=next(f)
     if n==0:out.write(b'old_shard\t'+line)
     outrows=[sh.encode()+b'\t'+l for l in f if b'_eta_' in l.split(b'\t',1)[0]]
     out.writelines(outrows)
    lines.append((sh,len(outrows),int(a['proteins'])))
   n+=1
 file.with_suffix('.pending').replace(file);put(r,lines);return lines
chunks=range((len(jobs)+23)//24)
with ft.ThreadPoolExecutor(max_workers=12 if spec=='iota'else 8)as pool:
 results=[]
 for ix,sub in enumerate(pool.map(process,chunks)):
  results+=sub
  if ix%15==0:print(now(),ix,len(results),sum(a[1]for a in results))
assert len(results)==len(jobs)
c=db(6);e=c.execute
dump(c,f"""select * from {tsv(t/'part*.tsv')}""",str(t/'all_hits.parquet'))
e(f"create view hits as select * from '{t}/all_hits.parquet'")
assert e('select count(*)from hits').fetchone()[0]==sum(a[1]for a in results)
if spec=='iota':
 tab(t/'breakdown.tsv',(dict(model=k,n=n,adequate=y)for k,n,y in e("select signature,count(*),countif(hmm_coverage::double>=.6)from hits group by all").fetchall()))
else:
 tab(t/'breakdown.tsv',(dict(model=k,n=n,adequate=y)for k,n,y in e("select model,count(*),countif(hmm_coverage::double>=.6)from hits group by all").fetchall()))
tab(t/'coverage.tsv',(dict(batch=k,domain_rows=n,proteins=y)for k,n,y in results))
put(t/'DONE.json',dict(utc=now(),scope=spec,batches=len(jobs),rows=sum(a[1]for a in results),proteins=sum(a[2]for a in results),decision='Recall only; no cross-Family alpha/eta or iota threshold assumed'))
print((t/'DONE.json').read_text());print((t/'breakdown.tsv').read_text())
