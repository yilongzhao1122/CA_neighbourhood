from core import *
import requests
c=requests.Session();c.headers.update({'User-Agent':'CAcontext-isolate-audit/1.0 (NCBI Datasets public metadata only)','Accept':'application/json'})
for tax in (2157,2):
 d=Path(f'meta/{tax}');d.mkdir(exist_ok=True)
 acc=set();page=0;nt='';seen=set();total=None
 while True:
  p=d/f'{page:05d}.json.gz'
  if p.exists():r=json.loads(gzip.decompress(p.read_bytes()))
  else:
   url=f'https://api.ncbi.nlm.nih.gov/datasets/v2/genome/taxon/{tax}/dataset_report'
   params={'filters.assembly_level':'complete_genome','page_size':500}
   if nt:params['page_token']=nt
   for i in range(7):
    try:
     time.sleep(.6);x=c.get(url,params=params,timeout=(15,150));x.raise_for_status();r=x.json()
     assert len(r['reports']) and int(r['total_count'])>0
     assert all(a['assembly_info']['assembly_level']=='Complete Genome'for a in r['reports'])
     break
    except Exception as e:
     print(now(),e,flush=True);append('logs/meta_fail.jsonl',dict(utc=now(),tax=tax,page=page,trial=i,error=str(e)[:220]))
     if i==6:raise
     time.sleep(max(10*2**i,int(x.headers.get('Retry-After','0')) if 'x'in globals()else 0))
   atomic(p,gzip.compress(x.content,compresslevel=3,mtime=0))
   append('meta/requests.jsonl',dict(utc=now(),url=x.url,server=x.headers.get('Date'),sha256=sha(p),file=p,n=len(r['reports']),total=r['total_count']))
  if not total:total=r['total_count']
  for a in r['reports']:
   k=a['accession'];assert k not in acc,k;acc.add(k)
  nt=r.get('next_page_token');page+=1
  print(now(),tax,page,len(acc),total,flush=True)
  if not nt:break
  assert nt not in seen;seen.add(nt)
 assert total==len(acc)
 put(d/'DONE.json',dict(utc=now(),tax=tax,pages=page,total=total,rows=len(acc),first=sorted(acc)[0],last=sorted(acc)[-1]))
