from common import *
from concurrent.futures import ThreadPoolExecutor
from post import waitstage
root=Path('s5/annotation')
def prepare(label,folder,workers):
 result=[]
 if label=='Pfam':
  src=O/'tools/interproscan6/data/pfam/39.0/pfam_a.hmm'
  print(now(),src,flush=True)
  f=src.read_bytes()
  refs=f.split(b'\n//\n')
  assert refs[-1].strip()==b''
  sha=H(f);del f
  for blob in refs[:-1]:
   blob=blob.lstrip()+b'\n//\n'
   hdr=blob[:5000]
   fields={p.split()[0].decode():p.split(None,1)[-1].decode(errors='replace') for p in hdr.split(b'\n') if p.startswith((b'NAME ',b'ACC ',b'GA ',b'LENG ',b'DESC ',b'CL  '))}
   assert blob.startswith(b'HMMER3') and 'GA' in fields and 'ACC' in fields
   result.append((fields['ACC'],blob,fields))
  srcs={str(src):sha}
 else:
  db0=Path(load(O/'tools/downstream_resources/KOFAM_SOURCE_PREPARATION.json')['database_reuse'])
  kl=db0/'ko_list';lst=db0/'profiles/prokaryote.hal'
  m={r['knum']:r for r in csv.DictReader(kl.open(),delimiter='\t')}
  files=[db0/'profiles'/x.strip() for x in lst.read_text().splitlines() if x.strip()]
  assert all(re.fullmatch(r'K\d{5}\.hmm',f.name)for f in files)
  def readone(f):
   b=f.read_bytes()
   assert b.startswith(b'HMMER3') and b.strip().endswith(b'//') and re.search(rb'\nNAME\s+(\S+)',b)[1].decode()==f.stem
   return f.stem,b,m[f.stem]
  with ThreadPoolExecutor(8) as t:
   for i,r in enumerate(t.map(readone,files)):
    result.append(r)
    if i%1000==0:print(now(),'read',i,len(files),flush=True)
  srcs={str(f):digest(f)for f in [kl,lst]}
 unique={z for z,b,h in result}
 assert len(unique)==len(result)
 rows=[dict(model=z,sha256=H(b),length=h.get('LENG',h.get('mlen')),label=h.get('NAME',z),description=h.get('DESC',h.get('definition','')),threshold=h.get('GA',h.get('threshold','')),score_type=h.get('score_type','sequence and domain')) for z,b,h in result]
 write(folder/'models.tsv',rows)
 put(folder/'library.json',dict(utc=now(),source_sha=srcs,call_table_sha=digest(folder/'models.tsv'),n=len(rows),workers=workers))
 print(now(),'models',len(result),flush=True)
 return result
def main(label,tiers):
 d=root/label;d.mkdir(exist_ok=True,parents=True)
 workers=min(24 if label=='Pfam' else 29,len(os.sched_getaffinity(0))-1)
 g=lock('extra_anno_'+label)
 tool='/usr/bin/hmmsearch';ver=subprocess.check_output([tool,'-h']).decode().splitlines()[:3]
 lib=prepare(label,d,workers)
 waitstage('core_members')
 plan=load(root/'REQUEST.json')
 for tier in tiers:
  out=d/('t'+tier);out.mkdir(exist_ok=True)
  if (out/'DONE.json').exists():continue
  f=root/('tier'+tier+'.faa')
  assert digest(f)==plan['tiers'][tier][1]
  n=len(lib);m=96
  def run(i):
   p=out/('%04d'%i)
   v=lib[i::m]
   if not v:return None
   raw=b''.join(x[1]for x in v);sha=H(raw)
   doc=p.with_suffix('.json')
   if doc.exists():
    j=load(doc);assert j['models_sha']==sha and j['input']==plan['tiers'][tier][1];return j
   dest=p.with_suffix('.dom' if label=='Pfam' else '.tbl')
   opt=['--cut_ga','--domtblout'] if label=='Pfam' else ['-T','0','--tblout']
   cmd=[tool,'--cpu','0','--seed','42','--noali','-o','/dev/null',*opt,str(p)+'.tmp','-',str(f)]
   start=time.monotonic()
   s=subprocess.run(cmd,input=raw,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
   if s.returncode:raise RuntimeError((i,s.stdout[-1800:]))
   assert b'[ok]' in p.with_suffix('.tmp').read_bytes()[-600:]
   p.with_suffix('.tmp').replace(dest)
   res=dict(utc=now(),cmd=cmd,elapsed=time.monotonic()-start,models_sha=sha,n_models=len(v),input=plan['tiers'][tier][1],output=digest(dest),filename=str(dest))
   put(doc,res)
   return res
  # One real shard through the native parser and the output checks before broad screening.
  first=run(0);print(now(),label,tier,first,flush=True)
  done=[first]
  with ThreadPoolExecutor(workers) as t:
   for a in t.map(run,range(1,m)):
    if a:done.append(a)
    if len(done)%8==0:print(now(),tier,len(done),m,flush=True)
  assert sum(z['n_models']for z in done)==n
  put(out/'DONE.json',dict(utc=now(),software=ver,workers=workers,sequence_count=plan['tiers'][tier][0],models=n,threshold='Pfam39.0 native GA' if label=='Pfam' else 'KOfam prokaryote.hal reporting -T 0; native thresholds applied to score column in separate parser',version_sha=digest(d/'models.tsv'),shards=len(done),split='model in input order modulo 96; disjoint profile lists; all targets together per tier'))
if __name__=='__main__':main(*sys.argv[1:])
