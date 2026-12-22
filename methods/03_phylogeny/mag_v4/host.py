from common import *
import gzip
from Bio.SeqIO.FastaIO import SimpleFastaParser
root=(N/'s4/hosts');root.mkdir(exist_ok=True)
tool=O/'tools/mag_quality/bin';cmd0=tool/'gtdbtk';ds=load(W.parent/'IDENTIFY_STARTED.json')['database']
os.environ['PATH']=str(tool)+':'+os.environ['PATH'];os.environ['GTDBTK_DATA_PATH']=ds
threads=len(os.sched_getaffinity(0))
def filein(p,marker):return p/'align'/('gtdbtk.'+marker+'.user_msa.fasta.gz')
def run(name,cmd,stdout=None):
 done=root/(name+'.OK.json')
 if done.exists():
  assert load(done)['command']==list(map(str,cmd));return
 log=root/(name+'.log');start=now();cmd=list(map(str,cmd))
 with log.open('a') as f:
  fp=open(str(stdout)+'.tmp','w') if stdout else f
  proc=subprocess.Popen(cmd,cwd=root,stdout=fp,stderr=f)
  p=psutil.Process(proc.pid);h=dict(start=start,pid=p.pid,owner=p.username(),created=p.create_time(),command=cmd,actual=p.cmdline(),cpus=p.cpu_affinity(),resources=guard())
  put(root/(name+'.handle.json'),h);print(start,name,cmd,flush=True)
  result=proc.wait()
  h.update(exit=result,end=now())
  put(root/(name+'.handle.json'),h)
  if stdout:fp.close()
  assert not result,(name,result)
  if stdout:os.replace(str(stdout)+'.tmp',stdout)
  put(done,h)
def retrieve(d,ids,db,label):
 for marker,length in [('bac120',5036),('ar53',8062)]:
  f=filein(d,marker)
  if not f.exists():continue
  sha=digest(f)
  with gzip.open(f,'rt') as h:
   for k,s in SimpleFastaParser(h):
    q=k.split()[0]
    if q not in ids:continue
    assert len(s)==length and q not in db,(q,len(s),marker)
    db[q]=(marker,s,label,str(f),sha)
if __name__=='__main__':
 c=db(3);e=c.execute
 ids=dict(e("select distinct a.mag_key,cache_path from 's1/anchors.parquet' a join 's1/registry.parquet' using(mag_key) where a.paired and (a.r70 or a.r90) order by 1").fetchall());c.close()
 rescued={}
 for p,label in [(W.parent/'align_eligible','v1'),(V.parent/'anchor_v3/context/r226_delta/align','v3')]:retrieve(p,ids,rescued,label)
 todo=set(ids)-set(rescued)
 batch=root/'missing.batch.tsv'
 data=''.join(ids[q]+'\t'+q+'\n' for q in sorted(todo))
 if not batch.exists():atomic(batch,data)
 assert batch.read_text()==data
 plan=dict(utc=now(),matched_MAGs=len(ids),reuse=collections.Counter(x[2] for x in rescued.values()),new=len(todo),sha256=digest(batch),version='2.6.1',GTDBTK_DATA_PATH=ds)
 put(root/'plan.json',plan);print(plan)
 assert Path(ds,'metadata/metadata.txt').exists()
 tmp=root/'tmp';tmp.mkdir(exist_ok=True)
 for stage in ['identify','align']:
  opts=['--genes','--batchfile',batch] if stage=='identify' else ['--identify_dir',root/'identify','--skip_gtdb_refs']
  run(stage,[cmd0,stage,*opts,'--out_dir',root/stage,'--cpus',threads,'--tmpdir',tmp])
 retrieve(root/'align',todo,rescued,'v4')
 write(root/'mapping.tsv',(dict(mag_key=q,marker=rescued[q][0],source=rescued[q][2],columns=len(rescued[q][1]),non_gap=sum(x not in '-.X?' for x in rescued[q][1]),path=rescued[q][3],input_hash=rescued[q][4]) if q in rescued else dict(mag_key=q,marker='NA',source='no_passing_alignment',columns=0,non_gap=0,path='',input_hash='') for q in sorted(ids)))
 os.environ['OMP_NUM_THREADS']=str(min(threads,12))
 for marker in ['ar53','bac120']:
  fa=root/(marker+'.faa');tr=root/(marker+'.nwk')
  seqs={q:s for q,(m,s,*_) in rescued.items() if m==marker}
  if len(seqs)<4:continue
  atomic(fa,''.join('>'+q+'\n'+seqs[q]+'\n' for q in sorted(seqs)))
  run(marker,[tool/'FastTreeMP','-lg','-gamma','-fastest','-seed','20261215','-log',root/(marker+'.model.log'),fa],tr)
  tips=re.findall(r'(?<=[(,])(M[0-9]+):',tr.read_text())
  assert set(tips)==set(seqs) and len(tips)==len(seqs)
 put(root/'DONE.json',dict(utc=now(),n_matched=len(ids),pass_align=len(rescued),missing=sorted(set(ids)-set(rescued)),method='R226 per-domain user marker concatenation, FastTreeMP LG+CAT with gamma rescaling and local support, not GTDB reference tips'))
