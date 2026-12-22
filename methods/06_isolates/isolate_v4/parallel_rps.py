from core import *
import concurrent.futures as ft
import scan
def split(g,threads=36):
 a=Path('align',g);d=Path('screen',g);d.mkdir(exist_ok=True,parents=True)
 data=a/'all.faa';rps=load('models/rps.json')
 if all((d/(k+'.json')).exists()for k in rps):return
 assert sha(data)==load(a/'INPUT.json')['sha']
 bloc=[]
 with data.open('rb')as f:
  while True:
   b=f.read(1024*1024*13)
   if not b:break
   if not b.endswith(b'\n'):b+=f.readline()
   if b.splitlines()[-1].startswith(b'>'):b+=f.readline()
   assert b[0]==62 and b.endswith(b'\n')
   bloc.append(b)
 print(now(),g,len(bloc),'rps',flush=True)
 def run(job):
  k,i=job
  cmd=[scan.blast,'-query','-','-db',rps[k]['reference'],'-num_threads','1','-evalue','0.01','-outfmt','6 qseqid sseqid evalue bitscore qstart qend sstart send slen']
  p=subprocess.run(cmd,input=bloc[i],capture_output=True)
  if p.stderr:atomic(d/f'{k}_{i}.err',p.stderr)
  p.check_returncode()
  return p.stdout
 for k in rps:
  stamp=d/(k+'.json')
  if stamp.exists():continue
  begin=time.monotonic();fn=d/(k+'.txt')
  with ft.ThreadPoolExecutor(threads)as ex:atomic(fn,b''.join(ex.map(run,[(k,i)for i in range(len(bloc))])))
  put(stamp,dict(utc=now(),name=k,method='parallel_rps.py stdin, single thread per part',parts=len(bloc),sha=sha(fn),elapsed=round(time.monotonic()-begin,2),size=fn.stat().st_size))
  print(now(),k,fn.stat().st_size,flush=True)
def test():
 a=Path('align/G000/all.faa')
 with a.open('rb')as f:
  b=f.read(1024*1024*2);b+=f.readline() if not b.endswith(b'\n')else b''
  if b.splitlines()[-1].startswith(b'>'):b+=f.readline()
 keys=set(row[1:]for row in b.splitlines()if row.startswith(b'>'))
 rows=[]
 for k,info in load('models/rps.json').items():
  cmd=[scan.blast,'-query','-','-db',info['reference'],'-num_threads','1','-evalue','0.01','-outfmt','6 qseqid sseqid evalue bitscore qstart qend sstart send slen']
  p=subprocess.run(cmd,input=b,capture_output=True,check=True)
  f=Path('screen/G000',k+'.txt')
  if not f.exists():f=f.with_suffix('.tmp')
  orig=[i for i in f.read_bytes().splitlines()if i.split(b'\t')[0] in keys]
  rows.append(dict(model=k,proteins=len(keys),expected=len(orig),actual=len(p.stdout.splitlines()),identical=sorted(orig)==sorted(p.stdout.splitlines()),cmd=cmd))
 print(rows);put('qc/rps_split.json',rows);assert all(r['identical']and r['expected']>0 for r in rows)
def drive(lane):
 plan=load('align/plan.json')
 assert all(r['identical']for r in load('qc/rps_split.json'))
 start=time.monotonic();bad=[]
 while True:
  pending=[g for m,g in enumerate(plan)if m>0 and (m-1)%2==lane and not Path('screen',g,'DONE.json').exists() and g not in bad]
  ready=[g for g in pending if Path('align',g,'INPUT.json').exists()]
  put(f'screen/lane{lane}.json',dict(utc=now(),pending=pending,ready=ready,bad=bad))
  if not pending:break
  if not ready:
   if time.monotonic()-start>5*3600 or Path('state/ALIGN_END').exists():break
   time.sleep(23);continue
  g=ready[0]
  with open('logs/'+g+'.screen.log','a') as f:
   rc=subprocess.run([sys.executable,'-u',__file__,g],stdout=f,stderr=f).returncode
  if rc:bad.append(g)
  if len(bad)>=2:break
 sys.exit(bool(pending or bad))
if __name__=='__main__':
 mode=sys.argv[1]
 if mode=='test':test()
 elif mode.startswith('G'):split(mode);scan.one(mode,44)
 else:drive(int(mode))
