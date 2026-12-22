from core import *
assert Path('state/fit0.OK').exists()
pilot=load('align/G000/set.json')['batches']
queue=sorted({v['batch'] for v in read('census/queue.tsv')}-set(pilot))
# Up to 8 packages (~1.2M proteins); cross-batch identical sequences via separate SHA reconciliation
groups={'G%03d'%(1+i//8):queue[i:i+8]for i in range(0,len(queue),8)}
lane=int(sys.argv[1]);sub={n:g for i,(n,g)in enumerate(groups.items())if i%3==lane}
if lane==0:put('align/plan.json',{'G000':pilot,**groups})
start=time.monotonic();bad=[]
while True:
 pending=[x for x in sub if x not in bad and not Path('align',x,'DONE.json').exists()]
 ready=[n for n in pending if all(Path('genomes',x,'DONE.json').exists()for x in sub[n])]
 put('align/lane%d.json'%lane,dict(utc=now(),waiting=pending,ready=ready,errors=bad))
 if not pending:break
 if not ready:
  if time.monotonic()-start>5*3600 or Path('state/PARSE_END').exists():break
  time.sleep(24);continue
 k=ready[0];print(now(),k,sub[k],flush=True)
 cmd=[sys.executable,'-u','bin/fit_homology.py',k,'40',*sub[k]]
 logfile=Path('logs',k+'.align.log')
 with logfile.open('a')as f:out=subprocess.run(cmd,stdout=f,stderr=f)
 if out.returncode:bad.append(k)
 if len(bad)>=2:break
print(now(),bad,pending)
sys.exit(bool(bad or pending))
