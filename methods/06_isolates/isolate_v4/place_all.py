from core import *
import subprocess
assert Path('state/testplace.OK').exists()
plan=load('align/plan.json')
tasks=collections.defaultdict(list)
for i,k in enumerate(plan):
 if i:tasks['R%02d'%((i-1)//3+1)].append(k)
start=time.monotonic();bad=[]
while True:
 pending=[k for k in tasks if k not in bad and not Path('place',k,'DONE.json').exists()]
 ready=[k for k in pending if all(Path('ca',g,'GEOMETRY.json').is_file() for g in tasks[k])]
 put('place/lane.json',dict(utc=now(),tasks=tasks,ready=ready,pending=pending,bad=bad))
 if not pending:break
 if not ready:
  if time.monotonic()-start>18000 or Path('state/GEOM_END').exists():break
  time.sleep(19);continue
 k=ready[0]
 with open('logs/'+k+'.place.log','a')as f:rc=subprocess.run([sys.executable,'-u','bin/prior_place.py',k,*tasks[k]],stdout=f,stderr=f).returncode
 if rc:bad.append(k)
 if len(bad)>=2:break
sys.exit(bool(bad or pending))
