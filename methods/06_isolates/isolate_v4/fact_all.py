from core import *
import fcntl
lk=open('scanner/.facts','w');fcntl.flock(lk,fcntl.LOCK_EX|fcntl.LOCK_NB)
jobs=list(load('align/plan.json'))
bad={};start=time.monotonic()
while True:
 pending=[g for g in jobs if g not in bad and not Path('occurrences',g,'DONE.json').exists()]
 done=set(g for j in Path('place').glob('R*/DONE.json')for g in load(j)['groups'])
 ready=[g for g in pending if Path('reverse',g,'DONE.json').exists() and Path('derived',g,'DONE.json').exists()]
 put('occurrences/lane.json',dict(utc=now(),pending=pending,ready=ready,bad=bad))
 if not pending:break
 if not ready:
  if time.monotonic()-start>15000:break
  time.sleep(20);continue
 g=ready[0];print(now(),g,flush=True)
 with open('logs/'+g+'.facts.log','a')as f:rc=subprocess.run([sys.executable,'-u','bin/facts.py',g],stderr=f,stdout=f).returncode
 if rc:bad[g]=rc
 if len(bad)>1:break
sys.exit(bool(pending or bad))
