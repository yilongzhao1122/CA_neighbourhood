from core import *
import fcntl
lk=open('scanner/.find','w');fcntl.flock(lk,fcntl.LOCK_EX|fcntl.LOCK_NB)
jobs=list(load('align/plan.json'))
bad={};start=time.monotonic()
while True:
 pending=[g for g in jobs if g not in bad and not Path('calls',g,'DONE.json').exists()]
 ready=[g for g in pending if Path('align',g,'DONE.json').exists()]
 put('calls/lane.json',dict(utc=now(),pending=pending,ready=ready,bad=bad))
 if not pending:break
 if not ready:
  if time.monotonic()-start>18000:break
  time.sleep(18);continue
 g=ready[0];print(now(),g,flush=True)
 with open('logs/'+g+'.calls.log','a')as f:rc=subprocess.run([sys.executable,'-u','bin/finder.py',g],stderr=f,stdout=f).returncode
 if rc:bad[g]=rc
 if len(bad)>1:break
sys.exit(bool(pending or bad))
