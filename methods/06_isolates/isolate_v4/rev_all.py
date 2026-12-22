from core import *
import fcntl
lk=open('scanner/.reverse','w');fcntl.flock(lk,fcntl.LOCK_EX|fcntl.LOCK_NB)
jobs=list(load('align/plan.json'))
bad={};start=time.monotonic()
while True:
 pending=[g for g in jobs if g not in bad and not Path('reverse',g,'DONE.json').exists()]
 ready=[g for g in pending if Path('calls',g,'DONE.json').exists()]
 put('reverse/lane.json',dict(utc=now(),pending=pending,ready=ready,bad=bad))
 if not pending:break
 if not ready:
  if time.monotonic()-start>18000:break
  time.sleep(20);continue
 g=ready[0];print(now(),g,flush=True)
 with open('logs/'+g+'.rev.log','a')as f:rc=subprocess.run([sys.executable,'-u','bin/reverse.py',g],stderr=f,stdout=f).returncode
 if rc:bad[g]=rc
 if bad and g=='G000' or len(bad)>1:break
sys.exit(bool(pending or bad))
