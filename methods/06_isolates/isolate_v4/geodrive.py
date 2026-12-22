from core import *
jobs=list(load('align/plan.json'))
errors=[];start=time.monotonic()
while True:
 pending=[g for g in jobs if g not in errors and not Path('ca',g,'GEOMETRY.json').exists()]
 ready=[g for g in pending if Path('screen',g,'DONE.json').exists()]
 put('ca/lane.json',dict(utc=now(),pending=pending,ready=ready,errors=errors))
 if not pending:break
 if not ready:
  if time.monotonic()-start>18000 or Path('state/SCAN_END').exists():break
  time.sleep(15);continue
 g=ready[0]
 print(now(),g,flush=True)
 with open('logs/'+g+'.geometry.log','a')as f:rc=subprocess.run([sys.executable,'-u','bin/geometry.py',g,'23'],stderr=f,stdout=f).returncode
 if rc:errors.append(g)
 if len(errors)>1:break
sys.exit(bool(pending or errors))
