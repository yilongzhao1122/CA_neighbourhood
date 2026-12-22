from common import *
def waitstage(name,gate=None):
 out=Path(gate or 'state/'+name+'.OK');state=Path('state/'+name+'.json')
 while not out.exists():
  if state.exists():
   j=load(state)
   if j['status']=='running':
    p=psutil.Process(j['pid'])
    assert p.username()==j['owner'] and p.cmdline()==j['argv'] and abs(p.create_time()-j['created'])<.05
   else:assert j['status']=='completed',(j['status'],j['log'])
  time.sleep(45)
def step(tag,l,h,gb,*args):
 f=Path('state/'+tag+'.json')
 if (Path('state')/(tag+'.OK')).exists():return
 if f.exists():
  if load(f)['status']=='running':waitstage(tag);return
  if load(f)['status']=='failed':raise RuntimeError(load(f)['log'])
 cmd=[sys.executable,'-u','bin/launch.py',tag,str(l),str(h),str(gb),sys.executable,'-u',*args]
 for attempt in range(8):
  mem={s.split(':')[0]:int(s.split()[1])/1024**2 for s in Path('/proc/meminfo').read_text().splitlines()if s.split(':')[0] in ['Dirty','Writeback']}
  if mem['Dirty']+mem['Writeback']>7:time.sleep(90);continue
  print(now(),cmd,flush=True);p=subprocess.run(cmd)
  if not p.returncode:return
  if f.exists():raise RuntimeError(load(f)['log'])
  time.sleep(80)
 raise RuntimeError('Inspect resources before resuming '+tag)
if __name__=='__main__':
 group=sys.argv[1];g=lock('post_'+group)
 if group=='fixed':
  waitstage('test_union_primary_class')
  step('order_union',57,59,15,'bin/order.py','union')
  waitstage('var_CsoSCA')
  waitstage('var_delta')
  waitstage('var_gamma')
  step('blocks_union',38,44,26,'bin/blocks.py')
 elif group=='hhq':
  waitstage('place_alpha_HHQ','s4/alpha_HHQ/place_core50/coverage.tsv')
  waitstage('var_iota_MICAH')
  step('local_HHQ',44,46,5,'bin/hhqlocal.py')
 elif group=='trees':
  waitstage('place_beta')
  step('branch_beta',128,136,12,'bin/branches.py','beta')
  waitstage('place_theta')
  step('branch_theta',164,170,10,'bin/branches.py','theta')
  waitstage('place_alpha_HHQ')
  waitstage('place_masked')
  step('branch_alpha',152,160,13,'bin/branches.py','alpha_HHQ')
 else:raise ValueError(group)
 put('state/post_'+group+'.end',dict(utc=now(),group=group))
