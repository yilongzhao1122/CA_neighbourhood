from common import *
name,lo,hi,ram,*cmd=sys.argv[1:]
assert re.fullmatch('[a-zA-Z0-9_-]+',name)
lk=lock(name)
# Holdout adequacy sensitivity keeps 184:200. The pending all-window catalogue uses additional idle MAG positions.
if name=='enum_pool':
 lo,hi='208','224'
 assert Path('state/pool3.json').exists()
assert not Path('state/'+name+'.OK').exists(),name
cpus=[int(i) for i in Path('state/cpu').read_text().split(',')][int(lo):int(hi)]
assert len(cpus)==int(hi)-int(lo)>0
os.sched_setaffinity(0,cpus);r=guard()
r['cpu_3s_pct']=psutil.cpu_percent(interval=3)
assert r['diskGiB']>100 and r['availGiB']>r['totalGiB']*.15+float(ram) and r['cpu_3s_pct']+len(cpus)*100/os.cpu_count()<85,r
base='logs/'+name+'_'+datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%SZ')
out='state/'+name+'.json'
r.update(stage=name,run_id='CA4_20261215_1512Z',owner=psutil.Process().username(),pid=os.getpid(),created=psutil.Process().create_time(),argv=psutil.Process().cmdline(),cmd=cmd,log=base+'.log',resume='bash bin/start.sh '+' '.join([name,lo,hi,ram,*cmd]),code={p.name:digest(p) for p in Path('bin').glob('*') if p.is_file()},status='running')
with open(r['log'],'w') as f:
 p=subprocess.Popen(['/usr/bin/time','-v',*cmd],stdout=f,stderr=subprocess.STDOUT);r['process']=p.pid
 while p.poll()==None:
  r['heartbeat']=now();put(out,r)
  try:p.wait(timeout=20)
  except subprocess.TimeoutExpired:pass
 r.update(exit=p.returncode,end=now(),status='completed' if p.returncode==0 else 'failed')
 put(out,r);put(base+'.json',r)
 if p.returncode==0:put('state/'+name+'.OK',r)
 sys.exit(p.returncode)
