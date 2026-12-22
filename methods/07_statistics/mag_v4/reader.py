"""Retrieve a query into a fresh folder. Leaves the signed result files unchanged."""
from common import *
import argparse,shlex
p=argparse.ArgumentParser()
p.add_argument('mode',choices=['fixed','pattern','pool','window'])
p.add_argument('key');p.add_argument('group',nargs='?')
p.add_argument('--shard');p.add_argument('--pages',default='1')
a=p.parse_args()
# No scheduling of science or launch processes. Bound all retrieval subprocesses by the site policy.
allowed=os.sched_getaffinity(0) & set(load(O/'RESOURCE_POLICY.json')['MAG_execution_CPU_affinity'])
allowed-=set(load(O/'RESOURCE_POLICY.json')['CA_Competence_execution_CPU_affinity'])
assert allowed
os.sched_setaffinity(0,sorted(allowed)[:3])
r=guard();assert r['availGiB']>r['totalGiB']*.15+8 and psutil.cpu_percent(interval=2)+len(r['cpus'])*100/os.cpu_count()<85
if a.group:assert a.group in load('CA_context_v4/inputs/design.json')['existing_class_mapping']
if a.mode=='pool':assert a.shard and re.fullmatch('k[1-9]_[0-9]+',a.shard)
else:assert not a.shard
if a.mode=='fixed':assert a.group
if a.mode=='window':assert re.fullmatch('M[0-9]+_[0-9]+',a.key)
else:assert 0<int(a.key)<2**40
out=Path('s6/on_demand')/datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S.%fZ')
out.mkdir(parents=True,exist_ok=False)
put(out/'request.json',dict(utc=now(),params=vars(a),cpu=r['cpus'],command=shlex.join(sys.argv)))
if a.mode=='window':
 from read_window import export
 export(a.key,out/'all_embeddings.tsv')
elif a.mode=='fixed':
 import reader_lookup,armread
 pid=int(a.key);reader_lookup.run(out,pid,a.group)
 z=out/f'{pid}_{a.group}'
 rec=next(csv.DictReader((z/'zero_and_pool.tsv').open(),delimiter='\t'))
 if rec['eid']not in ['','NA']:
  armread.export(rec['shard'],int(rec['eid']),z/'arm_cells.tsv')
  assert len(list(csv.DictReader((z/'arm_cells.tsv').open(),delimiter='\t')))==10800
else:
 import reader_export
 reader_export.main(out,int(a.key),a.shard,a.group,a.pages)
ff={str(q):digest(q)for q in out.rglob('*')if q.is_file()}
put(out/'DONE.json',dict(utc=now(),sha256=ff));print(out,len(ff),flush=True)
