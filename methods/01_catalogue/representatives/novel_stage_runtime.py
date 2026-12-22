"""Small shared guard for downstream stages; never loads legacy runtime caps."""
from pathlib import Path
import datetime,json,os,resource,psutil
O=Path('__CA_WORK__')
now=lambda:datetime.datetime.now(datetime.timezone.utc).isoformat()

def atomic(p,x):
 p.parent.mkdir(parents=True,exist_ok=True)
 q=p.with_suffix(p.suffix+'.pending');q.write_text(json.dumps(x,ensure_ascii=False,indent=2)+'\n');os.replace(q,p)

def resources(memory_gib=32):
 resource.setrlimit(resource.RLIMIT_NOFILE,(65536,resource.getrlimit(resource.RLIMIT_NOFILE)[1]))
 cpus=sorted(os.sched_getaffinity(0));load=os.getloadavg()
 fallback=load[1]>len(cpus) and load[2]>len(cpus) and psutil.swap_memory().percent>0
 budget=max(1,min(512,int((.75 if fallback else .9)*len(cpus))));os.sched_setaffinity(0,cpus[:budget])
 reserve=max(.05*psutil.virtual_memory().total,32*1024**3)
 assert psutil.virtual_memory().available>reserve+memory_gib*1024**3,'memory reserve unavailable; do not reduce scientific data'
 assert psutil.disk_usage(O).free>100*1024**3,'insufficient shared space; personal NAS quota remains admin-owned'
 return {'CPU_budget':budget,'CPU_affinity':cpus[:budget],'shared_server_fallback':fallback,'memory_reserve_bytes':reserve}

def accepted_candidates():
 import pandas as pd
 d=O/'s4_enrichment';c=O/'s5_controls'
 for p in [d/'QA.json',c/'QA.json',d/'STEP4_GATE.json',c/'CONTROL_GATE.json']:
  assert json.loads(p.read_text())['pass'],('required scientific gate not passed',str(p))
 assert (d/'RECEIPT.json').is_file() and (c/'RECEIPT.json').is_file()
 pub=json.loads((O/'S4_S5_PUBLICATION.json').read_text());assert pub['candidate_count_gate_pass']
 path=d/'candidates_stats_verified.tsv';frame=pd.read_csv(path,sep='\t')
 assert len(frame)==frame['family_id'].nunique()==pub['distinct_main_candidate_families'] and 1<=len(frame)<=200
 assert frame['cohort'].eq('main70_5').all()
 return frame

def canonical_result(row):
 import hashlib
 cfg={'cohort':'main70_5','level':row['stratum_level'],'value':row['stratum_value']}
 key=hashlib.sha256(json.dumps(cfg,sort_keys=True).encode()).hexdigest()[:24]
 result=json.loads((O/'s4_enrichment/strata'/key/'DONE.json').read_text())
 assert result['config']==cfg and result['status']=='core_statistics_complete'
 return result
