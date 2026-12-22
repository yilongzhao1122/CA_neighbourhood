"""Run the specified strict models on unique environmental broad AA, once."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
import datetime,json,os,psutil,subprocess,time
O=Path('__CA_WORK__')
D=O/'s1_anchors';EXE='__CA_ENVIRONMENTS__/annot-test/bin/hmmsearch'
now=lambda:datetime.datetime.now(datetime.timezone.utc).isoformat()
def atomic(path,obj):
 p=path.with_suffix(path.suffix+'.pending');p.write_text(json.dumps(obj,ensure_ascii=False,indent=2)+'\n');os.replace(p,path)
def upstream():
 j=json.loads((O/'logs/s1_environment_input.json').read_text())
 if j['state']=='finished':assert j['exit_code']==0;return True
 assert j['state']=='running',('input_job_failed',j['state'],j.get('exit_code'))
 p=psutil.Process(j['PID']);assert p.uids().real==os.getuid() and p.create_time()==j['created'] and p.cmdline()==j['command'] and p.status()!=psutil.STATUS_ZOMBIE
 return False
def run(item):
 model,command=item
 p=subprocess.Popen(command,stdin=subprocess.DEVNULL,stdout=subprocess.DEVNULL,stderr=subprocess.PIPE,text=True)
 code=p.wait();error=p.stderr.read();assert code==0,(model,code,error)
 return model
def main():
 assert not (D/'HMM_SCAN_SUMMARY.json').exists(),'reuse completed strict scans'
 while not (D/'INPUT_SUMMARY.json').exists():
  assert not upstream(),'finished_input_missing_summary'
  atomic(D/'SCAN_WAIT.json',{'utc':now(),'dependency':'s1_environment_input','stage':'waiting_real_AA_input_completion'})
  time.sleep(15)
 # The input summary is committed before its supervisor records completion.
 # Wait for that same verified job, rather than treating this short gap as failure.
 while not upstream():time.sleep(1)
 inp=json.loads((D/'INPUT_SUMMARY.json').read_text());spec=json.loads((D/'MODEL_PREPARATION.json').read_text())
 approval=json.loads((O/'RUN_STATE.json').read_text())['approved_amendments']
 assert any(x['type']=='include_PF20686_CsoSCA' for x in approval)
 iota=next(x for x in approval if x['type']=='iota_COG4337_self_HMM_cutoff')
 assert iota['full_sequence_bitscore_threshold']==192.48
 models=spec['models'];assert len(models)==9
 available=len(os.sched_getaffinity(0));budget=max(1,min(512,int(.9*available)));per_model=max(1,(budget-2*len(models))//len(models))
 # Follow the new shared-server fallback rather than the cancelled 85% guard.
 load=os.getloadavg();swap=psutil.swap_memory()
 fallback=load[1]>available and load[2]>available and swap.percent>0
 if fallback:budget=max(1,min(512,int(.75*available)));per_model=max(1,(budget-2*len(models))//len(models))
 os.sched_setaffinity(0,sorted(os.sched_getaffinity(0))[:budget])
 raw=D/'raw_hmmsearch';raw.mkdir(exist_ok=True)
 jobs=[]
 for m in models:
  name=m['model'];dom=raw/(name+'.domtblout');tbl=raw/(name+'.tblout');log=raw/(name+'.log')
  cmd=[EXE,'--cpu',str(per_model),'--seed','42','--noali','-Z',str(inp['unique_AA_sequences_written']),
       '--domtblout',str(dom),'--tblout',str(tbl),'-o',str(log)]
  if m['cutoff_rule']=='GA':cmd+=['--cut_ga']
  elif m['cutoff_rule']=='TC':cmd+=['--cut_tc']
  else:
   cutoff=192.48 if m['class']=='iota_COG4337' else m['full_sequence_bitscore_threshold']
   # Sequence threshold follows the task/reference calibration. Report all
   # domains in those admitted sequences; apply coverage to domain rows later.
   cmd+=['-T',format(cutoff,'.8g'),'--domT','0']
  cmd+=[m['path'],inp['fasta']]
  jobs.append((name,cmd))
 plan={'utc':now(),'models':models,'commands':dict(jobs),'HMMER_version':subprocess.run([EXE,'-h'],stdout=subprocess.PIPE,text=True).stdout.splitlines()[1],
       'nproc':available,'CPU_budget':budget,'threads_per_model':per_model,'parallel_models':len(models),
       'shared_server_fallback_to_75percent':fallback,'loadavg_at_start':load,'input_unique_AA':inp['unique_AA_sequences_written'],
       'custom_model_threshold_semantics':'full-sequence bitscore; domain HMM coverage>=0.6 applied in subsequent parsing; no invented domain cutoff equal to whole-protein score',
       'main_ligand_partial_hydrolase_and_step_QA_complete':False}
 atomic(D/'SCAN_PLAN.json',plan)
 progress=D/'SCAN_PROGRESS.json'
 done=json.loads(progress.read_text()).get('completed_models',[]) if progress.exists() else []
 assert set(done)<=set(dict(jobs))
 pending=[j for j in jobs if j[0] not in done]
 with ThreadPoolExecutor(max_workers=len(models)) as pool:
  futures={pool.submit(run,j):j[0] for j in pending}
  for f in as_completed(futures):
   done.append(f.result())
   atomic(progress,{'utc':now(),'completed_models':sorted(done),'planned_models':len(models),'strict_anchor_set_complete':False})
 counts={}
 for m in models:
  p=raw/(m['model']+'.domtblout')
  with p.open() as src:counts[m['model']]=sum(bool(l.strip()) and not l.startswith('#') for l in src)
 atomic(D/'HMM_SCAN_SUMMARY.json',{'utc':now(),'completed_models':sorted(done),'domain_rows_by_model':counts,
    'input_unique_AA':inp['unique_AA_sequences_written'],'commands':dict(jobs),'native_HMM_search_complete':True,
    'strict_CA_loci_or_ligand_checks_or_hydrolase_exclusion_or_step_QA_complete':False})
 print(json.dumps({'models_completed':len(done),'domain_rows_by_model':counts}),flush=True)
if __name__=='__main__':main()
