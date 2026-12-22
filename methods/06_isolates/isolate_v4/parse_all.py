from parse import *
assert Path('state/parse0.OK').exists()
root=Path('genomes')
def daemon():
 done=set();bad=set();jobs={};started=time.monotonic()
 with ft.ProcessPoolExecutor(10)as ex:
  while True:
   for f,n in list(jobs.items()):
    if not f.done():continue
    try:f.result()
    except Exception as err:
     append('logs/parse_errors.jsonl',dict(batch=n,utc=now(),error=repr(err),trace=traceback.format_exc()))
    if not (root/n/'DONE.json').exists():bad.add(n)
    del jobs[f]
   todo=[]
   for n in Q:
    if n in done|bad or n in jobs.values():continue
    if (root/n/'DONE.json').exists():done.add(n);continue
    if n in ('probe','mini','gzip','prior')or Path('downloads',n,'PUSH.json').exists():todo.append(n)
   for n in sorted(todo):
    if len(jobs)>=10:break
    jobs[ex.submit(batch,n)]=n
   pending=sorted(set(Q)-done-bad-set(jobs.values()))
   put(root/'PARSE_STATE.json',dict(utc=now(),ok=len(done),accessions=sum(len(Q[n])for n in done),jobs=list(jobs.values()),errors=sorted(bad),pending=pending))
   if not jobs and (not pending or Path('state/PC_BATCH_END').exists()or time.monotonic()-started>10800):break
   time.sleep(5 if jobs else 13)
 if bad or pending:sys.exit(2)
if __name__=='__main__':daemon()
