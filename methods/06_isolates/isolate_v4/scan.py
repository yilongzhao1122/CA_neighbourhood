from core import *
import concurrent.futures as ft,fcntl
D=Path('models')
exe=os.getenv('TA')+'/hmmsearch'
blast='__CA_ENVIRONMENTS__/ca_mining/bin/rpsblast'
def one(g,threads):
 a=Path('align',g);d=Path('screen',g);d.mkdir(exist_ok=True,parents=True)
 fd=(d/'LOCK').open('w');fcntl.flock(fd,fcntl.LOCK_EX|fcntl.LOCK_NB)
 if (d/'DONE.json').exists():return
 models={i['model']:i for i in read(D/'search.tsv')}
 rps=load(D/'rps.json')
 data=a/'all.faa';h=load(a/'INPUT.json')['sha']
 fa=str(data.resolve())
 assert sha(fa)==h
 print(now(),'input',g,threads,h,flush=True)
 def task(k):
  r=k in rps
  stamp=d/(k+'.json')
  if stamp.exists():return load(stamp)
  start=time.monotonic();fn=d/(k+'.txt');t=fn.with_suffix('.tmp')
  if r:
   cmd=[blast,'-query',fa,'-db',rps[k]['reference'],'-num_threads','3','-evalue','0.01','-outfmt','6 qseqid sseqid evalue bitscore qstart qend sstart send slen','-out',str(t)]
  else:
   j=models[k];how=j['how']
   if how in ('ga','tc'):args=['--cut_'+how]
   elif how=='custom':args=['-T',j['threshold'],'--domT','0']
   elif how=='raw':args=['-E','10','--domE','10','-Z','18000000']
   else:
    assert how in ('full','domain')
    s=str(min(10,float(j['threshold'])));args=['-T',s,'--domT',s]
   cmd=[exe,'--seed','42','--cpu','0','--noali','--domtblout',str(t),'-o','/dev/null',*args,j['path'],fa]
  with open(d/(k+'.err'),'ab')as f:
   x=subprocess.run(cmd,stderr=f)
   x.check_returncode()
  if not r:assert b'# [ok]'in t.read_bytes()[-170:]
  t.replace(fn)
  val=dict(utc=now(),name=k,cmd=cmd,sha=sha(fn),elapsed=round(time.monotonic()-start,2),size=fn.stat().st_size)
  put(stamp,val);print(now(),g,k,val['elapsed'],val['size'],flush=True);return val
 tasks=['rps','rps_probe',*sorted(models,key=lambda n: (-int(models[n]['length']),n))]
 with ft.ThreadPoolExecutor(max(1,threads-6))as ex:res=list(ex.map(task,tasks))
 def rows():
  for key in tasks:
   i=models.get(key,{})
   with open(d/(key+'.txt'))as f:
    for ln in f:
     if ln.startswith('#'):continue
     v=ln.split()
     if key in rps:
      q,sub,ev,bits,al,ar,x,y,L=v
      model=rps[key]['subject_ids'][sub];u=v[4];w=v[5];step='rps';fs=ds=bits;de=ev
     else:
      q=v[0];L=v[5];ev=v[6];de=v[12];fs=v[7];ds=v[13];x,y,al,ar,u,w=v[15:21];step=i['how'];model=key
      if step=='full' and float(fs)<float(i['threshold']):continue
      if step=='domain'and float(ds)<float(i['threshold']):continue
     yield dict(qid=q,model=model,rule=step,full_score=fs,dom_score=ds,evalue=ev,independent_e=de,hmm_lo=x,hmm_hi=y,hmm_len=L,ali_lo=al,ali_hi=ar,env_lo=u,env_hi=w,hmm_cov=(int(y)-int(x)+1)/int(L))
 t=d/'calls.tsv'
 write(t,rows());c=db(2,4);e=c.execute
 n=sqlcopy(e,f"select * from read_csv('{t}',delim='\t',header=true,types={{'qid':'INT','model':'VARCHAR','full_score':'DOUBLE','dom_score':'DOUBLE','evalue':'DOUBLE','independent_e':'DOUBLE'}})",d/'calls.parquet')
 assert e(f"select count(*)from '{d}/calls.parquet' anti join '{a}/unique.parquet'using(qid)").fetchone()[0]==0
 counts=e(f"select model,count(distinct qid)from '{d}/calls.parquet'group by 1").fetchall();c.close()
 assert all(dict(counts).get(k,0)>0 for k in ['PF00484','PF00194','COG0663','cd00710','PF05982','PF00543','K02036','K02037','K02038'])
 put(d/'DONE.json',dict(utc=now(),g=g,proteins=load(a/'INPUT.json')['unique'],tasks=len(res),records=n,counts=dict(counts),script=sha(__file__),data=h,model_manifest=sha(D/'search.tsv'),result=sha(d/'calls.parquet')))
 print(now(),g,'end',n,flush=True)
if __name__=='__main__':one(sys.argv[1],int(sys.argv[2]))
