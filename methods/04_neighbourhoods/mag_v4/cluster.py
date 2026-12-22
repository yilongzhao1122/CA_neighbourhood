from common import *
import shutil
MM=Path('__CA_ENVIRONMENTS__/annot-test/bin/mmseqs')
dbroot=N/'s2/dictionary'
def execute_native(d,tag,cmd,output):
 ok=d/(tag+'.ok')
 if ok.exists():
  assert load(ok)['cmd']==list(map(str,cmd)) and digest(output)==load(ok)['sha'];return
 assert not output.exists(),f'review unreceipted output {output}'
 with (d/(tag+'.log')).open('a') as f:
  proc=subprocess.Popen(list(map(str,cmd)),stdout=f,stderr=f,stdin=subprocess.DEVNULL,cwd=d)
  x=psutil.Process(proc.pid)
  meta=dict(utc=now(),pid=proc.pid,owner=x.username(),created=x.create_time(),cmd=list(map(str,cmd)),actual=x.cmdline(),affinity=x.cpu_affinity(),resources=guard())
  put(d/(tag+'.process.json'),meta);print(now(),cmd,flush=True)
  rc=proc.wait();meta.update(exit=rc,end=now());put(d/(tag+'.process.json'),meta);assert rc==0
  meta['sha']=digest(output);put(ok,meta)
def cluster(label):
 d=dbroot/label;d.mkdir(exist_ok=True);os.environ['TMPDIR']=str(N/'tmp')
 train=label=='train';source='train' if train else 'pool';fa=dbroot/(source+'.faa');summary=load(dbroot/('first' if train else 'full')/'SUMMARY.json')
 assert digest(fa)==summary[source+'_sha']
 cap=len(os.sched_getaffinity(0));version=subprocess.check_output([MM,'version'],text=True).strip()
 prev=load(V/'families/verified/LINCLUST_DONE.json')['command']
 assert str(MM)==prev[0]
 cmd=[MM,'easy-linclust',fa,d/'cluster',N/'tmp'/('mmseqs_'+label),'--min-seq-id','0.3','-c','0.8','--cov-mode','0' if label=='bilateral' else '1','--cluster-mode','2','--threads',cap,'--split-memory-limit','8G']
 output=d/'cluster_cluster.tsv'
 if (d/'linclust.ok').exists():
  # Native completed on different CPU allocation. No native execution in this branch.
  native=load(d/'linclust.ok')
  assert native['exit']==0 and output.exists()
  cmd[cmd.index('--threads')+1]=native['cmd'][native['cmd'].index('--threads')+1]
 execute_native(d,'linclust',cmd,output)
 c=db(8,19);e=c.execute
 path=dbroot/('first' if train else 'full')
 e(f"""create view seq as select aa_sha256 from '{path}/*.parquet' where {'disc' if train else 'true'}""")
 e(f"""create table hits as select column0 family_id,column1 aa_sha256 from read_csv('{output}',header=false,delim='\t',all_varchar=true,quote='')""")
 n,nd,nf=e("select count(*),count(distinct aa_sha256),count(distinct family_id) from hits").fetchone()
 assert n==nd and e('select count(*) from hits anti join seq using(aa_sha256)').fetchone()[0]==0
 assert e("select count(*) from hits h anti join (select aa_sha256 from hits where aa_sha256=family_id) g on h.family_id=g.aa_sha256").fetchone()[0]==0
 dump(c,"select s.aa_sha256,coalesce(family_id,s.aa_sha256) family_id,family_id is null singleton_repair from seq s left join hits using(aa_sha256)",d/'members.parquet')
 count=e(f"select count(*),count(distinct family_id),countif(singleton_repair) from '{d}/members.parquet'").fetchone()
 assert count[0]==summary['n_train' if train else 'n'] and count[0]==n+count[2]
 if not train:
  e(f"create view changes as select o.family_id old_id,b.family_id new_id,coalesce(o.aa_sha256,b.aa_sha256) aa_sha256 from '{V}/families/verified/neighbor_family_members.parquet' o full join '{d}/members.parquet' b using(aa_sha256)")
  dump(c,"from changes",d/'member_changes.parquet')
  dump(c,"""with m as (select old_id,new_id,count(*) n from changes group by 1,2)
  select *,if(old_id is not null,sum(n)over(partition by old_id),null) old_size,if(new_id is not null,sum(n)over(partition by new_id),null) new_size,
  if(old_id is not null,count(new_id)over(partition by old_id),null) destinations,if(new_id is not null,count(old_id)over(partition by new_id),null) origins from m""",d/'crosswalk.parquet')
 result=dict(utc=now(),label=label,mmseqs_version=version,cmd=cmd,n=nd,families=nf,complete_rows=count[0],complete_families=count[1],repair=count[2],sha=digest(d/'members.parquet'))
 put(d/'DONE.json',result);print(result)
if __name__=='__main__':cluster(sys.argv[1])
