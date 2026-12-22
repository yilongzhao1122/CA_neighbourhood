import sys,os,datetime,json,hashlib,psutil,subprocess,time,csv,glob,collections,re,tempfile,fcntl
from pathlib import Path
N,O,V,W,R=map(lambda k:Path(os.environ[k]),'NOVWR')
D=V/'delivery';REG=O.parent/'01_anchor_registry/full_release_ORF_source_registry_v1/MAG_ORF_source_registry.parquet'
os.chdir(N)
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def H(z):return hashlib.sha256(z.encode() if isinstance(z,str) else z).hexdigest()
def digest(p):
 with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def atomic(f,data):
 f=Path(f);tmp=Path(str(f)+'.'+str(os.getpid())+'.tmp');tmp.write_text(data);tmp.replace(f)
def put(f,obj):atomic(f,json.dumps(obj,ensure_ascii=False,indent=1,default=str)+'\n')
def load(f):return json.loads(Path(f).read_text())
def guard():
 pol=load(O/'RESOURCE_POLICY.json');s=os.sched_getaffinity(0)
 assert s<=set(pol['MAG_execution_CPU_affinity']) and len(s)<=pol['MAG_effective_simultaneous_CPU_cap'] and not s&set(pol['CA_Competence_execution_CPU_affinity'])
 m=psutil.virtual_memory()
 return dict(utc=now(),cpus=sorted(s),load=os.getloadavg(),availGiB=m.available/2**30,totalGiB=m.total/2**30,diskGiB=psutil.disk_usage(N).free/2**30)
def db(n=5,mem=12):
 import duckdb
 duckdb.default_connection().execute('set threads=1')
 c=duckdb.connect(config={'threads':min(n,len(os.sched_getaffinity(0))),'memory_limit':f'{mem}GiB','temp_directory':str(N/'tmp'/str(os.getpid()))})
 c.execute('set preserve_insertion_order=false')
 return c
def dump(c,sql,name):
 f=Path(name);f.parent.mkdir(exist_ok=True,parents=True)
 tmp=str(f)+'.pending'
 fmt="parquet,compression zstd" if f.suffix=='.parquet' else "csv, header, delimiter '\t',null 'NA'"
 c.execute(f"copy ({sql}) to '{tmp}' (format {fmt})");os.replace(tmp,f)
def dicts(cur):
 cols=[v[0] for v in cur.description]
 return [dict(zip(cols,x)) for x in cur.fetchall()]
def write(f,rows):
 it=iter(rows);r=next(it);tmp=Path(str(f)+'.pending')
 with tmp.open('w') as h:
  w=csv.DictWriter(h,list(r),delimiter='\t',lineterminator='\n');w.writeheader();w.writerow(r);w.writerows(it)
 tmp.replace(f)
def lock(name):
 f=open('state/'+name+'.lock','a');fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB);return f
