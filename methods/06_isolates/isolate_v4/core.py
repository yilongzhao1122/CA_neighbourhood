import sys,time,csv,hashlib,json,gzip,os,datetime as dt,re,collections,subprocess,shutil
from pathlib import Path
I,B,V,O,W,R=[Path(os.environ[x]) for x in 'I B V O W R'.split()]
def now():return dt.datetime.now(dt.timezone.utc).isoformat(timespec='seconds')
def sha(p):
 with Path(p).open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
def atomic(p,data):
 p=Path(p);assert p.resolve().is_relative_to(I);p.parent.mkdir(exist_ok=True,parents=True)
 t=p.with_name(p.name+'.writing')
 if type(data)==bytes:t.write_bytes(data)
 else:t.write_text(data)
 t.replace(p)
def put(p,j):atomic(p,json.dumps(j,default=str,ensure_ascii=False,indent=1)+'\n')
def load(p):return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def append(p,j):
 with Path(p).open('a')as f:f.write(json.dumps(j,default=str,ensure_ascii=False)+'\n')
def read(p):
 f=gzip.open if str(p).endswith('.gz')else open
 with f(p,'rt',encoding='utf-8-sig')as g:yield from csv.DictReader(g,delimiter='\t')
def write(p,data,keys=None):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);t=p.with_name(p.name+'.writing')
 opt=gzip.open if p.suffix=='.gz'else open
 with opt(t,'wt')as f:
  w=None
  if keys:w=csv.DictWriter(f,keys,delimiter='\t',lineterminator='\n');w.writeheader()
  for a in data:
   if w is None:w=csv.DictWriter(f,list(a),delimiter='\t',lineterminator='\n');w.writeheader()
   w.writerow(a)
 t.replace(p)
def db(threads=4,gb=12):
 import duckdb
 c=duckdb.connect(config={'threads':min(threads,len(os.sched_getaffinity(0))),'memory_limit':f'{gb}GB','temp_directory':str(I/f'tmp/db{os.getpid()}'),'preserve_insertion_order':'false'})
 return c
def sqlcopy(e,sql,p):
 p=Path(p);assert p.resolve().is_relative_to(I)
 p.parent.mkdir(exist_ok=True,parents=True)
 t=p.with_name(p.name+'.writing')
 n=e(f"copy ({sql}) to '{t}' (format parquet, compression zstd)").fetchone()[0];t.replace(p)
 print(now(),p,n,flush=True);return n
