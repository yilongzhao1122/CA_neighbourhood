"""Content fingerprints for non-ephemeral artifacts. Incremental with metadata and footer checks."""
from common import *
area=sys.argv[1]
z=Path('s6/audit');z.mkdir(exist_ok=True,parents=True)
patterns={
'raw':'''s3/resampling/results/k*.zst s3/resampling/results/k*.idx.tsv s3/resampling/results/k*.ok s3/resampling/results/*.json s3/resampling/support/*.meta s3/resampling/support/*_map.parquet s3/resampling/support/*_profiles.parquet s3/resampling/support/*.json s3/resampling/*.parquet s3/resampling/*.tsv s3/resampling/*.json s3/resampling/*.bin s3/resampling/*/*.parquet s3/resampling/*/*.tsv s3/resampling/*/*.json''',
'main':'''s1/*.parquet s1/*.tsv s1/arms/*.json s1/arms/p*/*.parquet s1/data/p*/*.parquet s1/data/p*/DONE.json
s2/*/*.parquet s2/*/FREEZE.json s2/dictionary/*/*.parquet s2/dictionary/*/*.json s2/pool/link/*.parquet s2/pool/link/DONE.json s2/pool/parts/*.parquet s2/pool/parts/*.json
s3/*/*/*.parquet s3/*/*/*.tsv s3/*/*/*.json s3/*/*/*/*.parquet s3/*/*/*/*.tsv s3/*/*/*/DONE.json s3/*/*.tsv s3/*/*.parquet
s5/*/*.parquet s5/*/*.tsv s5/*/*.json s5/*/*/*.tsv s5/annotation*/Pfam/t*/*.parquet s5/annotation*/KOfam/t*/*.parquet s5/nar/*/t7/*.parquet s5/regions/*/*.json s5/regions/*/*.parquet s6/next/* replay/*''',
'trees':'''s4/*.parquet s4/*.tsv s4/*.faa s4/*.json s4/*/*.parquet s4/*/*.tsv s4/*/*.json s4/*/*.treefile s4/*/*.iqtree s4/*/*.faa s4/*/*.afa s4/*/sites.cf.* s4/*/*.nwk s4/*/*/*.tsv s4/*/*/*.nwk s4/*/*/*.json s4/*/*/*.treefile s4/*/*/*.iqtree s4/*/*/*.afa s4/*/*/*.faa s4/*/*/*.parquet s4/*/place_*/q*/*.jplace s4/atlas/svg/*.svg s4/hosts/*/*/core.treefile s4/hosts/*/*/core.iqtree s4/hosts/*/*/*.faa s4/hosts/*/*/*.afa s5/nar/*/*.treefile s5/nar/*/*.iqtree s5/nar/*/*.afa s5/nar/*/*.faa s5/nar/*/*.json'''}
if area=='main':patterns[area]=patterns[area].replace('s3/*/*/','s3/[!r]*/*/')
def paths():
 seen=set()
 for token in patterns[area].split():
  if token.startswith('s3/[!r]*'):
   it=sorted(p for f in Path('s3').iterdir() if f.name!='resampling' for p in f.glob(token.split('/',2)[2]))
  else:it=sorted(Path('.').glob(token))
  for x in it:
   if str(x) in seen or x.is_symlink()or not x.is_file():continue
   if x.name.endswith('.pending')or x.name.startswith('PROGRESS'):continue
   seen.add(str(x));yield x
r=z/(area+'_partial.jsonl');cache={}
if r.exists():
 for line in r.read_text().splitlines():
  try:a=json.loads(line);cache[a['path']]=a
  except ValueError:pass
c=db(1,2);e=c.execute
def meta(p):
 if p.suffix!='.parquet':return None,None
 n=e(f"select num_rows from parquet_file_metadata('{p}')").fetchone()[0]
 col=[(a,b)for a,b,*_ in e(f"describe from '{p}'").fetchall()]
 return n,json.dumps(col,ensure_ascii=False,separators=(',',':'))
def main():
 G=2**20
 v=[];size=0;t=time.monotonic();prev=t;done=0
 with r.open('a')as f:
  for p in paths():
   st=p.stat();stamp=[st.st_mtime_ns,st.st_size]
   a=cache.get(str(p))
   if not a or stamp!=a['stamp']:
    n,cols=meta(p)
    h=hashlib.sha256()
    with p.open('rb') as src:
     while blk:=src.read(4*G):
      start=time.monotonic();h.update(blk);size+=len(blk)
      if size>=256*G:
       while min(psutil.cpu_percent(interval=.1),100)>82 or psutil.virtual_memory().available < psutil.virtual_memory().total*.16:time.sleep(8)
       time.sleep(max(0,size/G/90-(time.monotonic()-prev)));size=0;prev=time.monotonic()
    assert p.stat().st_mtime_ns==stamp[0] and p.stat().st_size==stamp[1]
    a=dict(path=str(p),sha256=h.hexdigest(),bytes=st.st_size,rows=n,schema=cols,stamp=stamp)
    f.write(json.dumps(a,ensure_ascii=False)+'\n');f.flush()
   v.append(a);done+=st.st_size
   if len(v)%100==0 or p.suffix=='.zst':print(now(),area,len(v),p,done,flush=True)
 write(z/(area+'_files.tsv'),v)
 atomic(z/(area+'.sha256'),''.join(x['sha256']+'  '+x['path']+'\n' for x in v))
 put(z/(area+'_files.json'),dict(utc=now(),files=len(v),bytes=done,parquet=sum(x['rows']!=None for x in v),coverage=patterns[area],wall=time.monotonic()-t))
 print(load(z/(area+'_files.json')))
if __name__=='__main__':main()
