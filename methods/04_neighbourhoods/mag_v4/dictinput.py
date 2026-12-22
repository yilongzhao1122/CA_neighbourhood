from common import *
import shutil
base=Path('s2/dictionary');base.mkdir(exist_ok=True)
mode=sys.argv[1]
def partition(c,parts,name):
 root=base/name
 if (root/'parts.OK').exists():
  assert load(root/'parts.OK')['files']==parts;return
 root.mkdir(exist_ok=True)
 part_dir=root/'buckets'
 if not part_dir.exists():
  tmp=root/('build_'+str(os.getpid()))
  c.execute(f"""copy (select *,left(aa_sha256,1) as bucket from read_parquet({parts})) to '{tmp}' (format parquet,compression zstd,partition_by (bucket))""")
  tmp.rename(part_dir)
 expected=sum(load(Path(p).parent/'DONE.json')['unique_aa'] for p in parts)
 n=c.execute(f"select count(*) from '{part_dir}/bucket=*/*.parquet'").fetchone()[0]
 assert expected==n
 put(root/'parts.OK',dict(utc=now(),files=parts,n=n))
def fasta(c,lane,output,cond):
 if output.exists():return
 temp=Path(str(output)+'.partial')
 with temp.open('wb') as f:
  cur=c.execute(f"""select '>'||aa_sha256||chr(10)||aa_sequence||chr(10) as fasta from '{lane}' where {cond} order by aa_sha256""")
  while rows:=cur.fetchmany(16384):f.write(''.join(r[0] for r in rows).encode())
 temp.replace(output)
def combine(c,lane):
 tag='first' if lane=='first' else 'full'
 d=base/tag;d.mkdir(exist_ok=True)
 for b in '0123456789abcdef':
  p=d/(b+'.parquet')
  if not p.exists():
   files=[str(base/'early'/f'buckets/bucket={b}/*.parquet')] if lane=='first' else [str(base/'first'/(b+'.parquet')),str(base/'late'/f'buckets/bucket={b}/*.parquet')]
   sql=f"""select aa_sha256,any_value(aa_sequence) aa_sequence,bool_or(disc) disc,bool_or(held) held from read_parquet({files},hive_partitioning=false) group by 1 order by aa_sha256"""
   dump(c,sql,p)
  if lane=='first':
   fasta(c,p,d/(b+'.train.faa'),'disc')
   fasta(c,p,d/(b+'.held.faa'),'held and not disc')
  else:fasta(c,p,d/(b+'.pool.faa'),'true')
  print(now(),lane,b,flush=True)
 stats=dicts(c.execute(f"""select count(*) n,countif(disc) n_train,countif(held) n_held,countif(disc and held) exact_leak,countif(sha256(aa_sequence)<>aa_sha256) errors,min(length(aa_sequence)) min_len,max(length(aa_sequence)) max_len from '{d}/*.parquet'"""))[0]
 assert stats['errors']==0
 if lane!='first':
  prev=load(base/'first/SUMMARY.json')
  assert all(stats[k]==prev[k] for k in ['n_train','n_held','exact_leak'])
 for label in (['train','held'] if lane=='first' else ['pool']):
  out=base/(label+'.faa');tmp=Path(str(out)+'.partial')
  if not out.exists():
   with tmp.open('wb') as f:
    for p in sorted(d.glob('*.'+label+'.faa')):
     with p.open('rb') as src:shutil.copyfileobj(src,f,4*1024**2)
   tmp.replace(out)
  stats[label+'_sha']=digest(out)
 print(now(),stats,flush=True);put(d/'SUMMARY.json',stats)
def main():
 c=db(8,18)
 if mode=='early':
  assert Path('state/geometry_early.OK').exists()
  paths=[str(Path(f's2/geometry/p{i:03d}/aa.parquet')) for i in range(20)]
  aa=[str(Path(f's1/data/p{i:03d}/files.parquet')) for i in range(20)]
  assert c.execute(f"""select count(*) from read_csv('s1/split.tsv',delim='\t',header=true) anti join read_parquet({aa}) using(mag_key)""").fetchone()[0]==0
  assert load('state/progress_arms.json')['totals']['targets']==25169
  partition(c,paths,'early');combine(c,'first')
 else:
  assert Path('s2/geometry/DONE.json').exists() and Path('s1/arms/FREEZE.json').exists() and Path('state/dict_early.OK').exists()
  rest=sorted(set(glob.glob('s2/geometry/p*/aa.parquet'))-set(load(base/'early/parts.OK')['files']))
  partition(c,rest,'late');combine(c,'full')
main()
