from base import *
import gzip,multiprocessing
os.chdir('gamma')
src=[r['source_shard']for r in rows(S/'ENVIRONMENT_INPUT_SOURCES.tsv')]
assert len(set(src))==len(src)==4044 and all(i.startswith('include.') for i in src)
def collect(sh):
 def scan(folder,key):
  d=collections.defaultdict(list)
  with gzip.open(R/'results'/folder/sh/'domains.tsv.gz','rb')as f:
   assert next(f).startswith(b'protein_id\tdatabase\tsignature')
   for l in f:
    if key not in l:continue
    x=l.split(b'\t');lo,hi,a,b,n=map(int,x[3:8])
    if x[2].split(b'|')[-1]==key and float(x[9])<=.01 and (b-a+1)/n>=.6:
     d[x[0]].append((float(x[12]),lo,hi,a,b,n,float(x[9])))
  return d
 cg=scan('rps',b'COG0663');cd=scan('rps_probe',b'cd00710');out=[]
 for k in sorted(cg.keys() & cd.keys()):
  v=[(min(a[2],b[2])-max(a[1],b[1])+1,a,b)for a in cg[k]for b in cd[k]]
  ov,a,b=max(v)
  if ov>=90:out.append([sh,k.decode(),ov,*a,*b])
 return out
if not Path('aligned.tsv').exists():
 with multiprocessing.Pool(min(12,len(os.sched_getaffinity(0))))as pool,open('partial.tsv','w') as out:
  w=csv.writer(out,delimiter='\t',lineterminator='\n');w.writerow(['shard','query_id','overlap']+[i+'_'+j for i in ('cog','cdd')for j in 'bits start end p1 p2 size eval'.split()])
  for j,data in enumerate(pool.imap(collect,src)):
   w.writerows(data)
   if j%500==499:print(j+1,now(),flush=True)
 os.replace('partial.tsv','aligned.tsv')
c=db(6);e=c.execute
if not Path('aligned.parquet').exists():
 e(f"create temp table m as select * from read_csv_auto('aligned.tsv',delim='\t',header=true)")
 dump(c,f"""select m.*,l.* exclude(shard,query_id),coalesce(d.v2_extended,false) old_extended,d.lane old_lane from m left join '{V2}/tmp/ingest/b*.parquet' l using(shard,query_id) left join '{D}/anchors_v2.parquet' d using(shard,query_id)""",'aligned.parquet')
 assert e("select count(*)=count(distinct (shard,query_id)) from 'aligned.parquet'").fetchone()[0]
print(e("select partial,old_extended,count(*),count(distinct aa_sha256) from 'aligned.parquet' group by all order by 3 desc").fetchall(),flush=True)
need={k for k, in e("select distinct aa_sha256 from 'aligned.parquet' where partial='00' and not old_extended").fetchall()}
if not Path('more.faa').exists():
 with open('tmp.faa','w')as f:
  for k,s in fasta(S/'broad_environment_unique.faa'):
   if k in need:
    assert sha(s)==k;f.write('>'+k+'\n'+s+'\n');need.remove(k)
  assert not need,len(need)
 os.replace('tmp.faa','more.faa')
put('COVERAGE.json',dict(utc=now(),environment=len(src),nseq=sum(1 for _ in fasta('more.faa')),rows=e("select count(*) from 'aligned.parquet'").fetchone()[0]))
