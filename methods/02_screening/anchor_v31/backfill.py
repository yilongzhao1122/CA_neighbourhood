from base import *
import multiprocessing as mp,fcntl
d=J/'windows/center_fill';d.mkdir(exist_ok=True)
lk=open(d/'lock','a');fcntl.flock(lk,fcntl.LOCK_EX|fcntl.LOCK_NB)
c=db(6);e=c.execute
meta=collections.defaultdict(list)
for x in e(f"""select distinct mag_key,cache_path,center_query_id,contig,center_start,center_end,center_strand,center_AA_length from 'results/matched.parquet' join '{W}/MAG_quality_taxonomy_species.parquet'using(mag_key)where center_hash is null order by mag_key""").fetchall():meta[x[0]].append(x)
items=sorted(meta)
def job(i):
 dst=d/f'm{i:05d}.tsv'
 if dst.exists():return
 vals=[]
 for m in items[i:i+80]:
  sub=meta[m];cts={z[3]for z in sub};by=collections.defaultdict(list)
  data=open(sub[0][1],'rb').read().split(b'>')
  for j,seq in enumerate(data[1:],1):
   title=seq.split(b'\n',1)[0].split(b' # ');ct=title[0].rsplit(b'_',1)[0].decode()
   if ct in cts:by[ct].append((int(title[1]),int(title[2]),j,'+'if int(title[3])==1 else '-'))
  for _,_,id,t,u,v,s,n in sub:
   j=int(id.split('_')[1]);rank=sorted(by[t]).index((u,v,j,s))
   aa=b''.join(data[j].splitlines()[1:]).upper().removesuffix(b'*')
   assert len(aa)==n and 10<=rank<len(by[t])-10,(m,id)
   vals.append(dict(center_query_id=id,recovered_hash=hashlib.sha256(aa).hexdigest(),recovered_ord=rank))
 tab(dst.with_suffix('.tmp'),vals);dst.with_suffix('.tmp').replace(dst)
with mp.get_context('fork').Pool(32)as pool:
 for num,_ in enumerate(pool.imap_unordered(job,range(0,len(items),80))):
  if num%30==0:print(now(),num)
e(f"create table h as from read_csv_auto('{d}/m*.tsv',delim='\t')")
dump(c,"select a.*replace(coalesce(center_hash,recovered_hash)as center_hash,coalesce(center_ord,recovered_ord)as center_ord)from 'results/matched.parquet'a left join h using(center_query_id)",'results/complete_pairs.parquet')
assert e("select count(*),countif(center_hash is null or center_ord is null)from 'results/complete_pairs.parquet'").fetchone()==(187692,0)
put(d/'DONE.json',dict(utc=now(),unique=e("select count(*)from h").fetchone()[0],population=len(items)))

