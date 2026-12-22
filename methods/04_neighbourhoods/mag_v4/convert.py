from common import *
from extract import headers
import multiprocessing as mp
pilot=sys.argv[1]=='pilot'
assert Path('state/'+('pilot' if pilot else 'extract')+'.OK').exists()
intcols=set('ord0 cds_from cds_to aa_len excluded edge_bp ct_len excluded_nearest visible_left visible_right old_feasible n_pool n_max ncds nt_read protein_bytes genes_kept round'.split())|set(headers['pools'].split()[2:])
floatcols={'dna_gc','local_gc','genes_per_kb','local_mean_AA'}
def fmt(t):
 return {z:'BIGINT' if z in intcols else 'DOUBLE' if z in floatcols else 'VARCHAR' for z in headers[t].split()}
def convert(k):
 path=Path('s1/data')/f'p{k:03d}';path.mkdir(exist_ok=True,parents=True);ok=path/'DONE.json'
 ids=parts[k]
 if ok.exists():
  a=load(ok);assert a['shards']==ids and all(digest(path/f)==hs for f,hs in a['sha256'].items())
  return a['rows']
 c=db(2,3);e=c.execute;files=[Path('s1/raw')/f'b{i:04d}' for i in ids]
 expect=collections.Counter()
 for p in files:expect.update(load(p/'DONE.json')['rows'])
 counts={};hs={}
 for t in headers:
  fn=t+'.parquet';src=[str(p/(t+'.tsv.gz')) for p in files]
  dump(c,f"""from read_csv({src},delim='\t',header=true,columns={fmt(t)},auto_detect=false,compression='gzip',parallel=false)""",path/fn)
  e(f"create view {t} as from '{path}/{fn}'")
  counts[t]=e(f"select count(*) from {t}").fetchone()[0];assert counts[t]==expect[t],(t,counts[t],expect[t])
  hs[fn]=digest(path/fn)
 for t in ('genes','centers'):
  assert e(f"select count(distinct query_id) from {t}").fetchone()[0]==counts[t]
 assert e("select count(*) from genes where sha256(sequence)<>aa_sha256 or length(sequence)<>aa_len").fetchone()[0]==0
 e("create temp table a as select * from 's1/anchors.parquet' semi join files using(mag_key)")
 e("create temp table w as select * from 's1/original_windows.parquet' semi join files using(mag_key)")
 e("create temp table g as select * exclude(sequence,dna_gc) from genes")
 fail={}
 def zero(name,s):
  n=e('select count(*) from ('+s+')').fetchone()[0];fail[name]=n
  if n:dump(c,s,path/(name+'.tsv'));print(e(s+' limit 1').fetchone(),flush=True)
 zero('anchor_errors',"""select a.query_id from a left join centers c using(query_id) left join g using(query_id) where c.mag_key is null or g.mag_key is null or a.aa_sha256<>g.aa_sha256 or c.visible_left<>least(10,a.ord0) or c.visible_right<>least(10,a.n_after)""")
 zero('center_errors',"""select w.window_id,w.center_query_id from w left join g on g.query_id=w.center_query_id where g.query_id is null or (w.mag_key,w.contig,w.center_start,w.center_end,w.center_strand,w.center_hash,w.center_ord) is distinct from (g.mag_key,g.contig,g.cds_from,g.cds_to,g.strand,g.aa_sha256,g.ord0)""")
 zero('ordinal_errors',"""select n.window_id,n.query_id from 's1/original_neighbors.parquet' n join w using(window_id) left join g on g.query_id=n.query_id where g.query_id is null or (g.contig,g.mag_key,g.aa_sha256,g.cds_from,g.cds_to,g.strand,g.ord0-w.center_ord,g.partial) is distinct from (w.contig,w.mag_key,n.aa_sha256,n.neighbor_start,n.neighbor_end,n.neighbor_strand,n.genomic_offset,n.partial) or n.relative_ORF<>(g.ord0-w.center_ord)*if(w.center_strand='-',-1,1)""")
 zero('duplicates',"""select target_id,control_id from pools group by 1,2 having count(*)>1""")
 zero('pool_errors',"""select p.target_id,p.control_id from pools p left join centers r on p.control_id=r.query_id left join centers z on p.target_id=z.query_id left join g on g.query_id=p.control_id where r.query_id is null or z.query_id is null or g.query_id is null or g.partial!='00' or g.excluded or r.mag_key<>z.mag_key or r.strand<>z.strand or r.visible_left<>10 or r.visible_right<>10 or tol20<>(5*r.aa_len between 4*z.aa_len and 6*z.aa_len and 5*r.edge_bp between 4*z.edge_bp and 6*z.edge_bp)::int or (radius20=1 and overlaps_target=1)""")
 zero('replay_changes',"select * from pairs where status!='equal' or old_feasible is not null and old_feasible!=n_pool")
 zero('key_errors',"select * from (select mag_key,contig,ord0 from g group by 1,2,3 having count(*)<>1)")
 assert not any(fail.values()),(k,fail)
 counts.update(old_windows=e("select count(*) from w").fetchone()[0],anchors=e('select count(*) from a').fetchone()[0],windows_negative=e("select count(*) from w where center_strand='-'").fetchone()[0],old_neighbors=e("select sum(visible_left+visible_right) from w join centers on center_query_id=centers.query_id").fetchone()[0],short=e("select count(*) from a where not full_window").fetchone()[0])
 c.close();put(ok,dict(utc=now(),shards=ids,rows=counts,errors=fail,sha256=hs))
 return counts
if __name__=='__main__':
 n=sum(1 for _ in open('s1/shards.tsv'))-1
 parts=[list(range(10))]+[list(range(i,min(n,i+16))) for i in range(10,n,16)]
 total=collections.Counter()
 jobs=1 if pilot else min(6,len(os.sched_getaffinity(0))//3)
 with mp.get_context('fork').Pool(jobs) as pool:
  for i,count in enumerate(pool.imap_unordered(convert,range(1 if pilot else len(parts))),1):
   total.update(count)
   print(i,dict(total),flush=True)
   put('state/progress_convert.json',dict(utc=now(),pilot=pilot,parts=i,rows=total))
 c=db(4)
 if pilot:
  assert total['files']==311 and total['windows_negative'] and total['short']
  assert c.execute("select count(distinct CA_class) from 's1/anchors.parquet' semi join 's1/data/p000/files.parquet' using(mag_key)").fetchone()[0]==9
 else:
  assert total['files']==83583 and total['anchors']==110679 and total['pairs']==25169
  assert total['old_neighbors']==c.execute("select count(*) from 's1/original_neighbors.parquet'").fetchone()[0]
 put('state/'+('pilot_QA' if pilot else 'raw_QA')+'.json',dict(utc=now(),rows=total,errors=0,parts=1 if pilot else len(parts)))
