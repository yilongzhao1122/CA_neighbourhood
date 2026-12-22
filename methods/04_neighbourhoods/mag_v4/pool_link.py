from common import *
def main():
 root=Path('s2/pool');p=root/'parts';out=root/'link';out.mkdir(exist_ok=True)
 frozen=load('s2/union/FREEZE.json')
 c=db(3,15);e=c.execute
 e("""create temp table ids as select wid,cid from 's2/union/key.parquet' join 's2/union/centers.parquet' on query_id=center_query_id""")
 assert e("select count(*),count(distinct cid),count(distinct wid) from ids").fetchone()==(230833,)*3
 expected=sorted(f.stem for f in (root/'raw').glob('*.done'));assert len(expected)==57
 def map_one(s):
  g=int(s[1]);src=p/(s+'_patterns.parquet');hit=p/(s+'_hits.parquet')
  if g==4:
   ext=f"select h.cid,h.mask,h.pid as pool_pid,kind from '{hit}' h join '{src}' p using(pid)"
   cond='kind in(4,8,9)'
  else:
   ext=f"select cid,mask,pid as pool_pid,{g}::int kind from '{hit}'"
   cond=f'kind={g}'
  # A representative is an actual embedding. In a fixed dictionary a (kind,cid,mask) triple identifies exactly one key.
  e(f"""create or replace temp table lk as with a as (select pid,kind,cid,mask from 's2/union/patterns.parquet' join ids on rep=wid where {cond}),
  h as (select * from ({ext}) semi join ids using(cid))
  select a.pid::int pid,h.pool_pid::int pool_pid,h.kind::tinyint kind from h join a using(kind,cid,mask)""")
  n,m,l=e("select count(*),count(distinct pid),count(distinct pool_pid) from lk").fetchone()
  assert n==m==l
  dump(c,"from lk order by pool_pid",out/(s+'.parquet'))
  put(out/(s+'.json'),dict(utc=now(),n=n,shard=s,sha=digest(out/(s+'.parquet'))))
  print(now(),s,n,flush=True)
 while True:
  miss=[s for s in expected if not (out/(s+'.json')).exists()]
  if not miss:break
  ready=[s for s in miss if (p/(s+'.json')).exists()]
  if not ready:
   assert load('state/enum_pool.json')['status'] in ('running','completed')
   time.sleep(40);continue
  for s in ready:map_one(s)
  put('state/progress_link.json',dict(utc=now(),done=len(list(out.glob('k*.json'))),expected=57))
 x=e(f"select count(*),count(distinct pid),min(pid),max(pid) from '{out}/k*.parquet'").fetchone()
 assert x==(frozen['n_patterns'],)*2+(1,frozen['n_patterns']),x
 dump(c,f"select kind,count(*) n from '{out}/k*.parquet' group by 1 order by 1",out/'summary.tsv')
 put(out/'DONE.json',dict(utc=now(),n=x,method='same representative center + ORF bitmask + kind, unique in both directions'))
if __name__=='__main__':main()
