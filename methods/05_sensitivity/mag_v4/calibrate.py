from catalog import *
from probability import likelihood
from itertools import combinations
out=Path('s3/calibration');out.mkdir(exist_ok=True,parents=True)
def groups(c):
 e=c.execute
 e("create view m as from 's1/data/p*/centers.parquet'")
 e('''create table p as select p.round,p.pseudo_id,p.donor_CA,a.mag_key,a.CA_class stratum,p.control_id,b.contig,b.ord0
 from 's1/data/p*/pseudo.parquet' p join 's1/anchors.parquet' a on a.query_id=p.donor_CA
 join m b on b.query_id=p.control_id where a.main70_5''')
 q=e('''select count(*),countif(b.mag_key<>x.mag_key or b.strand<>x.strand or (b.contig=x.contig and abs(b.ord0-x.ord0)<=20)
 or b.excluded_nearest<=20 or x.excluded_nearest<=20 or 5*abs(x.aa_len-b.aa_len)>x.aa_len or 5*abs(x.edge_bp-b.edge_bp)>x.edge_bp
 or least(x.visible_left,x.visible_right,b.visible_left,b.visible_right)<10)
 from p join m b on b.query_id=p.control_id join m x on x.query_id=p.pseudo_id''').fetchone()
 assert q[1]==0,q
 g=collections.defaultdict(list)
 for a in e('from p order by 1,2,6').fetchall():g[a[:5]].append(a[5:])
 def choose(z,ctl):
  assert len(ctl)==5
  for k in range(5,0,-1):
   v=[tuple(x[0] for x in t)for t in combinations(ctl,k) if all(x[1]!=y[1] or abs(x[2]-y[2])>20 for x,y in combinations(t,2))]
   if v:return min(v,key=lambda a:H('CAv4.1|pseudo|'+z+'|'+','.join(a)))
 def rows():
  for (i,z,r,mag,cl),v in g.items():
   keep=choose(z,v)
   for x in [z]+[y[0] for y in v]:
    yield dict(rep=i,target=z,donor=r,mag_key=mag,stratum=cl,center_query_id=x,t=int(x==z),m=len(keep),included=int(x==z or x in keep))
 write(out/'pseudo.tsv',rows())
 e("create table w as from read_csv('s3/calibration/pseudo.tsv',delim='\t',header=true) where included=1")
 assert e('select count(distinct rep),count(distinct mag_key),sum(t),count(*),count(distinct center_query_id) from w').fetchone()==(100,len(g),len(g),e('select count(*) from w').fetchone()[0],e('select count(*) from w').fetchone()[0])
 features=['aa_len','edge_bp','local_gc','genes_per_kb','local_mean_AA']
 q=','.join(f"avg(b.{k}-x.{k}) delta_{k},avg(abs(b.{k}-x.{k})) mad_{k}" for k in features)
 dump(c,f"""select rep,stratum,sum(t) n_targets,sum(1-t) controls,countif(t=1 and w.m<5) trimmed,countif(t=0 and b.contig=x.contig) same_contig,{q}
 from w join m b on b.query_id=w.center_query_id join m x on x.query_id=w.target group by all order by 1,2""".replace("avg(b.","avg(b.").replace(") delta_",")filter(where t=0) delta_").replace(") mad_",")filter(where t=0) mad_"),out/'pseudo_balance.tsv')
 dump(c,"from w",out/'ordinary.parquet')
 dump(c,"""with z as (select *,1+(sha256('labelblock|'||mag_key)[1:8]::varchar is null)::int helper from 's3/v31/primary/class/membership.parquet')
 select (1+('0x'||left(sha256('labelblock|'||mag_key),8))::ubigint%100)::int rep,target,mag_key,stratum,center_query_id,t,m
 from z""",out/'real.parquet')
 put(out/'groups.OK',dict(utc=now(),groups=len(g),paired=5*len(g),errors=0,pseudo_windows=e("select count(*) from w").fetchone()[0]))
def panel(c):
 e=c.execute;d=Path('s2/ordinary');d.mkdir(exist_ok=True)
 if not (d/'input.OK').exists():
  e("""create table keys0 as select row_number()over(order by sha256('pseudo_anonymous|'||center_query_id))::int wid,center_query_id,cid
   from 's3/calibration/ordinary.parquet' w join 's2/union/centers.parquet' z on w.center_query_id=z.query_id""")
  e("create table z as select wid,relative_ORF,token from 's2/union/by_part/*.parquet' join keys0 using(cid)")
  assert e('select count(*) from z').fetchone()[0]==load(out/'groups.OK')['pseudo_windows']*20
  dump(c,'from keys0',d/'key.parquet');write_matrix(c,d,'keys0','z')
  if not (d/'dict.parquet').exists():(d/'dict.parquet').symlink_to('../union/dict.parquet')
  put(d/'input.OK',dict(utc=now(),n=e('select count(*) from keys0').fetchone()[0]))
 if not (d/'FREEZE.json').exists():execute(d,c)
def test(c,label):
 e=c.execute;d=Path('s2')/('union' if label=='real' else label)
 assert (d/'FREEZE.json').exists()
 e(f"""create or replace table ww as select rep,stratum,w.target,w.mag_key,w.center_query_id,w.t,w.m,k.wid,
 (row_number()over(partition by stratum,w.target order by sha256('label|'||rep||'|'||target||'|'||k.center_query_id))=1)::int shuffled
 from '{out}/{label}.parquet' w join '{d}/key.parquet' k using(center_query_id)""")
 assert not e("select rep,stratum,mag_key from ww group by 1,2,3 having sum(t)<>1 or sum(shuffled)<>1 or count(*)<>max(m)+1").fetchall()
 dump(c,"from ww",out/(label+'_chosen.parquet'))
 # Filter by a symmetric event in at least two different matched MAGs.
 parts=out/(label+'_partial');parts.mkdir(exist_ok=True)
 for i in range(1,load(d/'FREEZE.json')['n_patterns']+1,2500000):
  path=parts/f'part{i}.parquet'
  if path.exists():continue
  dump(c,f"""with u as (select distinct h.pid,rep,stratum,target,w.wid,m,t,shuffled from '{d}/hits.parquet' h join ww w using(wid) where pid between {i} and {i+2499999}),
 v as (select pid,rep,stratum,target,count(*) k,any_value(m) m,sum(t) y,sum(shuffled) sy from u group by 1,2,3,4)
 select pid,rep,stratum,count(*) mags,coalesce(sum(y)filter(where k<=m),0) obs,coalesce(sum(sy)filter(where k<=m),0) sobs,
 sum(y) pos,sum(sy) shifted,coalesce(array_to_string(list_sort(list(100*m+k)filter(where k<=m)),','),'') hist
 from v group by 1,2,3 having count(*)>=2""",path)
 e(f"create or replace view agg0 as from '{parts}/part*.parquet'")
 def calc():
  for h,o in e("select hist,obs from agg0 union select hist,sobs from agg0").fetchall():
   lp,p,*_=likelihood(int(o),tuple(map(int,h.split(','))) if h else ())
   yield dict(hist='x'+h,obs=o,p=p,logp=lp)
 tbl=out/(label+'_distribution.tsv')
 if not tbl.exists():write(tbl,calc())
 e(f"create or replace table lh as select * replace(substr(hist,2) as hist) from read_csv('{tbl}',delim='\t',header=true,types={{'hist':'VARCHAR'}})")
 dump(c,f"""with z as (select *,unnest([obs,sobs]) observed,unnest(['original','relabel']) as method from agg0),
 u as (select pid,z.rep,stratum,method,kind,mags,pos,shifted,p,logp,
 case when kind=1 then 'single' when kind=2 then 'single_pos' when kind in (3,4) then 'fixed' when kind=5 then 'cooccurrence' when kind=6 then 'order' else 'flexible' end fam
 from z join '{d}/patterns.parquet' using(pid) join lh on z.hist=lh.hist and z.observed=lh.obs),
 r as (select *,count(*)over(partition by method,rep,fam) n_tests,row_number()over(partition by method,rep,fam order by p,pid,stratum) rr from u)
 select * exclude(rr),least(1,min(p*n_tests/rr)over(partition by method,rep,fam order by rr desc rows unbounded preceding)) bh
 from r""",out/(label+'_stats.parquet'))
 assert e(f"select count(*) from '{out}/{label}_stats.parquet'").fetchone()[0]==2*e("select count(*) from agg0").fetchone()[0]
 dump(c,f"""with roll as (select rep,fam,method,count(*) n,countif(p<=.05) p05,countif(p<=.01) p01,countif(bh<=.05) bh05,countif(bh<=.01) bh01,min(logp) minlog from '{out}/{label}_stats.parquet' group by all)
 select rep,fam,method,coalesce(n,0) n,coalesce(p05,0) p05,coalesce(p01,0) p01,coalesce(bh05,0) bh05,coalesce(bh01,0) bh01,minlog
 from range(1,101) b(rep) cross join unnest(['fixed','single','single_pos','flexible','order','cooccurrence'])f(fam) cross join unnest(['original','relabel']) k(method) left join roll using(rep,fam,method) order by 1,2,3""",out/(label+'_counts.tsv'))
 put(out/(label+'.OK'),dict(utc=now(),sha=digest(out/(label+'_stats.parquet')),n=e("select count(*) from agg0").fetchone()[0]))
if __name__=='__main__':
 if not (out/'groups.OK').exists():groups(db(4,7))
 if 'prepare' not in sys.argv:
  if not (out/'ordinary.OK').exists():panel(db(6,13));test(db(8,24),'ordinary')
  if not (out/'real.OK').exists():test(db(8,24),'real')
