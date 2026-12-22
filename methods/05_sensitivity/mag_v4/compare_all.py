from common import *
from itertools import chain
root=Path('s3/differences');root.mkdir(exist_ok=True)
c=db(6,17);e=c.execute
fams=['fixed','single','single_pos','order','cooccurrence','flexible']
dsets={'v31':'v31/primary','combined':'union/primary','both':'bilateral/primary','high':'union/quality90'}
for tag,d in dsets.items():
 base='s3/'+d+'/class'
 files=[base+'/'+f+'.parquet' for f in fams]
 e(f"create view {tag}_stat as select pid,stratum,kind,pos_t,pos_b,info,n_t,n_b,delta_pp,bh,by_q from read_parquet({files})")
 if tag=='high':continue
 out=root/(tag+'.parquet')
 if not out.exists():
  code=d.split('/')[0]
  e(f"create or replace temp table m as select * from '{base}/membership.parquet'")
  assert e("select count(distinct(stratum,target,center_query_id)),count(*) from m").fetchone()==(116736,116736)
  e(f"create or replace temp table q as select pid,stratum,kind from {tag}_stat")
  dump(c,f"""select q.kind,q.stratum,h.pid,m.target,m.center_query_id,h.mask,m.t from 's2/{code}/hits.parquet' h join m using(wid) join q using(pid,stratum)""",out)
  print(now(),tag,flush=True)
 e(f"create view {tag}_ev as select * from '{out}'")
 qa=root/(tag+'_qa.json')
 if not qa.exists():
  n=e(f"""with a as (select distinct pid,stratum,target,center_query_id,t from {tag}_ev),b as (select pid,stratum,sum(t) pt,sum(1-t) pb from a group by 1,2) select count(*),countif(pt<>pos_t or pb<>pos_b or pt is null or pos_b is null) from b full join {tag}_stat using(pid,stratum)""").fetchone()
  assert n[1]==0,n
  put(qa,dict(utc=now(),counts=n))
for x,y in [('v31','combined'),('combined','both'),('combined','high')]:
 pred='(kind,stratum,target,center_query_id,mask,t)'
 tag=x+'_to_'+y
 pairs=root/(tag+'_links.parquet')
 if not pairs.exists():
  if y=='high':
   q=f"select x.pid a,y.pid b,kind,stratum,NULL::bigint shared_t,NULL::bigint shared_b from {x}_stat x full join {y}_stat y using(pid,kind,stratum)"
  else:
   q=f"""select x.pid a,y.pid b,kind,stratum,countif(t=1) shared_t,countif(t=0) shared_b from {x}_ev x full join {y}_ev y using{pred} group by 1,2,3,4"""
  dump(c,q,pairs)
  print(now(),tag,flush=True)
 out=root/(tag+'.parquet')
 if not out.exists():
  q=f"""with p as (select *,count(b)over(partition by stratum,a) new_n,count(a)over(partition by stratum,b) old_n,
  bool_or(b is null)over(partition by stratum,a) lost_part,bool_or(a is null)over(partition by stratum,b) gained_part from '{pairs}'),
  t as (select p.*,x.n_t nt1,x.n_b nb1,x.pos_t t1,x.pos_b bg1,x.delta_pp d1,x.bh bh1,x.by_q by1,y.n_t nt2,y.n_b nb2,y.pos_t t2,y.pos_b bg2,y.delta_pp d2,y.bh bh2,y.by_q by2
  from p left join {x}_stat x on a=x.pid and x.stratum=p.stratum left join {y}_stat y on b=y.pid and y.stratum=p.stratum)
  select *,case when a is null then 'added_to_tested' when b is null then 'left_tested' when new_n>1 and old_n>1 then 'complex' when new_n>1 then 'split' when old_n>1 then 'merge' when lost_part or gained_part then 'partial' else 'one_one' end as relation,
  d2-d1 diff_pp,(d2*d1 < -1e-14) reversed from t"""
  dump(c,q,out)
 dump(c,f"""select kind,relation,count(*) links,count(distinct(stratum,a))filter(where a is not null) old_tests,count(distinct(stratum,b))filter(where b is not null) new_tests,countif(reversed) reversed,countif(bh1<=.05 and bh2<=.05)both_bh05,countif(bh1<=.05 and (bh2 is null or bh2>.05)) lost_bh,countif(bh2<=.05 and (bh1 is null or bh1>.05)) new_bh from '{out}' group by 1,2 order by 1,2""",root/(tag+'.tsv'))
 num=e(f"select count(distinct(stratum,a))filter(where a is not null),count(distinct(stratum,b))filter(where b is not null) from '{out}'").fetchone()
 n=e(f"select (select count(*) from {x}_stat),(select count(*) from {y}_stat)").fetchone()
 assert num==n,(num,n)
 print(now(),tag,num,flush=True)
put(root/'DONE.json',dict(utc=now(),datasets=dsets,families=fams,relation='Matching embeddings among tested rows only; a/b original/revised pid. Embedding counts include repeats. Absent only means outside other tested frame. Quality90 joins on pid and stratum directly.'))
