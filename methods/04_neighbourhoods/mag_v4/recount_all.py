"""Independent role construction and raw reconstruction of class-level matched histograms."""
from common import *
d=Path('s6/checks');d.mkdir(exist_ok=True)
c=db(6,17);e=c.execute
e("""create table groups0 as select row_number()over(order by stratum,mag_key)::integer gid, target,mag_key,stratum,
 retained_m::integer m,string_split(retained_controls,',') as ids from 's1/design70.parquet' where one_per_class_mag=1""")
e("""create table wt as with w as (select gid,target,mag_key,stratum,m,unnest(list_append(ids,target))centre from groups0)
 select w.*,wid,if(target=centre,1,0)y from w join 's2/union/key.parquet'k on w.centre=k.center_query_id""")
m=e("""select count(*),count(distinct (stratum,mag_key)),sum(y),sum(1-y),countif(split_part(centre,'_',1)<>mag_key) from wt""").fetchone()
assert m==(116736,21528,21528,95208,0),m
assert e("select count(*) from (select gid from wt group by 1 having count(distinct centre)<>max(m)+1 or max(m)<>min(m) or sum(y)<>1)").fetchone()[0]==0
e("""create table ref as select target,mag_key,stratum,m,center_query_id centre,wid,t y from 's3/union/primary/class/membership.parquet'""")
e("""create table derived as select *exclude(gid) from wt""")
for a,b in [('ref','derived'),('derived','ref')]:assert not e(f"select count(*) from (from {a} except all from {b})").fetchone()[0]
e("""create table totals as select stratum,count(*) nt,sum(m)nb from groups0 group by 1""")
bounds=e("select kind,min(pid),max(pid),count(*) from 's2/union/patterns.parquet'group by 1 order by 1").fetchall()
families=['','single','single_pos','fixed','fixed','cooccurrence','order','flexible','flexible','flexible']
tail=[v for v in bounds if v[0] in (4,8,9)]
bounds=[v for v in bounds if v not in tail]+[(489,min(t[1] for t in tail),max(t[2] for t in tail),sum(t[3]for t in tail))]
completed=[];printed=set()
for k,lo,hi,n in bounds:
 assert hi-lo+1==n
 for l in range(lo,hi+1,1650000):
  u=min(hi,l+1649999);out=d/('recount_%09d.json'%l)
  if out.exists() and not load(out)['different']:completed.append(load(out));continue
  q=f"""create or replace table hit as
  select z.pid,w.gid, max(w.y) as y, count(distinct w.wid)::integer as k
  from 's2/union/hits.parquet' z join wt w using(wid) where z.pid between {l} and {u} group by 1,2"""
  e(q)
  e("""create or replace table actual as select pid,stratum,count(*) as n,sum(y) as pt,sum(k-y) as pb,
  sum(y-(k-y)/m) as dif, countif(k<=m) as ni, sum(if(k<=m,y,0)) as successes,
  coalesce(string_agg((100*m+k)::varchar,',' order by m,k) filter(where k<=m),'') as freq
  from hit join groups0 using(gid) group by 1,2 having count(*)>=2""")
  paths=[f"s3/union/primary/class/{j}.parquet" for j in (["fixed","flexible"] if k==489 else [families[k]])]
  e(f"""create or replace table expected as select pid,stratum,mags,pos_t,pos_b,delta_pp,info,obs,hist,n_t,n_b
  from read_parquet({paths}) where pid between {l} and {u}""")
  e("""create or replace table part as select pid,stratum, a.n, a.pt,a.pb,a.ni,a.successes,a.freq,b.*exclude(pid,stratum),
  abs(a.dif*100/t.nt-b.delta_pp)err,t.nt,t.nb from actual a full join expected b using(pid,stratum) left join totals t using(stratum)""")
  cond="""n is distinct from mags or pt is distinct from pos_t or pb is distinct from pos_b or ni is distinct from info or successes is distinct from obs or freq is distinct from hist or nt is distinct from n_t or nb is distinct from n_b or err is null or err>1.e-9"""
  p=dicts(e(f"""select {l} as lo,{u} as hi,{k} as kind,count(*)tested,countif({cond})different,max(err)max_abs_pp,min(err)min_abs_pp,sum(pt)total_t,sum(pb)total_b from part"""))[0]
  put(out,p)
  if p['different']:dump(c,f"from part where {cond}",out.with_suffix('.parquet'));raise RuntimeError(p)
  completed.append(p);print(now(),p,flush=True)
assert sum(x['tested']for x in completed)==8257759
write(d/'recount.tsv',completed)
put(d/'RECOUNT.json',dict(utc=now(),roles=m,rows=sum(x['tested']for x in completed),partitions=len(completed),different=sum(x['different']for x in completed),max_pp=max(x['max_abs_pp']or 0 for x in completed),inputs=['s1/design70.parquet','s2/union/key.parquet','s2/union/hits.parquet','s2/union/patterns.parquet'],unit='1 per distinct wid within group. Compared row existence, pooled MAG support, target and background counts, denominators, matched group histogram, information and observed target successes; absolute difference in percentage points tolerance 1e-9.'))
