from common import *
from post import waitstage
d=Path('s3/resampling');dest=d/'change';dest.mkdir(exist_ok=True)
c=db(5,12);e=c.execute
c.execute("set threads=5")
parts=sorted(load(d/'results/DONE.json')['files'])
e("create view cl as from read_csv('s3/resampling/classes.tsv',header=true,delim='\t')")
def calculate(s):
 a=d/'audit'/(s+'_results.parquet')
 q=d/'stability'/(s+'.parquet')
 keys=d/'support'/(s+'_map.parquet')
 prof=d/'support'/(s+'_profiles.parquet')
 x=dest/(s+'_added.parquet')
 # All class/anonymous keys observed in >=2 different MAG combined regardless of role. Some only recur outside the primary design.
 if not x.exists():
  dump(c,f"""select m.pid as pool_pid,m.cls,m.eid,m.any_excl,m.only_excl from '{keys}' m anti join '{a}' a on m.pid=a.pool_pid and m.cls=a.cls""",x)
 ee=[(0,0,k)for k in [1,3,5,10,20]]+[(0,j,5)for j in range(1,18)]+[(p,0,k)for p in (1,2,3) for k in [1,3,5,10,20]]
 # Count genuinely new and disappearing events. Multiply equivalent sets by their actual number of hypotheses.
 e(f"""create or replace table z as with counts as (select eid,cls,count(*) n_added from '{x}' group by 1,2),
 old as (select eid,cls,count(*) n_orig,countif(delta_pp>1e-11)npos,countif(delta_pp< -1e-11)nneg,countif(pos_b=0) initial_zero,countif(bh<=.05 and kind in(3,4))fixed_bh from '{a}' group by 1,2)
 select p.eid,cls,p.target_all,p.pos_t,p.pos_b,coalesce(n_added,0)::bigint n_added,coalesce(n_orig,0)::bigint n_orig,coalesce(npos,0)::bigint npos,coalesce(nneg,0)::bigint nneg,coalesce(initial_zero,0)::bigint initial_zero,coalesce(fixed_bh,0)::bigint fixed_bh
 from '{prof}' p left join old using(eid,cls) left join counts using(eid,cls)""")
 qa=e(f"""select count(*),sum(n_added),sum(n_orig),countif(n_added+n_orig=0),countif(n_orig>0 and n_added>0),(select count(*) from '{keys}'),(select count(*) from '{a}') from z""").fetchone()
 assert qa[0]==load(d/'results/DONE.json')['files'][s][0] and qa[1]+qa[2]==qa[5] and qa[2]==qa[6] and not qa[3],qa
 cols=['n_added','n_orig','npos','nneg','initial_zero','fixed_bh']
 e("create or replace table zx as select eid,cls,"+','.join(cols)+" from z")
 records=[]
 for p,j,k in ee:
  v=f'p{p}_a{j}_k{k}_'
  reps=f", sum(if({v}repeated>0,n_added,0)) new_repeated_any,sum(if({v}repeated=30,n_added,0)) new_repeated_all,sum(if({v}repeated<30,n_orig,0)) old_repeated_lost_any" if p==0 and j==0 else ",NULL::bigint new_repeated_any,NULL::bigint new_repeated_all,NULL::bigint old_repeated_lost_any"
  records.extend(dicts(e(f"""select '{s}' as shard,cls,{p}as panel,{j} as arm_id,{k} as k,sum(n_orig) as original_keys,sum(n_added) as extra_keys,
    sum(if({v}observed>0,n_added,0)) new_visible_any,sum(if({v}observed=30,n_added,0)) new_visible_all,
    sum(if({v}observed=0 and {v}valid>0,n_orig,0)) lost_all,sum(if({v}observed<{v}valid,n_orig,0)) lost_any,
    sum(if({v}positive=30,n_orig,0)) positive_all,sum(if({v}positive=30,fixed_bh,0)) pos_all_fixed_bh,
    sum(if({v}negative>0,npos,0)+if({v}positive>0,nneg,0)) sign_flip_any,
    sum(if({v}median_pp< -1e-11,npos,0)+if({v}median_pp>1e-11,nneg,0)) sign_flip_median,
    sum(if({v}zero_background<{v}valid,initial_zero,0)) zero_now_observed,
    sum(if({v}valid<30,n_orig,0)) not_30_valid{reps}
    from zx join '{q}' using(eid) group by 2""")))
 write(dest/(s+'.tsv'),records)
 put(dest/(s+'.json'),dict(utc=now(),shard=s,qa=qa,rows=len(records)))
 print(now(),s,qa,flush=True)
def finish():
 rows=[load(dest/(s+'.json'))for s in parts]
 n=[sum(r['qa'][i]for r in rows)for i in range(7)]
 assert n[2]==8257759 and n[5]==196433768,n
 files=[str(dest/(s+'.tsv'))for s in parts]
 e(f"""create view u as from read_csv({files},header=true,delim='\t',nullstr='',union_by_name=true)""")
 names=[r[0] for r in e('describe u').fetchall()][5:]
 cols=','.join(f'sum("{z}"::bigint) as "{z}"'for z in names)
 for group in ('stratum',''):
  dump(c,"select "+ (group+','if group else '')+f"panel,arm_id,k,{cols} from u join cl using(cls) group by all order by panel,arm_id,k"+(',stratum'if group else ''),dest/('summary_'+(group or 'all')+'.tsv'))
 put(dest/'DONE.json',dict(utc=now(),shards=len(rows),counts=n,extras='Pool keys not in primary joint two-MAG testing universe. Some never sampled. All counts use distinct key,class with precomputed full role sets. Within each split read *_added.parquet joined to support and stability by eid. Raw control assignments and response cells remain the final source.'))
if __name__=='__main__':
 while True:
  todo=[s for s in parts if not (dest/(s+'.json')).exists()]
  if not todo:break
  ready=[s for s in todo if (d/'stability'/(s+'.parquet')).exists() and (d/'audit'/(s+'.json')).exists()]
  if not ready:
   assert all(load('state/'+n+'.json')['status']!='failed'for n in ['stability','pool_audit'])
   time.sleep(45);continue
  for s in ready:calculate(s)
 finish()
