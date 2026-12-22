from common import *
import numpy as np,pandas as pd
d=Path('s3/resampling');p=d/'support';out=d/'audit';out.mkdir(exist_ok=True)
def rates(c,s,role,ng):
 dest=out/(s+'_exact.parquet')
 if dest.exists():return
 meta=np.memmap(p/(s+'.meta'),dtype='<u4',mode='r').reshape(-1,10)
 ids=np.memmap(p/(s+'.support'),dtype='<u4',mode='r')
 rows=[];off=0
 for lo in range(0,len(meta),100000):
  m=meta[lo:lo+100000];L=int(m[:,1].sum());r=ids[off:off+L];off+=L
  z=role[r];t=z[:,1]
  groups=np.repeat(np.arange(len(m),dtype='i4'),m[:,1].astype('i4'))
  keep=(z[:,8]==1)&((z[:,6]==1)|(r<25169))
  gr=groups[keep];target=t[keep];y=(r[keep]<25169).astype('i4')
  ix=np.flatnonzero(np.r_[True,(gr[:-1]!=gr[1:])|(target[:-1]!=target[1:])]) if len(gr) else np.array([],int)
  gid=gr[ix];nn=ng[target[ix]];xx=y[ix]
  count=np.diff(np.r_[ix,len(gr)])-xx
  assert np.all((count>=0)&(nn>=count)&(nn>0))
  prob=count/nn;diff=xx-prob
  agg=lambda arr:np.bincount(gid,arr,minlength=len(m))
  assert np.array_equal(agg(xx),m[:,4]) and np.array_equal(agg(count),m[:,6])
  tm=pd.DataFrame({'eid':np.arange(lo+1,lo+len(m)+1,dtype='u4'),'matched_mags':agg(np.ones(len(gid))).astype('i4'),'sum_rate':agg(prob),'sum_difference':agg(diff),'sum_sq':agg(diff**2)})
  for k in (1,3,5,10,20):
   n=np.minimum(nn,k)
   tm['mcvar'+str(k)]=agg(prob*(1-prob)*(nn-n)/((nn-1)*n))
  rows.append(tm)
 assert off==len(ids)
 frame=pd.concat(rows,ignore_index=True);c.register('tmp_rate',frame)
 dump(c,'from tmp_rate',dest);c.unregister('tmp_rate')
def main():
 c=db(5,14);e=c.execute
 e("create table cl as select * from read_csv('s3/resampling/classes.tsv',header=true,delim='\t')")
 e("create table denom as select cls,count(*) nt,sum(n0) nb from 's3/resampling/groups.parquet' where original group by 1")
 ng=e("select n0 from 's3/resampling/groups.parquet' order by tid").fetchnumpy()['n0'].astype('int64')
 role=np.fromfile(d/'roles.bin',dtype='<i4').reshape(-1,9)
 assert (ng[e("select tid from 's3/resampling/groups.parquet' where original").fetchnumpy()['tid']]>=5).all()
 link=Path('s2/pool/link')
 for name,kind in [('fixed','3,4'),('single','1'),('single_pos','2'),('flexible','7,8,9'),('cooccurrence','5'),('order','6')]:
  e(f"create view {name}_tests as select pid,stratum,pos_t,pos_b,info,delta_pp,bh,by_q,kind from 's3/union/primary/class/{name}.parquet'")
 e("create view tests as "+' union all '.join(f'from {name}_tests'for name in ['fixed','single','single_pos','flexible','cooccurrence','order']))
 expected=sorted(f.stem for f in Path('s2/pool/raw').glob('k*.done'));assert len(expected)==57
 while True:
  pending=[s for s in expected if not (out/(s+'.json')).exists()]
  if not pending:break
  ready=[s for s in pending if (p/(s+'.json')).exists() and (link/(s+'.json')).exists()]
  if not ready:
   assert all(load(f'state/{k}.json')['status'] in ('running','completed') for k in ['profile_full','pool_link'])
   time.sleep(45);continue
  # Main design conditioned on the original representative MAG, complete matching pool, and observed members.
  for s in ready:
   print(now(),'reading',s,flush=True)
   rates(c,s,role,ng)
   g=int(s[1]);names={1:['single'],2:['single_pos'],3:['fixed'],4:['fixed','flexible'],5:['cooccurrence'],6:['order'],7:['flexible']}
   choices=' union all '.join(f'from {v}_tests'for v in names[g])
   dest=out/(s+'_results.parquet')
   ss=','.join('100*sqrt(mcvar'+str(k)+')/nt sample_se'+str(k)+'_pp'for k in (1,3,5,10,20))
   dump(c,f"""with kt as (select t.*,l.pool_pid,cls from ({choices}) t join '{link}/{s}.parquet' l using(pid,kind) join cl using(stratum)),
   x as(select kt.*,eid,any_excl,only_excl from kt left join '{p}/{s}_map.parquet' m on kt.pool_pid=m.pid and kt.cls=m.cls)
   select x.*,nt,nb,matched_mags,q.pool_events,q.pool_mags,q.pos_t check_t,q.pos_b check_b,
    100*sum_rate/nt pool_group_rate_pct,100*sum_difference/nt pool_delta_pp,
    100*sqrt(greatest(0,sum_sq-sum_difference*sum_difference/nt)/(nt*(nt-1))) pool_se_pp,{ss},
    case when x.eid is null then 'unmapped' when x.info=0 then 'no_informative_pair' when x.pos_b>0 then 'observed'
     when q.pool_events>0 then 'sampled_zero'
     when x.only_excl=x.pos_t and x.pos_t>0 then 'all_observations_include_excluded_neighbor'
     else 'no_hit_in_eligible_pool' end as zero_state,
    x.any_excl>0 as exclusion_risk,
    (x.delta_pp>1e-11 and sum_difference< -1e-11 or x.delta_pp< -1e-11 and sum_difference>1e-11) as direction_reversed
    from x left join '{p}/{s}_profiles.parquet' q using(eid,cls) left join '{out}/{s}_exact.parquet' using(eid) join denom using(cls)""",dest)
   ck=e(f"""select count(*),count(distinct (pid,cls)),countif(eid is null or check_t<>pos_t or check_b<>pos_b or only_excl>pos_t or matched_mags<2),countif(pool_events<pos_b) from '{dest}'""").fetchone()
   assert ck[0]==ck[1] and ck[2:]==(0,0),ck
   put(out/(s+'.json'),dict(utc=now(),counts=ck,sha=digest(dest)))
   put('state/progress_audit.json',dict(utc=now(),matched=len(list(out.glob('k*.json'))),expected=57))
   print(now(),s,ck)
 e(f"create view results as from '{out}/k*_results.parquet'")
 count=e('select count(*) from results').fetchone()[0]
 assert count==e("select count(*) from tests").fetchone()[0]
 dump(c,"select stratum,kind,zero_state,count(*) n,countif(bh<=.05) bh05,countif(by_q<=.05) by05,countif(exclusion_risk) risk,countif(direction_reversed) reversed_sign from results group by all order by 1,2,3",out/'summary.tsv')
 put(out/'DONE.json',dict(utc=now(),n=count,model='Complete ordinary pool among original 21528 representative groups. Simple samples without replacement: per-group exact finite population variance, actual k capped by pool size. Identical seeds across k; not confidence intervals for independent biology. Exclusion on any matched partner is a warning; mixed families require separate evaluation.'))
if __name__=='__main__':main()
