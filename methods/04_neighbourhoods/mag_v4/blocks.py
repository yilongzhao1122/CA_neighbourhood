from common import *
import numpy as np, pandas as pd
from scipy.sparse import csr_matrix
out=Path('s3/union/blocks');out.mkdir(parents=True,exist_ok=True)
def prepare(c):
 e=c.execute
 e("""create table base as select target,code as stratum,retained_controls,retained_m,one_per_class_mag,aa_sha256,mag_key,study_id,genus,phylum,species_cluster,source_catalogue,GUNC_status,GUNC_evaluable,GUNC_sensitivity_flag,contamination,completeness,CA_subgroup
 from read_csv('replay/design70.tsv.gz',header=true,delim='\t') z join 's1/anchors.parquet' a on z.target=a.query_id""")
 e("""create table w as select b.*,i.wid,i.is_anchor::int t,i.center_query_id,if(i.is_anchor or list_contains(string_split(b.retained_controls,','),i.center_query_id),1,0) keep
 from base b join 's2/union/index.parquet' i on i.query_id=b.target""")
 assert e("select count(*),sum(t),count(distinct mag_key),countif(keep and one_per_class_mag) from w").fetchone()==(142956,23826,19223,116736)
 dump(c,"from w",out/'full_membership.parquet')
 # No target or control label used in creating signatures. Keep all repeated fixed multi-partner hypotheses in pooled observations.
 e("create table part as select pid,kind from 's2/union/patterns.parquet' where kind in (3,4)")
 e("""create table z as select pid,target,sum(t)::int y,sum(1-t)::int b,sum((1-t)*keep)::int kept_b
 from 's2/union/hits.parquet' h semi join part p using(pid) join w using(wid) group by 1,2""")
 e("""create table support as select z.*,b.stratum,b.mag_key,y-z.b/5.0 da,y-kept_b/b.retained_m dp,one_per_class_mag as selected,retained_m from z join base b using(target)""")
 # Only one embedding exists for a fixed position. Check m and duplicated center aliases.
 assert not e("select * from support where y>1 or b>5 or kept_b>retained_m limit 1").fetchall()
 dump(c,"from support",out/'events.parquet')
 dump(c,"from base",out/'base.parquet')
 put(out/'INPUT.json',dict(utc=now(),events=e('select count(*) from support').fetchone()[0],version=digest('s2/union/FREEZE.json')))
def allcenters(c):
 e=c.execute
 e("""create table sizes as select stratum,mag_key,count(*) nc from base group by 1,2""")
 e("""create table tot as select stratum,count(*) n_mag,sum(nc) n_locus,sum(nc*nc) ss from sizes group by 1""")
 e("""create table mag as select pid,stratum,mag_key,any_value(nc) n,sum(da) ds,sum(y) positive_t,sum(b) positive_b,
 sum(dp) trimmed,any_value(dp)filter(where selected) chosen from support join sizes using(stratum,mag_key) group by 1,2,3""")
 dump(c,"from mag",out/'mag_events.parquet')
 dump(c,"""with s as (select pid,stratum,count(*) obs_mag,sum(positive_t) pos_t,sum(positive_b) pos_b,sum(ds) ds,sum(ds*ds) d2,sum(ds*n) dn,sum(ds/n) dm,sum((ds/n)*(ds/n)) d2m,
 sum(trimmed) cutall,coalesce(sum(chosen),0) fixed from mag group by 1,2 having count(*)>=2)
 select pid,stratum,obs_mag,n_locus,n_mag,pos_t,pos_b,100*ds/n_locus weighted_pp,100*dm/n_mag equal_mag_pp,100*cutall/n_locus trimmed_pp,100*fixed/n_mag primary_pp,
 100*sqrt(greatest(0,(d2-2*ds/n_locus*dn+pow(ds/n_locus,2)*ss))*n_mag/(n_mag-1))/n_locus cluster_se_weighted,
 100*sqrt(greatest(0,d2m-dm*dm/n_mag)/(n_mag*(n_mag-1))) cluster_se_equal
 from s join tot using(stratum)""",out/'full_vs_primary.parquet')
 e("create or replace table fixed as from 's3/union/primary/class/fixed.parquet'")
 qa=e(f"""select count(*),max(abs(f.delta_pp-u.primary_pp)),countif(u.pid is null) from fixed f left join '{out}/full_vs_primary.parquet' u using(pid,stratum)""").fetchone()
 assert qa[1]<1e-9 and qa[2]==0,qa
 put(out/'ALL.json',dict(utc=now(),primary_comparison=qa,groups=23826,control_records=119130,MAG=19223))
def strata(c):
 e=c.execute
 e("""create or replace table prim as select s.pid,s.stratum,s.mag_key,s.target,s.y,s.kept_b,s.dp,b.study_id,b.genus,b.phylum,b.species_cluster,b.aa_sha256
 from support s join 's3/union/primary/class/fixed.parquet' f using(pid,stratum) join base b using(stratum,mag_key,target) where selected=1""")
 dump(c,'from prim',out/'primary_events.parquet')
 e("""create or replace table sub as select stratum,mag_key,target,a.* from base
 cross join lateral (values ('all',true),('measured_GUNC',GUNC_evaluable=1 and GUNC_sensitivity_flag is not null),
 ('unflagged_measured',GUNC_sensitivity_flag=0 and GUNC_evaluable=1),('no_flag_all',not coalesce(GUNC_sensitivity_flag=1,false)),
 ('complete90_same_reps',completeness>=90),('contamination_le2',contamination<=2),('known_project',study_id is not null),('known_genus',genus is not null)) a(subset,eligible)
 where one_per_class_mag=1 and eligible""")
 dump(c,"""with d as (select stratum,subset,count(*) n from sub group by all),
 y as (select pid,stratum,subset,sum(dp) s,sum(dp*dp) ss,sum(y) tp,sum(kept_b) bp from prim join sub using(stratum,target,mag_key) group by 1,2,3)
 select f.pid,f.stratum,d.subset,d.n,coalesce(tp,0) tp,coalesce(bp,0) bp,100*coalesce(s,0)/d.n effect_pp,
 100*sqrt(greatest(0,coalesce(ss-s*s/d.n,0))/nullif(d.n*(d.n-1),0)) se_pp
 from (select pid,stratum from 's3/union/primary/class/fixed.parquet') f join d using(stratum) left join y using(pid,stratum,subset)""",out/'subset_effects.parquet')
 for col in ['study_id','genus','phylum','species_cluster','aa_sha256']:
  dest=out/col;dest.mkdir(exist_ok=True)
  if (dest/'sums.parquet').exists():continue
  e(f"""create or replace table d as select stratum,{col} unit,count(*)::int n,sum(retained_m)::int n_control
   from base where one_per_class_mag and {col} is not null group by 1,2""")
  dump(c,'from d order by 1,2',dest/'den.parquet')
  e(f"""create or replace table byu as select pid,stratum,{col} unit,sum(dp) sd,sum(y) ty,sum(kept_b) by0
   from prim where {col} is not null group by 1,2,3""")
  dump(c,"""with z as (select *,sum(n)over(partition by stratum) total,sum(n*n)over(partition by stratum) sq,count(*)over(partition by stratum) ng from d),
  a as (select pid,stratum,sum(sd) s,sum(sd*sd) s2,sum(sd*n) sn,count(*) covered,countif(ty>0) with_t,max(ty) max_t,sum(ty) pos_t,sum(by0) pos_b from byu join d using(stratum,unit) group by 1,2)
  select pid,stratum,ng,total,s,pos_t,pos_b,covered,with_t,max_t/nullif(pos_t,0) share_largest,100*s/total effect_pp,
  100*sqrt(greatest(0,s2-2*s/total*sn+pow(s/total,2)*sq)*ng/nullif(ng-1,0))/total cluster_se
  from a join (select distinct stratum,ng,total,sq from z) using(stratum)""",dest/'sums.parquet')
  dump(c,f"""select b.*,n,n_control,100*(s-sd)/nullif(total-n,0) after_pp
   from byu b join d using(stratum,unit) join '{dest}/sums.parquet' using(pid,stratum)""",dest/'unit_effects.parquet')
 put(out/'STRATA.json',dict(utc=now(),note='lossless sparse; missing unit contribution for covered units is zero. For units without hits use 100*s/(total-n) from denominator. Entirely absent known-subset signatures have zero hits; unknown metadata not a group.'))
def bootstrap(c,col):
 e=c.execute;dest=out/col;res=dest/'bootstrap';res.mkdir(exist_ok=True)
 for (st,) in e(f"select distinct stratum from '{dest}/den.parquet' order by 1").fetchall():
  fn=res/(st+'.parquet')
  if fn.exists():continue
  size=e(f"select unit,n from '{dest}/den.parquet' where stratum=? order by 1",[st]).fetchall()
  levels={x[0]:i for i,x in enumerate(size)};n=len(levels)
  if n<2:continue
  rng=np.random.default_rng(int(H('20261215|block|'+col+'|'+st)[:16],16))
  counts=rng.multinomial(n,np.full(n,1/n),size=999).T
  den=np.array([x[1]for x in size])@counts
  U=e(f"select pid,unit,sd from '{dest}/unit_effects.parquet' where stratum=? and sd<>0 order by pid",[st]).fetchnumpy()
  if not len(U['pid']):continue
  pid,idx=np.unique(U['pid'],return_inverse=True)
  uv=np.fromiter((levels[s] for s in U['unit']),int)
  m=csr_matrix((U['sd'],(idx,uv)),shape=(len(pid),n));multipliers=counts/den
  subs=[]
  for a in range(0,len(pid),3500):
   raw=(m[a:a+3500]@multipliers)*100
   l,med,h=np.quantile(raw,[.025,.5,.975],axis=1)
   subs.append(pd.DataFrame(dict(pid=pid[a:a+3500],stratum=st,blocks=n,lo=l,median=med,hi=h,positive=np.mean(raw>1e-10,axis=1),negative=np.mean(raw< -1e-10,axis=1))))
  df=pd.concat(subs,ignore_index=True);c.register('jframe',df);dump(c,'from jframe',fn);c.unregister('jframe')
  print(now(),col,st,len(pid),n,flush=True)
 put(dest/'BOOT.json',dict(utc=now(),replicates=999,resampling='all MAG of each known block stay together; absent sparse scores have zero for all replicates; n_block<2 not identifiable',seed='SHA-256 20261215|block|col|stratum, first 16 hex'))
if __name__=='__main__':
 if not (out/'INPUT.json').exists():prepare(db(7,20))
 c=db(7,20);e=c.execute
 e(f"create view base as from '{out}/base.parquet'");e(f"create view support as from '{out}/events.parquet'")
 if not (out/'ALL.json').exists():allcenters(c)
 if not (out/'STRATA.json').exists():strata(c)
 for col in ['study_id','genus']:bootstrap(c,col)
 put(out/'DONE.json',dict(utc=now(),n=load(out/'ALL.json')))
