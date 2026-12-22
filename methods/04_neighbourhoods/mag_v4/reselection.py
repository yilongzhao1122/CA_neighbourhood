from common import *
root=Path('s3/union/reselect');root.mkdir(exist_ok=True)
c=db(5,15);e=c.execute
e("create table b as from 's3/union/blocks/base.parquet'")
e("""create table pick as select i::int rep,stratum,mag_key,target,retained_m,copies from (select *,count(*)over(partition by stratum,mag_key)copies from b)
cross join range(1,31) u(i) qualify row_number()over(partition by i,stratum,mag_key order by sha256('v4|copy|'||i||'|'||target))=1""")
n=e("select count(*),countif(copies>1),count(distinct target) from pick").fetchone();assert n[0]==30*21528
dump(c,"from pick",root/'choices.parquet')
e("create table sizes as select stratum,rep,count(*)nt,sum(retained_m)nb from pick group by all")
e("""create table r as select pid,stratum,target,y,kept_b,dp from 's3/union/blocks/events.parquet'
semi join 's3/union/blocks/full_vs_primary.parquet' using (pid,stratum) where y+kept_b>0""")
# Compact per-pattern rows, including zero control and absent draws.
for st, in e('select distinct stratum from sizes order by stratum').fetchall():
 out=root/(st+'.parquet')
 if out.exists():continue
 q=f"""with sel as (select pid,rep,count(*) hit,sum(y)::int yt,sum(kept_b)::int yb,sum(dp) ds,sum(dp*dp) ss,countif(y+kept_b<=retained_m) info
 from (select * from r where stratum='{st}') join pick using(target,stratum) group by 1,2),
 a as (select pid,stratum,primary_pp,rep,nt,nb from 's3/union/blocks/full_vs_primary.parquet' join sizes using(stratum) where stratum='{st}'),
 v as (select a.*,coalesce(hit,0)hit,coalesce(info,0) info,coalesce(yt,0) pos_t,coalesce(yb,0) pos_b,100*coalesce(ds,0)/nt delta_pp,100*sqrt(greatest(0,ss-ds*ds/nt)/(nt*(nt-1))) se_pp from a left join sel using(pid,rep))
 select *,delta_pp-1.959964*se_pp lower_pp,delta_pp+1.959964*se_pp upper_pp from v"""
 dump(c,q,out);print(now(),st,flush=True)
files=[str(f)for f in root.glob('*.parquet') if f.name not in ('choices.parquet','by_key.parquet')]
assert len(files)==9
dump(c,f"""select pid,stratum,count(*) n_draws,any_value(primary_pp)primary_pp,min(delta_pp)lo_pp,median(delta_pp)median_pp,max(delta_pp)hi_pp,countif(hit>=2)repeated_both,countif(pos_t>=2)repeated_target,countif(pos_b=0) zero_b,countif(delta_pp*primary_pp< -1e-14) reverse_n,countif(delta_pp>1e-13)positive from read_parquet({files})group by 1,2""",root/'by_key.parquet')
qa=e(f"""select count(*),min(n_draws),countif(abs(y.primary_pp-x.delta_pp)>1e-9),countif(reverse_n>0),countif(positive=30),countif(x.bh<=.05 and positive=30) from '{root}/by_key.parquet' y join 's3/union/primary/class/fixed.parquet' x using(pid,stratum)""").fetchone()
assert qa[:3]==(544136,30,0),qa
put(root/'DONE.json',dict(utc=now(),choices=n,primary_fixed_draws_mismatch_reverse_alwayspos_alwaysposBH=qa,seed='SHA-256(v4|copy|rep|target),1..30',universe='all fixed repeated in different MAG across whole >=70/5 paired, original membership of nonoverlapping controls retained.'))
print(qa)
