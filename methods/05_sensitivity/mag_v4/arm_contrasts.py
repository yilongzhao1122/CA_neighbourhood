from common import *
d=Path('s3/resampling');dest=d/'fixed';dest.mkdir(exist_ok=True)
c=db(4,9);e=c.execute
e(f"create table f as from '{d}/zeros/tested.parquet'where kind in(3,4)")
aa=[(0,k)for k in [1,3,5,10,20]]+[(a,5)for a in range(1,18)]
for sj, in e('select distinct shard from f order by 1').fetchall():
 out=dest/(sj+'.parquet')
 if out.exists():continue
 prefix=[f'p0_a{a}_k{k}_' for a,k in aa]
 cols=','.join([b+s for b in prefix for s in ('median_pp','valid','zero_background','positive','negative','observed')])
 dump(c,f"""select f.*,{cols} from f join '{d}/stability/{sj}.parquet' s using(eid) where shard='{sj}'""",out)
 print(now(),sj,flush=True)
e(f"create table x as from '{dest}/k*.parquet'")
assert e("select count(*),count(distinct(pid,stratum))from x").fetchone()==(544136,544136)
e(f"create table arms as from read_csv('{d}/arms.tsv',delim='\t',header=true)")
summary=[]
for a,k in aa:
 b=f'p0_a{a}_k{k}_';arm=e('select arm from arms where arm_id=?',[a]).fetchone()[0]
 summary+=dicts(e(f"""select '{arm}' arm,{k} k,stratum,reason,count(*) original,countif(pos_t>=2)target_repeated,countif(pos_b=0)zero_initial,
 countif({b}valid=30)denominators_30,countif({b}observed=30)observed_30,countif({b}observed=0) lost_all,
 countif(pos_b=0 and {b}zero_background<{b}valid)zero_turned_nonzero,
 countif({b}zero_background={b}valid and {b}valid>0)zero_all,countif({b}positive=30)positive_30,
 countif({b}negative>0 and delta_pp>1e-11 or {b}positive>0 and delta_pp < -1e-11) reversal_any,
 countif({b}median_pp*delta_pp<0 and abs(delta_pp)>1e-11 and abs({b}median_pp)>1e-11) reversal_median,
 countif(bh<=.05)original_bh,countif(bh<=.05 and {b}positive=30)bh_positive_all,countif(by_q<=.05 and {b}positive=30) by_positive_all,
 countif(bh<=.05 and {b}negative>0)bh_any_negative,median(abs({b}median_pp-delta_pp)) med_abs_shift_pp from x group by grouping sets ((stratum,reason),(reason), (stratum),())"""))
write(dest/'summary.tsv',summary)
dump(c,f"""select arm,k,original,observed_30,lost_all,zero_turned_nonzero,zero_all,positive_30,reversal_any,reversal_median,original_bh,bh_positive_all,by_positive_all,bh_any_negative from read_csv('{dest}/summary.tsv',delim='\t',header=true)where stratum is null and reason is null""",dest/'overall.tsv')
dump(c,f"""select arm,k,reason,original,zero_turned_nonzero,positive_30,reversal_any,original_bh,bh_positive_all from read_csv('{dest}/summary.tsv',delim='\t',header=true)where stratum is null and reason is not null and k=5 and arm in ('radius0','radius0_noIntersection','radius10','radius10_noIntersection','original_conditions','nonoverlap')order by 3,1""",dest/'radius.tsv')
dump(c,"""select * from x where pid in(__CA_PATTERN_001__,__CA_PATTERN_002__,__CA_PATTERN_003__,__CA_PATTERN_004__,__CA_PATTERN_006__,__CA_PATTERN_005__)order by 1,2""",dest/'six.tsv')
put(dest/'DONE.json',dict(utc=now(),rows=len(summary),keys=544136,panel=0,unit='Each mean uses actual m, any eligible primary center in each arm. Original comparison uses maximum disjoint controls, centers fixed. Check same-availability panels 1 and 3 in raw matrix for denominators and changes in targets. 30 signs are not independent observations.'))
