from common import *
def main():
 c=db(6,13);e=c.execute;out=Path('s3/balance');out.mkdir(parents=True,exist_ok=True)
 assert Path('s1/arms/FREEZE.json').exists()
 e("create view a as from 's1/anchors.parquet'")
 e("create view ds as from read_csv('replay/design70.tsv.gz',delim='\t') where one_per_class_MAG=1")
 e("create view m as from 's1/data/p*/centers.parquet'")
 e("create table ca as select query_id target_id,a.mag_key,a.CA_class,coalesce(d.target is not null,false) as main70,coalesce(q.target is not null,false) main90,a.study_id,a.phylum,a.genus from a left join ds d on d.target=a.query_id left join (from 's1/design90.parquet' where one_per_class_mag=1) q on q.target=a.query_id where a.query_id in (select target_id from 's1/data/p*/pairs.parquet')")
 assert e("select count(*),sum(main70),sum(main90) from ca").fetchone()==(25169,21528,19056)
 features=['aa_len','edge_bp','local_gc','genes_per_kb','local_mean_AA']
 # Changes in units and SD of targets, including zero and incomplete arms.
 vars=','.join(f"b.{k} b{j},z.{k} t{j}" for j,k in enumerate(features))
 e(f"""create table p as select i.target_id,i.local_idx,i.control_id,x.same_contig,x.overlaps_target,b.excluded_nearest,{vars}
 from 's1/arms/p*/key.parquet' i join 's1/data/p*/pools.parquet' x using(target_id,control_id)
 join m z on i.target_id=z.query_id join m b on i.control_id=b.query_id""")
 dump(c,'from p',out/'pair_covariates.parquet')
 e("create table d as select * from 's1/arms/p*/design.parquet' join ca using(target_id)")
 dump(c,"""select arm,CA_class,main70,main90,k,count(*) n,countif(eligible=0) empty_pool,countif(max_available>=k) possible,
 count(distinct study_id)filter(where max_available>=k) project_kept,count(distinct genus)filter(where max_available>=k) genus_kept,
 count(distinct phylum)filter(where max_available>=k) phylum_kept,countif(study_id is null and max_available>=k) project_missing
 from d cross join unnest([1,3,5,10,20]) q(k) group by all order by 1,2,3,4,5""",out/'composition.tsv')
 dump(c,'from d',out/'availability.parquet')
 for low in range(1,31,2):
  f=out/('draws%02d.parquet'%low)
  if f.exists():continue
  e(f"create or replace table s as select target_id,arm,rep,indices,length(indices) available from 's1/arms/p*/sampling.parquet' where rep between {low} and {low+1}")
  e("""create or replace table t as select t.*,ca.* exclude(target_id) from (
  select target_id,arm,rep,k,least(available,k) m,available, unnest([0]) as dummy from s cross join unnest([1,3,5,10,20]) q(k)) t join ca using(target_id)""")
  # rank contributions, then cumulative. All 1-20 draws have weight 1/m per matched target.
  fn=','.join(f"sum(b{j}-t{j}) diff{j},sum(t{j}) tv{j},count(b{j}-t{j}) nn{j}" for j,k in enumerate(features))
  e(f"""create or replace table aggregate0 as with r as (select target_id,arm,rep,unnest(indices) local_idx,generate_subscripts(indices,1) rk from s)
  select r.target_id,arm,rep,case when rk<=1 then 1 when rk<=3 then 3 when rk<=5 then 5 when rk<=10 then 10 else 20 end k,
  count(*) n,sum(same_contig) sc,sum(overlaps_target) ox,sum((excluded_nearest<=10)::int) ex,{fn}
  from r join p using(target_id,local_idx) group by 1,2,3,4""")
  q=','.join(f"sum({k})over wn as {k}" for k in ['n','sc','ox','ex']+[f'{g}{j}' for j in range(5) for g in ['diff','tv','nn']])
  sums=','.join(f"sum(diff{j}/nn{j})filter(where nn{j}>0) sumdiff_{k},sum(tv{j}/m) tsum_{k},sum(pow(tv{j}/m,2)) tsq_{k},countif(nn{j}>0) valid_{k}" for j,k in enumerate(features))
  dump(c,f"""with u as (select t.*,{q} from t left join aggregate0 using(target_id,arm,rep,k)
  window wn as (partition by target_id,arm,rep order by k rows between unbounded preceding and current row))
  select CA_class,arm,k,rep,main70,main90,m,count(*) targets,coalesce(sum(n),0) selected,sum(sc) same_chrom,sum(ox) intersections,sum(ex) excluded_in_window,
  {sums} from u group by all""",f)
  chk=e(f"select sum(targets),sum(selected),sum(m*targets) from '{f}'").fetchone()
  assert chk[0]==25169*18*2*5 and chk[1]==chk[2],chk
  print(now(),low,chk,flush=True)
 e("create view draws as from 's3/balance/draws*.parquet'")
 qs=','.join(f"sum(sumdiff_{k})/sum(valid_{k}) delta_{k},sum(sumdiff_{k})/sum(valid_{k})/nullif(sqrt(greatest(0,sum(tsq_{k})/sum(valid_{k})-pow(sum(tsum_{k})/sum(valid_{k}),2))),0) sd_{k}" for k in features)
 dump(c,f"""select arm,k,rep,CA_class,sum(targets) targets,sum(selected) selected,sum(targets)filter(where m=k) full_k,sum(same_chrom)/sum(selected) same_contig,sum(intersections) intersections,sum(excluded_in_window) excluded_in_window,{qs}
 from draws where main70 group by all order by 1,2,3,4""",out/'main70.tsv')
 dump(c,"""select arm,k,sum(targets)/30 n_per_rep,sum(selected)/30 selected_per_rep,sum(targets)filter(where m=k)/30 full_per_rep,sum(same_chrom)/sum(selected) same_contig,sum(intersections)/sum(selected) intersections,sum(excluded_in_window)/sum(selected) excluded_in_window
 from draws where main70 group by all order by 1,2""",out/'balance.tsv')
 put(out/'DONE.json',dict(utc=now(),features=features,scale='mean control minus target; SD of targets in draws; per matched target, actual m>0',arms=18,rep=30,choices=5))
if __name__=='__main__':main()
