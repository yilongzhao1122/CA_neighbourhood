from common import *
c=db(4,12);e=c.execute
out=Path('s3/trace');out.mkdir(exist_ok=True)
e("create table p as select pid,stratum,bh,by_q,kind,pos_t,pos_b from 's5/fixed/book.parquet'")
e("""create table m as select pid,stratum,center_query_id,mask,t from 's3/differences/combined.parquet' where kind in (3,4)""")
for d,sd in [('train','validation'),('symmetric','sym_validation')]:
 f=out/d;f.mkdir(exist_ok=True)
 if (f/'DONE.json').exists():continue
 e(f"""create or replace table valid as select pid as vp,stratum,kind,discovery_q,discovery_pp,bh held_q,by_q held_by,delta_pp held_pp,pos_t val_t,pos_b val_b,n_t val_nt,n_b val_nb,info from 's3/{sd}/clean/fixed.parquet'""")
 e(f"""create or replace table matched as select h.pid vp,k.center_query_id,k.set_id,h.mask from 's2/{d}/hits.parquet' h semi join (select vp from valid) v on v.vp=h.pid join 's2/{d}/key.parquet' k using(wid)""")
 print(now(),d,e("select set_id,count(*) from matched group by 1").fetchall(),flush=True)
 # A shared discovery occurrence links two hypotheses but does not equate their dictionaries. No validation determined mapping.
 e("""create or replace table edges as with paired as (
 select m.pid,m.stratum,y.vp,count(distinct m.center_query_id) shared_centers,count(distinct m.center_query_id)filter(where t=1) shared_targets
 from m join matched y using(center_query_id,mask) where set_id='discovery' group by 1,2,3)
 select p.pid,p.stratum,p.kind,p.bh,p.by_q,p.pos_t,p.pos_b,paired.shared_centers,paired.shared_targets,v.*exclude(stratum,kind),
 count(*)over(partition by p.stratum,p.pid) validation_keys,count(*)over(partition by p.stratum,v.vp) main_keys from paired join p using(pid,stratum) join valid v using(vp,stratum,kind)""")
 dump(c,"from edges",f/'links.parquet')
 dump(c,"""with t as (select pid,stratum,count(*) linked,countif(discovery_q<=0.05 and held_q<=0.05 and held_pp>0) dual_bh,countif(discovery_q<=0.05 and held_by<=0.05 and held_pp>0) strict_validation,countif(main_keys=1 and validation_keys=1 and discovery_q<=0.05 and held_by<=0.05 and held_pp>0) unique_strict,
 sum(shared_targets) shared_targets,max(main_keys) max_main from edges group by 1,2)
 select p.*,coalesce(linked,0) nr_keys,t.*exclude(pid,stratum,linked),case when linked is null then 'no_shared_discovery_embedding' when max_main>1 and linked>1 then 'many_to_many' when max_main>1 then 'merge' when linked>1 then 'split' else 'one_to_one_observed' end as relation from p left join t using(pid,stratum)""",f/'main_map.parquet')
 dump(c,f"""select stratum,relation,count(*) n,countif(bh<=0.05) main_bh,countif(dual_bh>0) any_dual,countif(bh<=0.05 and dual_bh>0) main_and_linked_dual,countif(unique_strict>0 and by_q<=0.05) main_by_unique_strict from '{f}/main_map.parquet' group by 1,2 order by 1,2""",f/'summary.tsv')
 dump(c,"""select * from edges where pid in(__CA_PATTERN_001__,__CA_PATTERN_002__,__CA_PATTERN_003__,__CA_PATTERN_004__,__CA_PATTERN_006__,__CA_PATTERN_005__) order by 1,2,vp""",f/'six.tsv')
 dump(c,"select v.* from valid v anti join edges using(vp,stratum)",f/'unlinked.parquet')
 a=e(f"""select count(*),countif(dual_bh>0),countif(dual_bh>0 and bh<=0.05),countif(unique_strict>0 and by_q<=0.05) from '{f}/main_map.parquet'""").fetchone()
 assert a[0]==544136 and e("select count(*) from edges").fetchone()[0]>0
 put(f/'DONE.json',dict(utc=now(),counts=a,key='main pid × class ↔ validation vp × class. Shared discovery center query ID and exact mask only. Not identity across dictionaries, not additional discoveries. No validation-based selection.'))
 print(now(),d,a,flush=True)
