from common import *
def main():
 u=Path('s2/union');s=Path('s3/union/primary/class');d=Path('s5/fixed');d.mkdir(exist_ok=True,parents=True)
 assert (s/'DONE.json').exists() and Path('s5/members/families.parquet').exists()
 c=db(4,15);e=c.execute
 def table(n,q):
  f=d/(n+'.parquet')
  if not f.exists():dump(c,q,f)
  e(f"create view {n} as from '{f}'")
  print(now(),n,e(f"select count(*) from {n}").fetchone(),flush=True)
 e(f"create table f as from '{s}/fixed.parquet'")
 e("create temp table names(stratum varchar, label varchar)")
 c.executemany("insert into names values (?,?)",[(k,v['label'])for k,v in load('CA_context_v4/inputs/design.json')['existing_class_mapping'].items()])
 if not (d/'tokens.parquet').exists():
  bits=','.join(f'p{i}' for i in range(20))
  e(f"""create table x as select pid,mask,rep,[{bits}] vals from '{u}/patterns.parquet' p semi join f using(pid) join '{u}/matrix.parquet' m on m.wid=p.rep""")
 table('tokens',"""select pid,(if(i<10,i-10,i-9))::tinyint as rel, if(vals[i+1]>0,1,-1)::tinyint orientation,abs(vals[i+1])::int fid
 from x cross join range(20) r(i) where mask & (1<<i)<>0""")
 table('partners',"""select pid,rel,orientation,fid,family_id,n_member,n_assigned,n_known,n_house,n_arch,n_multi_ko,labels,archs,profile_sets,unanimous,evidence,
 case when unanimous is not null then unanimous when n_assigned=0 then '未注释家族' when labels>1 then '注释不一致的家族' else '部分成员有注释的家族' end||'['||family_id||']' as partner
 from tokens join 's5/members/families.parquet' using(fid)""")
 assert e("select count(*) from partners where fid is null or fid=0 or partner is null").fetchone()[0]==0
 table('positive',f"""select f.pid,f.stratum,h.wid,m.target,m.mag_key,h.mask,m.study_id,m.genus,m.phylum
 from '{u}/hits.parquet' h join '{s}/membership.parquet' m using(wid) join f using(pid,stratum) where m.t=1""")
 ck=e("select count(*),count(distinct (pid,stratum,wid)),(select sum(pos_t) from f) from positive").fetchone();assert ck[0]==ck[1]==ck[2],ck
 table('signatures',"""with tok as (select pid,rel,orientation,fid,partner,n_known,n_house,n_assigned from partners),
 y as (select pid,rel,if(rel>0,'+','')||rel::varchar||' '||partner||if(orientation=1,' →',' ←') as item from tok
 union all select distinct pid,0,'{CA} →' from tok),
 z as (select pid,string_agg(item,'  /  ' order by rel) AS label_pattern from y group by 1)
 select * from z join (select pid,count(*) n_core,count(distinct fid) distinct_families,max(rel)-min(rel) neighbor_span,
 min(least(rel,0)) leftmost,max(greatest(rel,0)) rightmost,countif(n_house>0) with_house_member,countif(n_known>0) with_marker_member,
 countif(n_assigned=0) unannotated_core, bool_and(orientation=1) all_forward,list(fid order by rel) family_vector,list(orientation order by rel) strands,list(rel order by rel) AS positions
 from tok group by 1) using(pid)""")
 table('sets',"""select pid,stratum,sha256(string_agg(target,',' order by target)) as target_set,count(distinct mag_key) positive_mags from positive group by 1,2""")
 table('book',"""with b as (select f.*,replace(label_pattern,'{CA}',label) arrangement,sg.* exclude(pid,label_pattern),label,st.target_set,coalesce(st.positive_mags,0)positive_mags,
 countif(f.pos_t>=2)over(partition by pid) repeated_classes,
 row_number()over(partition by f.stratum,st.target_set order by n_core desc,rightmost-leftmost,abs(rightmost+leftmost),pid) same_set_order,
 count(*)over(partition by f.stratum,st.target_set) shared_set_rows
 from f join names using(stratum) join signatures sg using(pid) left join sets st using(pid,stratum))
 select * replace(if(pos_t>0,same_set_order,null) as same_set_order,if(pos_t>0,shared_set_rows,null) as shared_set_rows),rightmost-leftmost-n_core as intervening_ORFs,
 pos_t>=2 repeated_target,distinct_families<n_core repeated_copy,case when pos_t=0 then 'only_control' when pos_t=1 then 'single_target' else 'repeated_target' end as target_observation from b""")
 assert e("select count(*),countif(positive_mags<>pos_t or n_core<2 or intervening_ORFs<0) from book").fetchone()==(ckn:=e("select count(*) from f").fetchone()[0],0)
 dump(c,"""select stratum,count(*) tests,sum(pos_t) target_rows,countif(pos_t>=2) recurrent,count(distinct target_set)filter(pos_t>=2) distinct_positive_sets,countif(bh<=.05) bh05,countif(by_q<=.05) by05,
 countif(repeated_classes>=2 and pos_t>=2) multi_class,countif(unannotated_core>0) no_label_member from book group by 1 order by 1""",d/'summary.tsv')
 dump(c,"""select stratum,pid,arrangement,n_core,pos_t,n_t,pos_b,n_b,delta_pp,info,projects_t,genera_t,phyla_t,log_bh,bh,by_q,shared_set_rows,repeated_classes
 from book where pos_t>=2 and same_set_order=1 qualify row_number() over(partition by stratum order by pos_t desc,n_core desc,pid)<=25 order by stratum,pos_t desc,n_core desc,pid""",d/'examples.tsv')
 put(d/'DONE.json',dict(utc=now(),tests=ckn,memberships=ck,display='first 25 per group by occurrence after identical positive-set compression. Longest by core count, ties shortest span then centering then ID. All original rows and coordinates retained. Equal positive set does not imply same biological module.',hash=digest(d/'book.parquet')))
if __name__=='__main__':main()
