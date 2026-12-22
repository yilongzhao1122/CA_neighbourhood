from common import *
c=db(6,16);e=c.execute
o=Path('s5/relations');o.mkdir(exist_ok=True)
e("""create table w as select wid,center_query_id,target,dense_rank()over(order by target)::bigint grp from 's3/union/primary/class/membership.parquet'""")
e("""create table hits as select pid,stratum,w.target,t,mask,w.wid,grp*1000000+wid rec from 's3/differences/combined.parquet' d join w using(target,center_query_id)""")
assert e("select count(*)from hits").fetchone()==e("select count(*) from 's3/differences/combined.parquet'").fetchone()
print(now(),'hits',flush=True)
e("""create table q as select pid,stratum,pos_t,pos_b,n_core,kind,mask,bag_hash,order_hash,strand_hash from 's5/primary_names/part_*.parquet'""")
for low,high in [(1,4),(5,7),(8,8),(9,9)]:
 path=o/f'set{low}.parquet'
 if path.exists():continue
 dump(c,f"""with h as (select d.pid,d.stratum,d.wid,d.rec,t,count(*)mult,count(distinct d.mask) n_mask from hits d semi join (select pid,stratum from q where kind between {low} and {high}) ss using(pid,stratum) group by 1,2,3,4,5),
 c1 as (select pid,stratum,sum(t)::int pt,sum(1-t)::int pb,sum(mult)::int n_embeddings,countif(n_mask>1)::int multi_mask,
 sha256(string_agg(rec::varchar,',' order by rec)) combined_sha,
 sha256(string_agg(wid::varchar,',' order by wid)filter(where t=1)) target_sha from h group by 1,2)
 select q.*,c1.*exclude(pid,stratum) from q join c1 using(pid,stratum)""",path)
 print(now(),low,flush=True)
e(f"create table v as from '{o}/set*.parquet'")
a=e("select count(*),countif(pt<>pos_t or pb<>pos_b) from v").fetchone()
assert a==(8257759,0),a
for tag in ['target','combined']:
 key=tag+'_sha';cond='pt>=2' if tag=='target' else 'true'
 out=o/(tag+'_sets.parquet')
 if not out.exists():
  dump(c,f"""select stratum,{key},count(*) keys_in_set,max(n_core)longest_core,max(n_core)filter(where kind=4)longest_contiguous,
  max(n_core)filter(where kind=8) longest_ins1,max(n_core)filter(where kind=9) longest_ins2,
  arg_min(pid,(-n_core,kind,pid))display_pid,min(pt) pt,min(pb)min_b,max(pb)max_b from v where {cond} group by 1,2""",out)
 print(now(),tag,flush=True)
# Derive strict common positions and extensions on primary positive windows. No arbitrary offset correction.
e(f"""create table heads as select row_number() over(order by stratum,target_sha)::int set_id,* from '{o}/target_sets.parquet'""")
e("""create table pos as select distinct set_id,wid from heads z join hits h on z.display_pid=h.pid and z.stratum=h.stratum where h.t=1""")
dump(c,'from heads',o/'repeated.parquet');dump(c,'from pos',o/'members.parquet')
tokens=','.join('p'+str(j)for j in range(20))
same=','.join(f'if(min(p{j})=max(p{j}),min(p{j}),0)'for j in range(20))
e(f"""create table core as select set_id,[{same}] s from pos join 's2/union/matrix.parquet' using(wid)group by 1""")
dump(c,"""select set_id,s signed_fid,list_count(list_filter(s,x->x<>0)) common_fixed,
 coalesce(list_position(list_reverse(s[:10]),0)-1,10) left_flank,coalesce(list_position(s[11:],0)-1,10)right_flank
 from core""",o/'constant_positions.parquet')
dump(c,"""select stratum,strand_hash,countif(kind=4)exact_keys,countif(kind=8)keys_ins1,countif(kind=9)keys_ins2,
 min(pid)filter(where kind=4)exact_pid,min(pid)filter(where kind=8)pid_ins1,min(pid)filter(where kind=9)pid_ins2,
 max(pt)filter(where kind=4)pt_exact,max(pt)filter(where kind=8)pt_ins1,max(pt)filter(where kind=9)pt_ins2,
 max(pb)filter(where kind=4)pb_exact,max(pb)filter(where kind=8)pb_ins1,max(pb)filter(where kind=9)pb_ins2
 from v where kind in (4,8,9) group by 1,2""",o/'insertions.parquet')
dump(c,"""select stratum,kind,count(*)n,countif(pt>=2) repeated,countif(multi_mask>0) many_embeddings,count(distinct target_sha)filter(where pt>=2)n_target_sets,count(distinct combined_sha)n_combined_sets,max(n_core)max_core,max(n_core)filter(where pt>=2)max_repeated from v group by 1,2 order by 1,2""",o/'summary.tsv')
dump(c,f"""select z.*,s.common_fixed,s.left_flank,s.right_flank from heads z join '{o}/constant_positions.parquet' s using(set_id)
 qualify row_number()over(partition by stratum order by longest_contiguous desc nulls last,pt desc,set_id)<=10 order by stratum,longest_contiguous desc""",o/'longest.tsv')
dump(c,f"""select distinct v.pid,v.kind,heads.*,p.common_fixed,p.left_flank,p.right_flank from heads join v using(stratum,target_sha) join '{o}/constant_positions.parquet'p using(set_id) where v.pid in(__CA_PATTERN_001__,__CA_PATTERN_002__,__CA_PATTERN_003__,__CA_PATTERN_004__,__CA_PATTERN_006__,__CA_PATTERN_005__)order by 1,3""",o/'six.tsv')
check=e(f"""select count(*),countif(pt_exact>pt_ins1 or pt_ins1>pt_ins2 or pb_exact>pb_ins1 or pb_ins1>pb_ins2 or exact_keys>1 or keys_ins1>1 or keys_ins2>1) from '{o}/insertions.parquet'""").fetchone()
assert not check[1],check
put(o/'DONE.json',dict(utc=now(),qa=a,insertion_check=check,positive_sets=e("select count(*),sum(keys_in_set) from heads").fetchone(),combined=e(f"select count(*) from '{o}/combined_sets.parquet'").fetchone()[0],method='Join set*.parquet by pid,stratum. Combined memberships use full matched role pair, target SHA hashes sorted target wids. Substrings with identical positive sets are linked, not independent. signed_fid: -10..-1,+1..+10. 0 indicates variation among positive windows. Join members to s5/members/local for variable wings, copies and bp gaps. bag/order/strand signatures index variants; only fixed exact positions use example mask as a requirement.'))
