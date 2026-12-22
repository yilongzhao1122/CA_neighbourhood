from common import *
import numpy as np
d=Path('s3/resampling')
c=db(6,11);e=c.execute
assert (d/'DESIGN.json').exists()
e(f"create table targets as from '{d}/groups.parquet'")
e("create table w as from 's3/v31/primary/class/membership.parquet'")
e("create table ids as select row_number()over(order by query_id)::int cid,query_id from 's1/data/p*/centers.parquet'")
e(f"""create table roles as with s as (
 select tid,target_id query_id,tid rid,1 t,false rx,false same_contig,0 overlaps_target from targets
 union all select k.tid,c.control_id,k.ix+25169 rid,0 t,(c.tol20 and c.radius20) rx,c.same_contig,c.overlaps_target
 from 's1/data/p*/pools.parquet' c join '{d}/controls.parquet' k using(target_id,control_id))
 select cid,rid,tid,s.t::int t,rx::int rx,if(w.target is null,0,1) retained,coalesce(w.m,0) m0,same_contig,overlaps_target,
   g.main70_5,g.original,g.cls,g.magset from s join ids using(query_id) join targets g using(tid)
 left join w on w.target=g.target_id and w.center_query_id=s.query_id""")
ct=e("select count(*),count(distinct rid),sum(t),sum(rx),sum(retained),sum(t*retained),max(cid) from roles").fetchone()
assert ct[:6]==(2138845,2138845,25169,900423,116736,21528),ct
dump(c,'from roles order by rid',d/'roles.parquet')
dump(c,"from ids order by cid",d/'assigned_ids.parquet')
# Retain every primary or expansion event. Pseudo members and nonrepresentatives are excluded only in this arm recounter.
u=e("select cid,tid,cls,magset,retained,m0,rx,main70_5::int,original::int from roles order by rid").fetchnumpy()
z=np.stack(list(u.values()),axis=1).astype('<i4');z.tofile(d/'roles.bin')
tot=e("select count(*) from ids").fetchone()[0]
assert tot==2174512
# A host/operator sees explicitly whether exclusions could force zero.
for p in sorted(Path('s1/data').glob('p*')):
 name=d/'exclusion_masks'/(p.name+'.parquet')
 if name.exists():continue
 dump(c,f"""select cid,bit_or(1::int<<(if(relative_ORF<0,relative_ORF+10,relative_ORF+9))::int)filter(where g.excluded) xmask,
 bit_or(1::int<<(if(relative_ORF<0,relative_ORF+10,relative_ORF+9))::int)filter(where g.partial<>'00') partialmask,
 bit_or(1::int<<(if(relative_ORF<0,relative_ORF+10,relative_ORF+9))::int)filter(where adjacent_gap_bp<0) overlapmask
 from 's2/geometry/{p.name}/edges.parquet' x join '{p}/genes.parquet' g on x.neighbor_id=g.query_id join ids on ids.query_id=x.center_id group by 1""",name)
assert e(f"select count(*) from roles join '{d}/exclusion_masks/*.parquet' using(cid) where rx=1 and coalesce(xmask,0)<>0").fetchone()[0]==0
put(d/'roles.OK',dict(utc=now(),sizes=ct,sha=digest(d/'roles.bin'),record_fields=list(u.keys()),centers=tot))
print(ct)
