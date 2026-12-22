from common import *
c=db(3,7);e=c.execute;d=Path('s5/regions/ani')
old=e("select distinct mag_key,species_cluster from 's1/anchors.parquet' where species_cluster is not null").fetchall()
m=dict(old);assert len(m)==len(old)
parent={}
def find(x):
 parent.setdefault(x,x)
 while parent[x]!=x:
  parent[x]=parent[parent[x]]
  x=parent[x]
 return x
for a,b in e(f"select x,y from '{d}/audit.parquet' where linked_here").fetchall():
 u,v=find(m.get(a,a)),find(m.get(b,b));parent[max(u,v)]=min(u,v)
new=[dict(mag_key=k,old_label=i,new_label=find(i))for k,i in m.items() if i in parent or k in parent]
write(d/'changes.tsv',new)
e(f"""create table members as select a.*,coalesce(x.new_label,a.species_cluster,a.mag_key) label_new
from 's3/union/blocks/base.parquet' a left join read_csv('{d}/changes.tsv',delim='\t',header=true)x using(mag_key) where a.one_per_class_MAG""")
e("""create table flag as select *,row_number()over(partition by stratum,label_new order by sha256('CAv4.1|group|MAGdb_v1.0.0:'||target)) r from members""")
dump(c,"from flag where label_new in(select label_new from flag where r>1) order by label_new,stratum,r",d/'affected.tsv')
n=e("select count(*),countif(r>1) from flag").fetchone()
assert n[0]==21528
dump(c,"""with d as (select stratum,count(*) nt,sum(retained_m) nb from flag where r=1 group by 1),
 z as (select pid,stratum,sum(y)as t,sum(kept_b)as b,sum(dp)dd,sum(dp*dp)ss from 's3/union/blocks/primary_events.parquet' join flag using(target,stratum) where r=1 group by 1,2)
 select x.pid,x.stratum,x.pos_t,x.pos_b,x.n_t,x.n_b,x.delta_pp,nt,nb,coalesce(t,0)pos_t_new,coalesce(b,0)pos_b_new,100*coalesce(dd,0)/nt delta_new,100*sqrt(greatest(0,ss-dd*dd/nt)/(nt*(nt-1)))se_pp
 from 's3/union/primary/class/fixed.parquet' x join d using(stratum) left join z using(pid,stratum)""",d/'impact.parquet')
dump(c,f"select * from '{d}/impact.parquet' where pid in(__CA_PATTERN_001__,__CA_PATTERN_002__,__CA_PATTERN_003__,__CA_PATTERN_004__) order by 1,2",d/'impact_four.tsv')
a=e(f"select count(*),countif(pos_t<>pos_t_new or pos_b<>pos_b_new),countif(delta_new*delta_pp< -1e-14) from '{d}/impact.parquet'").fetchone()
assert a[0]==544136
put(d/'IMPACT.json',dict(utc=now(),n_dropped=n[1],n_margins_changed_inversions=a,method='Add observed >=95%, both AF >=30% among 208 genomes only to existing approximate species labels. One per merged label per group. Missing species labels remain per-MAG. No new genus assignment or alteration of primary frame.'))
