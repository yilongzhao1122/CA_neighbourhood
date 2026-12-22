from statlib import *
c,e,save=setup(9,24)
e("set max_temp_directory_size='3GB'")
e("""create view us as from 'results/native0.parquet' union all from 'results/native_union.parquet'""")
# ordinary and unoccupied projections only. The offset on either side of a junction excludes the junction itself.
save("""with j as (select distinct oid,is_gap from us),
w as(select a.oid,a.is_gap,b.ord0,b.total,b.circ,b.rid,b.aid,b.iloc,b.lo,b.hi_lift,b.protein_id,b.strand
from j a join 'gene_index/G*.parquet' b using(oid)),
t as(select w.oid,w.is_gap,c.oid ca_id,c.code ca_code,c.ord0-w.ord0 delta,w.total,w.circ from w join centers c using(rid)where c.code not in('CupAB','DabA')),
z as(select *,if(circ and abs(delta)>total/2,delta-sign(delta)*total,delta)d from t),
h as(select oid,is_gap,ca_id,ca_code,d+if(is_gap and d>=0,1,0) dist from z),
a as(select oid,is_gap,list(ca_id order by dist) as ca_ids,list(ca_code order by dist) as classes,
list(dist order by dist) as distances,min(abs(dist)) as nearest from h where abs(dist)<=10 group by 1,2)
select w.*,a.ca_ids,a.classes,a.distances,a.nearest from w left join a using(oid,is_gap)""",'slot_neighbors')
st=D/'slot_sensitivity.parquet'
if st.exists()and e("select count(*)from 'results/slot_sensitivity.parquet' where CA_here is null").fetchone()[0]:
 assert not Path('archive/slot_sensitivity_null_breakdown.parquet').exists()
 st.replace('archive/slot_sensitivity_null_breakdown.parquet')
save("""select pid,occupant,count(*) as n,countif(nearest is null) as no_recognized_CA,
countif(coalesce(nearest=0,false))as CA_here,countif(coalesce(nearest=1,false))as one_CDS,countif(coalesce(nearest between 2 and 10,false)) as other_near
from us join slot_neighbors using(oid,is_gap)group by 1,2""",'slot_sensitivity')
export(e,"""select u.*,s.*exclude(oid,is_gap,aid),c.accession,c.organism,c.strain,c.project,c.sid,c.exposure,c.review_url from us u
join slot_neighbors s using(oid,is_gap)join cohort c on c.aid=u.aid where u.pid<=-10000 order by u.pid,u.oid""",'panel_slot_neighbors')
a=e("select sum(n),sum(no_recognized_CA+CA_here+one_CDS+other_near)from slot_sensitivity").fetchone()
print(e("select *from slot_sensitivity where pid in (-10004,-10001,-10017) order by 1,2").fetchall())
assert a[0]==a[1]==1206012
put('delivery/NEIGHBORS.json',dict(utc=now(),reconciled=a,files={str(f):sha(f)for f in [Path(__file__),D/'slot_neighbors.parquet',D/'slot_sensitivity.parquet',D/'panel_slot_neighbors.tsv.gz']}))
