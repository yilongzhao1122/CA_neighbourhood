from statlib import *
c,e,save=setup(10,32)
counts=[]
e("set max_temp_directory_size='3GB'")
for f in sorted(Path('curated').glob('G*/sites.parquet')):
 k=f.parent.name
 p=Path('occurrences_v1')/(k+'.parquet');p.parent.mkdir(exist_ok=True)
 path=f'gene_index/{k}.parquet'
 if not p.exists():
  sqlcopy(e,f"""with a as (select h.*,g.aid,g.rid,g.ord0,g.total,g.strand,g.circ,g.central,g.callable,
  case h.mode when 1 then g.strand when 2 then -g.strand when 3 then 1 else -1 end as orient
  from '{f}' h join '{path}' g using(oid)),b as (
  select *,list_transform(list_filter(range(20),j->(mask & (1::bigint<<j))<>0),j->(if(j<10,j-10,j-9))::tinyint) as relative_orfs from a)
  select *,list_transform(relative_orfs,r->oid-ord0+((ord0+orient*r-if(mode>2 and r*orient>0,1,0)+total)%total))as ordered_core_oids from b""",p)
 a=e(f"""select count(*),countif(len(ordered_core_oids)<>bit_count(mask) or len(ordered_core_oids)<>list_unique(ordered_core_oids)),
 sum(len(ordered_core_oids)),countif(mode=1 and callable and native_match) from '{p}'""").fetchone()
 assert a[0]==e(f"select count(*)from '{f}'").fetchone()[0]and a[1]==0,(a,k)
 counts.append((k,*a));print(now(),counts[-1],flush=True)
assert len(counts)==17
save("""select k.kid,h.oid,h.aid,h.pid,h.orig,h.near1,h.shifted,h.gaps,h.q,h.support,h.support_any,h.copies,h.eligible
from h join keys0 k using(pid) semi join hosts s on (s.aid=h.aid and s.stratum=k.stratum)
where h.callable and h.central='ordinary'""",'ordinary_hits')
a=e("""with x as(select kid,countif(orig)n from ordinary_hits group by 1)
select count(*),sum(n),countif(coalesce(n,0)<>coalesce(by_sites,0)) from 'results/per_pattern.parquet' p left join x using(kid)""").fetchone()
print('check',a)
assert not a[2]
put(D/'EXPAND.json',dict(utc=now(),script=sha(__file__),batches=counts,ordinary=a))
