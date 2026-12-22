from common import *
from post import waitstage
d=Path('s5/annotation_extra');d.mkdir(exist_ok=True)
c=db(5,13);e=c.execute
def t(n,q):
 f=d/(n+'.parquet')
 if not f.exists():dump(c,q,f)
 e(f"create view {n} as from '{f}'");print(now(),n,e(f"select count(*) from {n}").fetchone(),flush=True)
t('controls',"""select a.pid,a.stratum,z.wid,a.target,z.mag_key,z.study_id,l.neighbor_id,l.relative_ORF,l.genomic_offset,l.fid,l.same_strand,l.partial,l.aa_sha256,l.center_gap_bp,l.adjacent_gap_bp,l.excluded,l.dna_gc,l.aa_len,a.mask
from 's3/differences/combined.parquet' a join 's3/union/primary/class/membership.parquet' z using(target,stratum,center_query_id)
join 's5/fixed/tokens.parquet' f on a.pid=f.pid
join 's5/members/local.parquet' l on l.wid=z.wid and l.relative_ORF=f.rel and l.fid=f.fid
where a.t=0 and a.kind in (3,4)""")
assert e("select count(*)=(select sum(n_core*pos_b) from 's5/fixed/book.parquet') from controls").fetchone()[0]
t('requests',"""with z as (select aa_sha256,6 as tier from controls
union all select aa_sha256,5 as tier from 's5/slots/full_orfs.parquet' where pid in (__CA_PATTERN_001__,__CA_PATTERN_002__,__CA_PATTERN_003__,__CA_PATTERN_004__,__CA_PATTERN_005__,__CA_PATTERN_006__) and slot_status in ('CA','CA_opposite')
union all select aa_sha256,5 from 's5/slots/full_orfs.parquet' where pid in (__CA_PATTERN_001__,__CA_PATTERN_002__,__CA_PATTERN_003__,__CA_PATTERN_004__) and slot_status like 'other%'
union all select aa_sha256,5 from 's5/slots/full_orfs.parquet' where slot_status='CA')
select aa_sha256,min(tier) tier from z anti join 's5/annotation/requests.parquet' using(aa_sha256) group by 1""")
# Some non-CA regions are outside the original 230,833 contexts. Retrieve from already audited gene records only.
t('sequences',"""select aa_sha256,any_value(tier) tier,any_value(sequence) protein from 's1/data/p*/genes.parquet' join requests using(aa_sha256) group by 1""")
n,m=e("select count(*),countif(sha256(protein)<>aa_sha256) from sequences").fetchone()
assert not m and n==e("select count(*) from requests").fetchone()[0]
counts={}
for k in (5,6):
 q=d/f'tier{k}.faa'
 v=e(f"select aa_sha256,protein from sequences where tier={k} order by 1").fetchall()
 assert v
 atomic(q,''.join('>'+s+'\n'+p+'\n' for s,p in v));counts[k]=[len(v),digest(q)]
put(d/'REQUEST.json',dict(utc=now(),n=n,tiers=counts,method='disjoint from original request. T5 full flanks of selected carrier and comparison regions, T6 remaining fixed controls'))
print(counts,flush=True)
