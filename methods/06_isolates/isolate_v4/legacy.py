from statlib import *
d=Path('prior_exposure')
assert (d/'SEARCH.json').exists()
c,e,save=setup(10,28)
e("""create temp table links as from read_csv('prior_exposure/query_links.tsv',delim='\t',types={'r':'INT','rel':'INT','fid':'INT','same':'INT'})""")
save("""select a.*,(qe-qs+1)/ql qcov,(se-ss+1)/sl scov from read_csv('prior_exposure/G*/search.tsv',header=false,delim='\t',columns={'r':'INT','qid':'INT','pct':'DOUBLE','al':'INT','ql':'INT','sl':'INT','qs':'INT','qe':'INT','ss':'INT','se':'INT','ev':'DOUBLE','bits':'DOUBLE'})a""",'legacy_raw')
e("""create temp table pr as select *from legacy_raw join links using(r)
 where label like 'S%' and pct>=30 and least(qcov,scov)>=.80 and ev<=1e-5""")
e("""create temp table gm as select oid,aid,qid,rid,ord0,lo,hi_lift,strand,total,circ,protein_id,central,callable from 'gene_index/G*.parquet'where is_full=1""")
e("create temp table r0 as select a.*,b.*exclude(qid) from pr a join gm b using(qid)")
e("""create table prev as select *,query_key k from read_csv('prior_exposure/frozen.tsv',delim='\t',all_varchar=true)""")
save("""with u as (select z.query_key,z.panel,z.code,z.same::int same,z.side::int side,
 x.aid,x.rid,x.oid,x.protein_id,x.central,x.callable,x.pct,x.qcov,x.scov,y.oid partner_oid,y.protein_id partner_protein,y.pct pct1,y.qcov qcov1,y.scov scov1,
 x.strand=y.strand same1,case when x.circ and abs(y.ord0-x.ord0)>x.total/2 then y.ord0-x.ord0-sign(y.ord0-x.ord0)*x.total else y.ord0-x.ord0 end*x.strand as rel,
 x.strand,x.ord0,x.total,x.circ
 from r0 x join r0 y using(query_key,rid) join prev z using(query_key) where x.role='Q_CA'and y.role in ('Q_candidate','Q_SbtA') and x.oid<>y.oid)
 select u.*,w.oid as third_oid,w.protein_id third_protein,w.pct pct2,w.qcov qcov2,w.scov scov2,
 u.central=u.code as center_agrees,abs(u.rel)=1 adjacent from u left join (select *from r0 where role='Q_PII') w
 on w.query_key=u.query_key and w.rid=u.rid and w.strand=u.strand and w.ord0=if(u.circ,(u.ord0+2*u.strand+u.total)%u.total,u.ord0+2*u.strand)
 where abs(u.rel)<=10 and u.same1=u.same::boolean and sign(u.rel)=u.side and
 (u.panel='7'or (u.rel=1 and w.oid is not null and w.oid<>u.partner_oid))""",'prior_pairs')
export(e,"""select v.*,m.n as sequence_pairs,m.n_old,m.n_new,m.old_adj,m.new_adj,m.old_center_agree,m.new_center_agree,
 m.n_old_any from prev v left join (select r.query_key,count(distinct oid)n,count(distinct oid)filter(where c.exposure='panel')n_old,
 count(distinct oid)filter(where c.exposure='other_source')n_new,count(distinct oid)filter(where c.exposure='panel'and adjacent)old_adj,
 count(distinct oid)filter(where c.exposure='other_source'and adjacent)new_adj,
 count(distinct oid)filter(where c.exposure='panel'and center_agrees)old_center_agree,
 count(distinct oid)filter(where c.exposure='other_source'and center_agrees)new_center_agree,
 count(distinct aid)filter(where c.exposure='panel')n_old_any from prior_pairs r join cohort c using(aid)group by 1)m using(query_key) order by panel,query_key""",'prior_summary')
# Compare each signed ORF slot with all 3 stored MAG examples. Count even mismatches in the denominator.
e("""create temp table pst as with b as
 (select distinct oid,orient,displacement as dl from 'functions/*/reads0.parquet' where pid=-101 union
 select distinct h.oid,if(h.mode=1,h.strand,-h.strand),h.shift_l from 'occ2/*/observed.parquet'h where h.mode in(1,2)and pid=__CA_PATTERN_001__)
 select b.*,g.*exclude(oid) from b join gm g using(oid)""")
e("""create temp table old as select * from links where label='C01'""")
save("""with cmp as(select b.oid as hub,b.aid,b.rid,b.central,b.orient,b.dl,old.anchor,old.r,old.rel,old.fid original,old.same,
 old.query_key old_orf,u.arm,case when u.arm=1 and old.rel<0 then old.rel+b.dl-if(old.anchor='__CA_LOCUS_004__',1,0)else old.rel end as real_rel,
 b.total,b.ord0,b.circ
 from pst b cross join old cross join range(2)u(arm)),
 l as(select *,ord0+real_rel*orient j from cmp)
 select l.*exclude(total,ord0,circ,j),y.oid,y.protein_id,y.strand,y.lo,y.hi_lift,y.fid,y.flank_fid,y.tier,y.is_full,y.tags,y.aa_sha256,
 l.original=y.flank_fid family_ok,(y.strand=l.orient)::int=l.same direction_ok,x.pct,x.qcov,x.scov,x.bits,x.ev
 from l left join 'gene_index/G*.parquet'y on y.oid=if((l.j between 0 and l.total-1 or l.circ and l.total>=21) and l.real_rel<>0 and abs(l.real_rel)<=10,l.hub-l.ord0+(l.j+l.total)%l.total,null)
 left join legacy_raw x on x.r=l.r and y.qid=x.qid order by hub,anchor,arm,rel""",'pst_compare')
save("""select hub,aid,central,orient,dl,anchor,arm,countif(is_full=1)n_full,countif(is_full=1 and flank_fid is not null) n_assigned,
 countif(family_ok and direction_ok)n_signed,countif(family_ok and direction_ok and tier='exact')n_exact,
 countif(pct>=30 and least(qcov,scov)>=.8 and direction_ok)paired80,median(pct)filter(where least(qcov,scov)>=.8 and direction_ok)median_pct
 from pst_compare group by 1,2,3,4,5,6,7""",'pst_summary')
export(e,"""with u as(select x.*,c.accession,c.organism,c.strain,c.exposure,
 row_number()over(partition by central,anchor,arm order by n_signed desc,paired80 desc,median_pct desc,hub) as ranking from pst_summary x join cohort c using(aid))
 select *from u where ranking<=10 or central not in('ordinary','unknown','uncertain')order by anchor,arm,ranking""",'pst_top')
a=e("select panel,count(*),count(distinct oid)filter(where exposure='panel'),count(distinct oid)filter(where exposure='other_source')from prior_pairs join cohort using(aid)group by 1").fetchall()
print(now(),a)
put(D/'PRIOR.json',dict(utc=now(),recheck=a,script=sha(__file__)))
