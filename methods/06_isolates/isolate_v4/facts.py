from core import *
def run(g):
 c=db(8,23);e=c.execute
 d=Path('occurrences',g);d.mkdir(exist_ok=True,parents=True);a=Path('derived',g)
 if (d/'DONE.json').exists():return
 assert (a/'DONE.json').exists()
 r=Path('reverse',g);v=load(r/'DONE.json')
 assert sha(r/'sites.parquet')==v['sha']
 def save(query,name):return sqlcopy(e,query,d/(name+'.parquet'))
 e(f"""create temp table ledger as select a.*,b.*exclude(oid),v.complete,v.wrap,v.uncertainty
 from 'calls/{g}/ledger.parquet'a join '{a}/flags.parquet'b using(oid) join 'calls/{g}/visibility.parquet' v using(oid)""")
 e(f"""create view hits as from '{r}/sites.parquet'""")
 # Distinguish straight native search and identity-independent oriented projections.
 e("""create temp table primary0 as select oid,pid,count(*)::int copies,
 max(strength)filter(where native_match) q, countif(native_match)::int n0,
 bool_or(internal_geometry and greatest(abs(shift_l),abs(shift_r))<=1) near,
 bool_or(internal_geometry) shifted, bool_or(not internal_geometry) gaps,
 max(support)filter(where native_match) supported,max(support) supported_any,
 min(skipped_inside) min_skipped,
 min(greatest(abs(shift_l),abs(shift_r)))filter(where internal_geometry) min_shift
 from hits where mode=1 group by 1,2""")
 n=save("""select p.*,a.aid,a.central,a.callable,a.eligible,a.prior_ref_hit,a.wrap,a.iloc from primary0 p join ledger a using(oid)order by pid,oid""",'hits')
 # Closed-form translation back to chromosome space. Gap index is the first CDS after the junction.
 e("""create macro raws(j,d,x,md) as (j+d*x-if(md>=3 and d*x>0,1,0))""")
 e("""create macro near_oid(u,j,d,x,md,tot) as (u-j+(raws(j,d,x,md)+tot)%tot)""")
 e("""create temp table good as with s as (select h.*,l.aid,l.rid,l.ord0,l.total,l.iloc,l.central,
 case h.mode when 3 then 1 when 4 then -1 when 2 then -l.strand else l.strand end as orient
 from hits h join ledger l using(oid) where h.support>=2),
 k as (select *,list_transform(list_filter(range(20),i->(mask & (1<<i::int))>0),i->near_oid(oid,ord0,orient,if(i<10,i-10,i-9),mode,total)::int) as core_order from s)
 select *,list_sort(core_order) core,
 case when mode>=3 then 'no_annotated_CDS' when central='ordinary' then 'ordinary' else central end as occupant
 from k""")
 # One physical set of core ORFs gets at most one vote per definition. Ties between slots are unknown.
 e("""create temp table matches as with y as
 (select *,count(*)over w proposals,max(flank_matches)over w high
 from good window w as(partition by pid,core))
 select *,countif(flank_matches=high)over(partition by pid,core) alternatives from y""")
 nr=save("""select *,flank_matches=high and alternatives=1 as identified,
 flank_matches=high and alternatives=1 and complete and not uncertain as informative,
 row_number()over(partition by pid,core order by flank_matches desc,oid,mode,mask)=1 as first_record
 from matches order by pid,oid""",'reverse')
 np=save("""select h.*,l.aid,l.central,l.callable,l.rid,l.ord0,l.strand,l.iloc from hits h join ledger l using(oid)
 where h.pid in(select pid from 'panel/controls/panel_ids.parquet')or h.pid>=100000000 or
 (l.central not in ('ordinary','pseudogene','unknown','uncertain') and h.mode in(1,2)) order by h.oid,h.pid,h.mode""",'observed')
 a0=e('select sum(copies),sum(n0),countif(n0>0),countif(n0>0 and callable) from primary0 join ledger using(oid)').fetchone()
 assert a0[0]==sum(x[2]for x in v['counts']if x[0]==1)
 assert nr==sum(x[2] for x in v['counts'] if x[1]>=2)
 print(now(),g,a0,flush=True)
 put(d/'DONE.json',dict(utc=now(),g=g,templates=v['recipe'],hits=n,reverse=nr,observed=np,counts=a0,script=sha(__file__),sha={k.name:sha(k)for k in d.glob('*.parquet')}))
if __name__=='__main__':run(sys.argv[1])
