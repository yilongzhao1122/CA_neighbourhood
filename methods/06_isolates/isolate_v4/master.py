from core import *
from specials import defs
D=Path('results')
def paths(folder,f):return [str(Path(folder,g,f+'.parquet'))for g in load('align/plan.json')]
def make():
 D.mkdir(exist_ok=True)
 c=db(12,40);e=c.execute
 def save(s,n):
  f=D/(n+'.parquet')
  if not f.exists():sqlcopy(e,s,f)
  e(f"create view {n} as from '{f}'")
 def ck(*folders):
  for folder in folders:
   for g in load('align/plan.json'):assert Path(folder,g,'DONE.json').exists(),(folder,g)
 ck('derived','functions','occ2','reverse','ndh')
 save("""select *exclude(aid,domain,strain_rep),aid::int aid,domain::int as domain,strain_rep='1' strain_rep from read_csv('census/prior_exposure.tsv',all_varchar=true,delim='\t')""",'cohort')
 # Group keys cover old tests, with distinct codes for stand-alone checks, and labelled union readouts.
 e("""create temp table pp as select * from 'panel/controls/panel_ids.parquet'""")
 e("""create temp table d0 as from 'panel/controls/direct.parquet'""")
 e("""create view fun as select pid::int pid,panel,unnest(string_split(codes,' ')) as stratum,title from read_csv('coverage/functional_definitions.tsv',all_varchar=true,delim='\t')""")

 e("""create view m as select key_level,pid::int pid,stratum,kind,code,by_q,exclusion_risk from 'panel/candidate_manifest.parquet'""")
 e("""create table q0 as select distinct p.panel,m.stratum from m join pp p using(pid)where key_level='main'
 union select distinct 'C23',stratum from fun where panel='C23'
 union select distinct 'C24',stratum from d0""")
 save("""with base as (
 select key_level,pid,stratum,kind::int kind,code,if(by_q<=.05,key_level,null) mult_group,coalesce(exclusion_risk,false) exclusion_risk,
 case when key_level='main' then pp.panel end panel from m left join pp using(pid)
 union all select 'direct',d.pid,d.stratum,d.kind::int,d.stratum,null,false,'C24' from d0 d anti join (from m where key_level='main')using(pid,stratum)
 union all select 'extra',a.pid,u.code,kind,u.code,null,false,u.panel from 'scanner/additional.parquet' a join
 (select 100000001 p,'C01' panel,unnest(['alpha','beta','iota_MICAH']) code union all select 100000002,'C02','beta' union all select pid,'C07','beta' from 'scanner/additional.parquet'where pid>=100000010)u on a.pid=u.p
 union all select 'functional',pid,stratum,0,stratum,null,false,panel from fun
 union all select 'union',-10000-substring(panel,2)::int,stratum,0,stratum,null,false,panel from q0)
 select row_number() over(order by key_level,stratum,pid)::int kid,* from base order by kid""",'keys0')
 assert e("select count(*)-count(distinct (stratum,pid))from keys0").fetchone()==(0,)
 assert dict(e('select mult_group,count(*)from keys0 where mult_group is not null group by 1').fetchall())=={'main':239327,'branch':31461}
 print(e('select key_level,count(*)from keys0 group by 1').fetchall())
 save("""select panel,pid,-10000-substring(panel,2)::int upid from (
 select *from pp union select 'C07',pid from 'scanner/additional.parquet' where pid>=100000010
 union select 'C24',pid from d0 union select 'C23',pid from fun where panel='C23')""",'qmap')
 save("""select x.*,y.sid,y.named_species,y.project,y.genus,y.strain_rep,y.exposure,y.accession,y.domain,y.origin from 'derived/*/centers.parquet'x join cohort y using(aid)""",'centers')
 save("""with z as(select *,code stratum from centers union all select *,code||'/'||tree stratum from centers)
 select * from z semi join keys0 using(stratum)""",'targets')
 save("""select d.*,t.stratum,t.exposure,t.strain_rep,t.sid,t.named_species,t.genus,t.project,t.accession,t.iloc,t.domain from 'derived/*/design.parquet'd
 join targets t on t.oid=d.target and t.code=d.code where d.m>0
 qualify row_number()over(partition by t.stratum,d.aid order by d.priority)=1""",'pairs0')
 save("""select p.*,z.no_mixed and y.annotation_type='official' and p.strain_rep and p.exposure='other_source'and not p.training and p.n_codes=1 as comparable,
 z.no_mixed,y.annotation_type from pairs0 p join
 (select target,code,stratum,bool_and(u.iloc=v.iloc)no_mixed from (select target,code,stratum,iloc,unnest(retained) as oid from pairs0) u
 join 'calls/*/ledger.parquet'v using(oid)group by 1,2,3)z using(target,code,stratum)
 join read_csv('coverage/assembly_coverage.tsv',delim='\t') y using(aid)""",'pairs')
 save("""select stratum,code,target,aid,m,comparable,target as oid,1 t from pairs
 union all select stratum,code,target,aid,m,comparable,unnest(retained),0 from pairs""",'members')
 assert not e('select * from members group by all having count(*)>1 limit 1').fetchall()
 save("""select a.aid,countif(central='ordinary') ordinary_all,countif(callable and central='ordinary') ordinary,
 countif(eligible) safe,countif(central='uncertain') unresolved,countif(central='pseudogene')pseudo,countif(central='unknown') as unclassified
 from (select oid//100000 as aid,central,callable,eligible from 'derived/*/flags.parquet')a group by 1""",'pools')
 save("""with u as(select distinct stratum,aid from targets where callable)
 select * from u join cohort using(aid) join pools using(aid)""",'hosts')
 save("""select oid,pid,any_value(aid) aid,any_value(central)central,any_value(callable)callable,any_value(eligible)eligible,any_value(prior_ref_hit)prior_ref_hit,any_value(iloc)iloc,
 bool_or(displacement=0) orig,bool_or(abs(displacement)<=1) near1,true shifted,false gaps,-1 q,0 support,0 support_any,count(*) copies
 from 'functions/*/reads0.parquet' where concordant group by 1,2""",'fhits')
 save("""select oid,pid,aid,central,callable,eligible,prior_ref_hit,iloc,n0>0 orig,near near1,shifted,gaps,q,supported as support,supported_any support_any,copies
 from 'occ2/*/hits.parquet' union all from fhits""",'basehits')
 save("""select h.oid,m.upid pid,any_value(aid)aid,any_value(central)central,any_value(callable)callable,any_value(eligible)eligible,
 any_value(prior_ref_hit)prior_ref_hit,any_value(iloc)iloc,bool_or(orig) orig,bool_or(near1)near1,bool_or(shifted)shifted,bool_or(gaps)gaps,
 max(q)filter(where orig)q,max(support)support,max(support_any)support_any,sum(copies)::int copies
 from basehits h join qmap m using(pid)group by h.oid,m.upid""",'unionhits')
 e("create view h as from basehits union all from unionhits")
 e("create temp table sparse as select h.* from h semi join members using(oid) union all select h.* from h semi join targets using(oid) anti join members using(oid)")
 e("create temp table tt as select h.*,t.stratum,t.subtype,t.code,t.wrap,t.exposure,t.prior_ref from sparse h join targets t using(oid)")
 e("create temp table uu as select m.*,h.pid,h.q,h.support from sparse h join members m using(oid)where h.orig")
 save("""select h.oid,k.kid,k.pid,k.stratum,k.panel,h.code,h.subtype,h.aid,h.callable,h.iloc,h.wrap,h.exposure,h.prior_ref is not null as used_ref,h.orig,h.near1,h.shifted,h.gaps,h.q,h.support,h.support_any,h.copies
 from tt h join keys0 k using(pid,stratum) order by k.kid,h.oid""",'target_hits')
 save("""select m.stratum,k.kid,k.pid,m.target,m.aid,m.m,m.t,m.oid,m.comparable,m.q,m.support from uu m join keys0 k using(pid,stratum) order by k.kid,m.target""",'paired_hits')
 save("""with hist as (select kid,target,m,comparable,max(t)y,sum(1-t)::int b from paired_hits group by kid,target,m,comparable)
 select *,100*m+y+b hist_code,y+b between 1 and m as informative from hist""",'pair_counts')
 print(e("select code,count(*),countif(callable) from centers group by 1").fetchall())
 print(e("select panel,count(*),countif(orig and callable) from target_hits where pid<=-10000 group by 1 order by 1").fetchall())
 put(D/'MASTER.json',dict(utc=now(),script=sha(__file__),n=e('select count(*)from keys0').fetchone()[0],pairs=e("select count(*),sum(m),countif(comparable)from pairs").fetchone(),target=e("select count(*),countif(orig and callable)from target_hits").fetchone()))
if __name__=='__main__':make()
