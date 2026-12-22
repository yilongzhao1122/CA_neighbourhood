from statlib import *
from concurrent.futures import ThreadPoolExecutor
d=Path('evidence');d.mkdir(exist_ok=True)
def one(g):
 f=d/g;f.mkdir(exist_ok=True)
 if (f/'DONE.json').exists():return
 c=db(6,14);e=c.execute
 path=Path('gene_index',g+'.parquet')
 assert sha(path)==load(path.with_suffix('.json'))['sha']
 def keep(src,n):return sqlcopy(e,src,f/(n+'.parquet'))
 e(f"""create temp table gd as select * from '{path}'""")
 e("""create view ids0 as select panel,pid from 'results/qmap.parquet'where panel not in ('C24','C23') union all select 'C01',100000001 union all select 'C02',100000002""")
 # Every focus native and shifted match including all modes. Never select candidates using the external abundance.
 e(f"""create temp table observed as select o.*,i.panel from 'occ2/{g}/observed.parquet' o join ids0 i using(pid)""")
 e(f"""create view fm as select h.*,k.panel from 'functions/{g}/reads0.parquet'h join (select distinct panel,pid from 'results/keys0.parquet'where key_level='functional')k using(pid)""")
 e(f"""create view ctr as from 'derived/{g}/centers.parquet'""")
 e(f"""create view rev as select *from 'occ2/{g}/reverse.parquet' semi join ids0 using(pid)""")
 keep("from observed",'focus')
 keep("from fm where panel<>'C24' or central not in ('ordinary','unknown','pseudogene','uncertain')",'functional')
 keep("from rev",'focal_slots')
 # The high-volume C24 and ordinary hits are fully indexed by ORF and mask in the normalized source.
 e(f"""create temp table wanted as
 select oid,1 as mode from ctr
 union select oid,1 from observed where mode=1
 union select oid,mode from rev
 union select oid,mode from observed where native_match and panel in ('C01','C02','C04','C07','C08','C09')
 union select oid,1 from fm where displacement=0 and panel not in ('C23','C24')
 union select projected,if(concordant,1,2) from 'functions/{g}/blocks.parquet'
 union select oid,1 from 'functions/{g}/systems.parquet'where regexp_matches(marks,'PF10216|PF10070|PF12288|NF050159|NF050161|PF02560|PF05982|K02567|K00374|PF06315')""")
 # No ORF center at a proposed junction. Position zero is omitted from the actual neighborhood.
 e("""create temp table center0 as select a.oid as hub,w.mode::tinyint as mode,a.aid,a.rid,a.ord0,a.total,a.circ,a.lo,a.hi_lift,a.bp,
 case w.mode when 1 then a.strand when 2 then -a.strand when 3 then 1 else -1 end orient from wanted w join gd a using(oid)""")
 keep("""with x as(select hub,mode,orient,j.rel::tinyint rel,total,circ,ord0,
 ord0+j.rel*orient-if(mode>=3 and j.rel*orient>0,1,0) ord_lift from center0 cross join range(-10,11)j(rel)where orient<>0 and (mode<3 or rel<>0))
 select x.hub,x.mode,x.orient,x.rel,y.oid,y.rid,y.ord0,y.strand,y.strand=x.orient same_strand,y.lo,y.hi_lift,y.hi_lift-y.lo+1 cds_bp,
 y.lo+if(x.ord_lift<0,-y.bp,if(x.ord_lift>=x.total,y.bp,0)) lifted_lo,
 y.hi_lift+if(x.ord_lift<0,-y.bp,if(x.ord_lift>=x.total,y.bp,0)) lifted_hi,
 y.fid,y.tier,y.strength,y.central,y.is_full,y.pseudo,y.partial,y.aa_len,y.aa_sha256,y.protein_id,y.locus,y.gene,y.product,y.tags,
 y.best_fid,y.ref_id,y.bits,y.pct,y.qcov,y.scov,y.runner_bits,y.runner_fid
 from x join gd y on y.oid=x.hub-x.ord0+(x.ord_lift+x.total)%x.total where x.ord_lift between 0 and x.total-1 or (x.circ and x.total>=21)
 order by hub,mode,rel""",'window_base')
 n=keep(f"""select *,if(orient=1,lifted_lo-lag(lifted_hi)over w-1,lag(lifted_lo)over w-lifted_hi-1)adjacent_gap_bp,
 case when mode<=2 then case when orient*rel>0 then lifted_lo-max(lifted_hi)filter(where rel=0)over z-1 when orient*rel<0 then min(lifted_lo)filter(where rel=0)over z-lifted_hi-1 else 0 end end as center_gap_bp
 from '{f}/window_base.parquet' window w as(partition by hub,mode order by rel),z as(partition by hub,mode)
 order by hub,mode,rel""",'windows')
 nr=keep(f"""select x.*,a.aid,a.rid,a.ord0,a.strand,a.lo,a.hi_lift,a.bp,a.total,a.iloc,a.complete,a.callable,a.central,a.protein_id,a.locus,a.gene,a.product,a.wrap,
 v.accession,v.organism,v.strain,v.sid,v.named_species,v.genus,v.biosample,v.project,v.exposure,v.origin,v.review_url,
 s.seq,s.topology from wanted x join gd a using(oid)join 'results/cohort.parquet'v using(aid)
 join (select rid::int rid,seq,topology from read_csv('coverage/replicons.tsv',all_varchar=true,delim='\t'))s using(rid) order by x.oid,x.mode""",'sites')
 assert 0<=n<=21*nr
 (f/'window_base.parquet').unlink()
 put(f/'DONE.json',dict(utc=now(),g=g,centers=nr,positions=n,sha={k.name:sha(k)for k in f.glob('*.parquet')}))
 print(g,n,nr,flush=True)
def drive():
 start=time.monotonic()
 while True:
  pending=[g for g in load('align/plan.json')if not (d/g/'DONE.json').exists()]
  if not pending:break
  ready=[g for g in pending if Path('gene_index',g+'.json').exists()]
  put(d/'lane.json',dict(utc=now(),ready=ready,pending=pending))
  if not ready:
   if time.monotonic()-start>7200:raise RuntimeError(pending)
   time.sleep(12);continue
  one(ready[0])
 put(d/'DONE.json',dict(utc=now(),groups=len(load('align/plan.json')),script=sha(__file__)))
if __name__=='__main__':drive()
