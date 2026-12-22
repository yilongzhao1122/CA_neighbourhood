from statlib import *
from concurrent.futures import ThreadPoolExecutor
d=Path('gene_index');d.mkdir(exist_ok=True)
def step(g):
 f=d/(g+'.parquet');ok=d/(g+'.json')
 if ok.exists():return
 c=db(6,14);e=c.execute
 batches=load('align/plan.json')[g]
 cds=[str(Path('genomes',n,'cds.parquet'))for n in batches]
 e(f"""create table aa as select qid,fid,best_fid,ref_id,tier,bits,pct,qcov,scov,ev,runner_bits,runner_fid,n_competitors,
 if(r.qid is null,false,true)discordant from 'align/{g}/family.parquet' v left join (select qid from 'qc/discordant.parquet')r using(qid)""")
 e(f"""create temp table markers as select oid,string_agg(distinct model,','order by model)tags from 'functions/{g}/markers.parquet'group by 1""")
 n=sqlcopy(e,f"""with u as (select l.oid,l.aid,l.rid,l.ord0,l.strand,l.lo,l.hi_lift,l.aa_len,l.is_full,l.circ,l.total,l.iloc,l.bp,l.pseudo,l.partial,l.missing,l.qid,
 case when a.discordant then null else l.fid end fid,case when a.discordant then 'batch_disagreement'else l.tier end tier,
 case when a.discordant then null else l.flank_fid end flank_fid,case when a.discordant then 0 else l.strong_fam end strength,
 k.aa_sha256,k.protein_id,k.locus,k.gene,k.product,k.feature_id,k.segments,k.nseg,k.cross_origin,k.exception,a.best_fid,a.ref_id,a.bits,a.pct,a.qcov,a.scov,a.ev,a.runner_bits,a.runner_fid,a.n_competitors,
 f.central,f.eligible,f.callable,f.prior_ref_hit,v.wrap,v.complete,v.uncertainty,t.tags
 from 'calls/{g}/ledger.parquet'l join read_parquet({cds}) k using(oid)
 join 'derived/{g}/flags.parquet'f using(oid)join 'calls/{g}/visibility.parquet'v using(oid)left join aa a on a.qid=l.qid left join markers t on t.oid=l.oid)
 select *,lo-1-coalesce(lag(hi_lift)over w,if(circ and total>=21,last_value(hi_lift)over w-bp,null))preceding_gap_bp
 from u window w as(partition by rid order by ord0 rows between unbounded preceding and unbounded following)
 order by oid""",f)
 assert n==sum(load('genomes/'+x+'/DONE.json')['cds']for x in batches)
 c.close()
 put(ok,dict(g=g,utc=now(),n=n,sha=sha(f)))
step('G000')
with ThreadPoolExecutor(2)as x:list(x.map(step,list(load('align/plan.json'))[1:]))
z=sum(load(d/(g+'.json'))['n'] for g in load('align/plan.json'))
assert z==load('coverage/RAW.json')['sums']['cds']
put(d/'DONE.json',dict(utc=now(),n=z,script=sha(__file__)))
