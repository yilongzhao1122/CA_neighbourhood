from core import *
import fcntl
pool=Path('align')
def process(g,threads,batches):
 assert Path('FREEZE.json').exists()
 d=pool/g;d.mkdir(exist_ok=True,parents=True)
 lock=(d/'LOCK').open('w');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
 if (d/'DONE.json').exists():return
 if (d/'set.json').exists():assert load(d/'set.json')['batches']==batches
 else:put(d/'set.json',dict(utc=now(),batches=batches))
 print(now(),'start',g,threads,batches,flush=True)
 for n in batches:
  j=load('genomes/'+n+'/DONE.json')
  for f in ('cds.parquet','protein.faa'):assert sha(Path('genomes',n,f))==j['sha'][f],(n,f)
 m=d/'unique.parquet'
 if (d/'INPUT.json').exists():
  norg=load(d/'INPUT.json')['trans']
 else:
  c=db(min(12,threads),30);e=c.execute
  gl=[str(Path('genomes',n,'cds.parquet')) for n in batches]
  e(f"""create table allp as select oid,aa_sha256 from read_parquet({gl}) where aa_sha256 is not null""")
  e("""create table uq as select min(oid)::int qid,aa_sha256,count(*) copies from allp group by 2""")
  m=d/'unique.parquet'
  if not m.exists():
   e(f"""create table eq as select m.aa_sha256,m.family_id,m.singleton_repair from '{B}/s2/dictionary/union/members.parquet' m semi join uq using(aa_sha256)""")
   sqlcopy(e,f"""select u.*,t.fid exact_fid,t.fid is not null and f.fid is not null exact_selected,k.singleton_repair from uq u left join eq k using(aa_sha256) left join '{B}/s2/union/dict.parquet't using(family_id)
   left join (select fid from 'panel/family_map.parquet' union select fid from 'panel/controls/families.parquet') f using(fid)""",m)
  assert e(f"select count(*) from '{m}'").fetchone()==e('select count(*)from uq').fetchone()
  if not (d/'map.parquet').exists():sqlcopy(e,"select a.oid,u.qid from allp a join uq u using(aa_sha256)",d/'map.parquet')
  norg,distinct,exact,aff=e(f"select sum(copies),count(*),count(exact_fid),countif(exact_selected) from '{m}'").fetchone()
  print(now(),'exact',norg,distinct,exact,aff,flush=True)
  if not (d/'all.faa').exists()or not (d/'novel.faa').exists():
   k={q:ex for q,ex in e(f"select qid,exact_fid from '{m}'").fetchall()}
   with (d/'all.part').open('wb')as a,(d/'novel.part').open('wb')as u:
    for batch in batches:
     with open('genomes/'+batch+'/protein.faa','rb')as f:
      for row in f:
       if row.startswith(b'>'):
        v=int(row[1:]);keep=v in k
        if keep:new=k.pop(v)is None
       if keep:
        a.write(row)
        if new:u.write(row)
   assert not k
   for x in ('all','novel'):(d/(x+'.part')).replace(d/(x+'.faa'))
  put(d/'INPUT.json',dict(utc=now(),trans=norg,unique=distinct,exact=exact,selected=aff,sha=sha(d/'all.faa')))
  c.close()
 t=d/'rank.tsv.gz'
 if not t.exists():
  cmd=[os.environ['TA']+'/diamond','blastp','--threads',str(threads),'--sensitive','--evalue','1e-5','-k','40','--masking','seg','--block-size','0.74','--index-chunks','1','--compress','1','-d','query/combined','-q',str(d/'novel.faa'),'-f','6','qseqid','sseqid','pident','length','qlen','slen','qstart','qend','sstart','send','bitscore','evalue','-o',str(d/'rank.tmp')]
  print(now(),cmd,flush=True);put(d/'COMMAND.json',cmd)
  with (d/'diamond.log').open('a')as log:subprocess.run(cmd,check=True,stdout=log,stderr=log)
  (d/'rank.tmp.gz').replace(t)
 print(now(),'diamond done',str(t),flush=True)
 c=db(min(12,threads),31);e=c.execute
 # Count tied and truncated searches; retain all raw alignment coordinates.
 e("create table ref as select ref_id::int ref_id,fid::int fid,role0='family' is_target from 'panel/controls/full_refs.parquet'")
 e(f"""create table best as select qid,r.fid,ref_id,r.is_target,score::float as bits,pct::float pct,((qe-qs+1)/ql)::float qcov,((se-ss+1)/sl)::float scov,ev,al,ql,sl,qs,qe,ss,se from
 (select *,row_number()over(partition by qid,fid order by score desc,ref_id) rn from read_csv('{t}',delim='\t',header=false,columns={{'qid':'INTEGER','ref_id':'INTEGER','pct':'FLOAT','al':'INTEGER','ql':'INTEGER','sl':'INTEGER','qs':'INTEGER','qe':'INTEGER','ss':'INTEGER','se':'INTEGER','score':'FLOAT','ev':'DOUBLE'}})
 join ref using(ref_id) where pct>=30 and (qe-qs+1)*5>=ql*4 and (se-ss+1)*5>=sl*4 and ev<=1e-5) r where rn=1""")
 sqlcopy(e,"""select *,lead(bits)over w runner_bits,lead(fid)over w runner_fid,lead(ref_id)over w runner_ref_id,count(*)over(partition by qid) n_competitors from best
 window w as (partition by qid order by bits desc,ref_id) qualify row_number()over w=1""",d/'ranked.parquet')
 sqlcopy(e,f"""select u.*,coalesce(exact_fid,r.fid) best_fid,case when u.exact_selected then u.exact_fid when u.exact_fid is null and is_target and (runner_bits is null or runner_bits<=bits*.95)then r.fid end fid,
 case when exact_selected then 'exact' when exact_fid is not null then 'exact_outside' when r.qid is null then 'unassigned' when runner_bits>bits*.95 then 'ambiguous' when not is_target then 'outside' else 'homolog' end tier,
 r.*exclude(qid,fid) from '{m}' u left join '{d}/ranked.parquet' r using(qid)""",d/'family.parquet')
 ct=e(f"select tier,count(*),sum(copies)from '{d}/family.parquet'group by 1").fetchall()
 assert sum(r[2] for r in ct)==norg
 print(now(),ct,flush=True);put(d/'DONE.json',dict(utc=now(),batches=batches,counts=ct,script=sha(__file__),files={a.name:sha(a)for a in d.glob('*.parquet')},raw=sha(t)));c.close()
if __name__=='__main__':process(sys.argv[1],int(sys.argv[2]),sys.argv[3:])
