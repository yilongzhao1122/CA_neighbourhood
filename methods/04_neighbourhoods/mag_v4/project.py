from cluster import *
def fasta(c,d,label,sql):
 if not (d/(label+'.faa')).exists():
  print(now(),'writing',label,flush=True)
  cur=c.execute(f"select '>'||aa_sha256||chr(10)||aa_sequence||chr(10) from ({sql}) order by aa_sha256")
  tmp=d/(label+'.tmp')
  with tmp.open('w') as f:
   while v:=cur.fetchmany(8192):f.write(''.join(s[0] for s in v))
  tmp.replace(d/(label+'.faa'))
def main():
 d=dbroot/'project';d.mkdir(exist_ok=True);os.environ['TMPDIR']=str(N/'tmp')
 assert (dbroot/'train/DONE.json').exists()
 c=db(10,22);e=c.execute
 e(f"create view seq as from '{dbroot}/first/*.parquet'")
 e(f"create view tr as from '{dbroot}/train/members.parquet'")
 # Discovery dictionary is fixed before validation queries are projected.
 e("create view membership as from 's3/v31/primary/class/membership.parquet'")
 e("create view split as from read_csv('s1/split.tsv',delim='\t',header=true)")
 e("create table heldset as select distinct n.aa_sha256 from 's1/original_neighbors.parquet' n join (select distinct center_query_id from membership join split using(mag_key) where set_id='holdout') w using(center_query_id)")
 e("create table required as select aa_sha256,held,disc from seq semi join heldset using(aa_sha256)")
 assert e("select (select count(*) from heldset)=count(*) and bool_and(held) from required").fetchone()[0]
 dump(c,"select r.*,t.family_id from required r left join tr t using(aa_sha256)",d/'queries.parquet')
 if not (d/'test.parquet').exists():
  dump(c,"""select aa_sha256,family_id,aa_sha256=family_id selfrep from tr where starts_with(aa_sha256,'00')
  qualify row_number()over(partition by selfrep order by sha256('test'||aa_sha256))<=if(selfrep,512,4096)""",d/'test.parquet')
 fasta(c,d,'validate',f"select aa_sha256,aa_sequence from seq semi join '{d}/test.parquet' using(aa_sha256)")
 fasta(c,d,'heldout',"select aa_sha256,aa_sequence from seq semi join (from required where not disc) using(aa_sha256)")
 reps=dbroot/'train/cluster_rep_seq.fasta'
 if not reps.exists():
  fasta(c,d,'representatives',"select aa_sha256,aa_sequence from seq semi join (from tr where aa_sha256=family_id) using(aa_sha256)");reps=d/'representatives.faa'
 assert not load(dbroot/'train/DONE.json')['repair']
 opts=['--min-seq-id','0.30','--cov-mode','2','-c','0.80','-s','5.7','--max-seqs','100','--alignment-mode','3','--split-memory-limit','16G','--threads',len(os.sched_getaffinity(0)),'--format-output','query,target,bits,pident,alnlen,qcov,tcov,evalue,qstart,qend,tstart,tend']
 params=dict(utc=now(),cmd=opts,dictionary=digest(dbroot/'train/members.parquet'),representatives=digest(reps),direction='held query; query coverage>=0.80; accepted by MMseqs2; highest bits then qcov then identity then lexical full SHA; not exhaustive',zero='unmapped is NA, never forced negative',validation='known representative self retrieval; also report rate of non-representative concordance')
 put(d/'PARAMS.json',params)
 c.close()
 for tag in ['validate','heldout']:
  f=d/(tag+'.tsv')
  execute_native(d,tag,[MM,'easy-search',d/(tag+'.faa'),reps,f,N/'tmp'/('projection_'+tag),*opts],f)
  c=db(8,20);e=c.execute
  e(f"""create table z as select * from read_csv('{f}',header=false,delim='\t',columns={{'aa_sha256':'VARCHAR','family_id':'VARCHAR','bits':'DOUBLE','pident':'DOUBLE','alnlen':'INTEGER','qcov':'DOUBLE','tcov':'DOUBLE','evalue':'DOUBLE','qstart':'INTEGER','qend':'INTEGER','tstart':'INTEGER','tend':'INTEGER'}})""")
  assert e("select count(*) from z where pident<29.89 or qcov<0.799").fetchone()[0]==0
  e(f"""create table best as with x as (select *,count(*)over(partition by aa_sha256) n_hits,max(bits)over(partition by aa_sha256) mx from z)
  select * exclude(mx),countif(bits=mx)over(partition by aa_sha256) n_tie from x qualify row_number()over(partition by aa_sha256 order by bits desc,qcov desc,pident desc,family_id)=1""")
  dump(c,"from z",d/(tag+'_all.parquet'))
  if tag=='validate':
   dump(c,f"""select t.*,b.* exclude(aa_sha256,family_id),b.family_id projection,b.family_id=t.family_id identical from '{d}/test.parquet' t left join best b using(aa_sha256)""",d/'validation.parquet')
   stats=dicts(e(f"""select selfrep,count(*) tested,count(projection) mapped,countif(identical) agrees,countif(n_hits>1) multimatch,countif(n_tie>1) tied from '{d}/validation.parquet' group by 1"""))
   put(d/'validation.json',stats);print(stats,flush=True)
   assert any(t['selfrep'] and t['mapped']==t['tested'] and t['agrees']>0 for t in stats) and any(not t['selfrep'] and t['agrees']>0 for t in stats)
  else:
   dump(c,f"""select t.aa_sha256,t.disc exact_shared,coalesce(t.family_id,b.family_id) family_id,b.* exclude(aa_sha256,family_id),if(t.disc,'exact',if(b.family_id is null,'unassigned',if(b.n_tie>1,'tied',if(b.n_hits>1,'multiple','single')))) AS "mapping" from '{d}/queries.parquet' t left join best b using(aa_sha256)""",d/'members.parquet')
   stats=dicts(e(f"select u.mapping,count(*) n,count(distinct family_id) mapped_families from '{d}/members.parquet' u group by 1"))
   print(stats,flush=True)
   assert e(f"""select count(*) from '{d}/members.parquet' u anti join (select aa_sha256 from '{dbroot}/train/members.parquet' where aa_sha256=family_id) t on t.aa_sha256=u.family_id where u.family_id is not null""").fetchone()[0]==0
   put(d/'DONE.json',dict(utc=now(),groups=stats,sha=digest(d/'members.parquet')))
  c.close()
if __name__=='__main__':main()
