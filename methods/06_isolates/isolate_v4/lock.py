from core import *
c=db(7,14);e=c.execute
d=Path("qc");q=Path("query")
e("create table lut as from 'panel/controls/full_refs.parquet'")
# held out members omitted from the comparison. New supplemental references are appended to the challenge training subset.
x={int(s[1:])for s in open('query/challenge.faa')if s.startswith('>')}
data=load('query/QUERY.json')
assert len(x)==data['counts']['holdout']+data['counts']['foiltest']
exe=os.environ['TA']+'/diamond'
def run(cmd):
 print(now(),cmd,flush=True);subprocess.run(cmd,check=True)
p=q/'holdout_training.faa'
if not (q/'holdout_training.dmnd').exists():
 with p.open('w') as f:
  for a in open('query/combined.faa'):
   if a.startswith('>'):ok=int(a[1:])not in x
   if ok:f.write(a)
 run([exe,'makedb','-p','6','--in',str(p),'--db','query/holdout_training'])
summary=[]
for name,dbase in [('challenge','holdout_training'),('known','combined')]:
 t=q/('cal_'+name+'.tsv')
 if not t.exists():
  run([exe,'blastp','--threads','7','--sensitive','--evalue','1e-5','-k','40','--masking','seg','-d',str(q/dbase),'-q',str(q/(name+'.faa')),'-f','6','qseqid','sseqid','pident','length','qlen','slen','qstart','qend','sstart','send','bitscore','evalue','-o',str(t)+'.part'])
  Path(str(t)+'.part').replace(t)
 e("create or replace table ids(ref_id bigint)")
 e("insert into ids select unnest(?)",[[int(s[1:])for s in open(q/(name+'.faa'))if s.startswith('>')]])
 e(f"""create or replace temp table a as select column00 query,column01 sbj,r.fid,r.role0,column02 pct,(column07-column06+1)/column04 qcov,(column09-column08+1)/column05 scov,column10 bits,column11 ev
 from read_csv('{t}',delim='\t',header=false) join lut r on r.ref_id=column01""")
 e("""create or replace temp table best as with b as (select * from a where pct>=30 and qcov>=.8 and scov>=.8 and ev<=1e-5
 qualify row_number()over(partition by query,fid order by bits desc,sbj)=1),
 y as (select *,lead(bits)over(partition by query order by bits desc,sbj) competitor,lead(fid)over(partition by query order by bits desc,sbj) second_fid from b qualify row_number()over(partition by query order by bits desc,sbj)=1)
 select i.ref_id,r.role0 truth,r.fid original,r.aa_sha256,r.representative,r.source_member,r.focal,y.sbj,y.fid assigned,y.role0,y.pct,y.qcov,y.scov,y.bits,y.competitor,y.second_fid,
 case when y.fid is null then 'no_full_hit' when competitor>.95*y.bits then 'ambiguous' when y.fid=r.fid then 'correct_family' when y.role0='alternative' then 'outside' else 'incorrect_family' end outcome
 from ids i join lut r using(ref_id)left join y on y.query=i.ref_id""")
 sqlcopy(e,'from best',d/(name+'_test.parquet'))
 for tr,f,rs,n in e('select truth,focal,outcome,count(*)from best group by all order by all').fetchall():summary.append(dict(test=name,role=tr,focal=int(f),result=rs,n=n))
write(d/'validation.tsv',summary);print(summary)
# all 1 202 query sequences are original sequences and assigned by full hash in the frozen dictionary
j=load('panel/EXTRACT.json');k=load('panel/controls/SUMMARY.json')
refs={**j['files'],**k['files']}
for a,h in refs.items():assert sha(a)==h,a
assert e("select count(*) from 'panel/candidate_manifest.parquet' where key_level='main' and by_q<=.05").fetchone()[0]==239327
assert e("select count(*)from 'panel/candidate_manifest.parquet' where key_level='branch'and strong4 and by_q<=.05").fetchone()[0]==31461
assert not Path('FREEZE.json').exists()
for path in [*sorted(Path("inputs").glob("0*tsv")),Path('inputs/v4_queue.tsv'),Path('bin/protocol.md'),Path('bin/supplement.py'),Path('bin/manifest.py'),Path('bin/select_keys.py'),Path('bin/lock.py'),Path('qc/validation.tsv'),Path('query/combined.faa'),Path('census/SCOPE.json'),V/'RULES_v3.1.md',V/'classify/cup/panel.faa',V/'public_refs/ndh.tsv',B/'s5/historical/DabA_27_full_flanks.tsv',B/'s5/controls/sbtA_link.tsv']:
 refs[str(path)]=sha(path)
put('FREEZE.json',dict(utc=now(),parent='CA4_20261215_1512Z',panels=24,keys=j['candidate_manifest'],pids=j['pids'],direct=k['direct'],C07=k['c07'],C23=['DabA','CupA','CupB','Cup_unresolved'],query_count=k['full_refs'],inference=[239327,31461],checksums=refs))
