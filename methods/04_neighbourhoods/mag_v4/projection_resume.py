from catalog import *
def make(mode):
 d=Path('s2')/mode;d.mkdir(exist_ok=True)
 combo=mode=='projection'
 if combo:
  assert Path('s3/train/primary/class/DONE.json').exists() and Path('s2/dictionary/project/DONE.json').exists()
 else:assert Path('s2/dictionary/train/DONE.json').exists()
 c=db(8,20);e=c.execute
 if not (d/'input.OK').exists():
  assert mode=='projection'
  e("create view w as from 's2/projection/index.parquet'")
  e("create view z as from 's2/projection/tokens.parquet'")
  e("create view sp as from read_csv('s1/split.tsv',delim='\t',header=true)")
  n=e("select count(*) from 's2/projection/key.parquet'").fetchone()[0]
  assert e("select count(*),count(distinct (wid,relative_ORF)) from z").fetchone()==(n*20,n*20)
  if combo:
   assert not e(f"""(from 's2/train/matrix.parquet' except from '{d}/matrix.parquet') limit 1""").fetchone()
   # Recover ambiguity of projected positions, cross-boundary exact center and partner leakage.
   e("""create table center as select query_id,aa_sha256,set_id from 's1/anchors.parquet' join sp using(mag_key)""")
   dump(c,"""with h as (select aa_sha256 from center where set_id='discovery'), x as (select distinct query_id from center semi join h using(aa_sha256) where set_id='holdout')
   select w.query_id AS target,w.wid,w.center_query_id,w.is_anchor,x.query_id is not null center_leak,
    sum(if(z.unmapped,1::int<<(if(relative_ORF<0,relative_ORF+10,relative_ORF+9))::int,0))::int AS missing,
    sum(if(p.exact_shared,1::int<<(if(relative_ORF<0,relative_ORF+10,relative_ORF+9))::int,0))::int AS repeats,
    sum(if(p.mapping='tied',1::int<<(if(relative_ORF<0,relative_ORF+10,relative_ORF+9))::int,0))::int AS ties
   from (from 's2/projection/index.parquet' where set_id='holdout') w join z using(wid) join 's2/dictionary/project/members.parquet' p using(aa_sha256)
   left join x on x.query_id=w.query_id group by all""",d/'mask.parquet')
  counts=e('select set_id,sum(is_anchor::int),count(*),count(distinct mag_key) from w group by all').fetchall()
  put(d/'input.OK',dict(utc=now(),n=n,counts=counts,unknown=e("select countif(unmapped) from z").fetchone()[0],code=digest('bin/trainpanel.py')))
 c.close()
 if not (d/'FREEZE.json').exists():execute(d,db(6,14))
if __name__=='__main__':make(sys.argv[1])
