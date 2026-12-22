from catalog import *
def make(mode):
 d=Path('s2')/mode;d.mkdir(exist_ok=True)
 combo=mode=='symprojection'
 if combo:
  assert Path('s3/symmetric/primary/class/DONE.json').exists() and Path('s2/dictionary/project/DONE.json').exists()
 else:assert Path('s2/dictionary/sym/DONE.json').exists()
 c=db(8,20);e=c.execute
 if not (d/'input.OK').exists():
  e("create view orig as from 's1/original_windows.parquet'")
  e("create view nn as from 's1/original_neighbors.parquet'")
  e("create view dt as from 's2/dictionary/sym/members.parquet'")
  e("create view sp as from read_csv('s1/split.tsv',delim='\t',header=true)")
  e("create table w as select o.*,set_id from orig o join sp using(mag_key) semi join 's3/v31/primary/class/membership.parquet' m on m.target=o.query_id and m.center_query_id=o.center_query_id where set_id "+("in ('discovery','holdout')" if combo else "='discovery'"))
  e("create table keys0 as select row_number()over(order by set_id,sha256('val|'||center_query_id))::int wid,center_query_id,set_id,min(window_id) alias_id from w group by 2,3")
  dump(c,"from keys0 order by wid",d/'key.parquet')
  dump(c,"select w.*,wid from w join keys0 using(center_query_id,set_id)",d/'index.parquet')
  e("create table required as select wid,nn.relative_ORF,nn.same_strand,nn.aa_sha256,k.set_id,nn.neighbor_locus_id from nn join keys0 k on nn.window_id=k.alias_id")
  if combo:
   # A unique numeric placeholder for each unassigned SHA keeps position, never matches a training family.
   e("""create view fixed as select aa_sha256,family_id,false as unmapped from dt union all
    select aa_sha256,coalesce(family_id,'NA-'||aa_sha256),family_id is null from 's2/dictionary/project/members.parquet' where not exact_shared""")
   e("create table dict as select * from 's2/symmetric/dict.parquet' union all select 50000000+row_number()over(order by family_id),family_id from fixed where unmapped")
   assert e("select count(*) from 's2/symmetric/key.parquet' t anti join keys0 k using(wid,center_query_id)").fetchone()[0]==0
  else:
   e("create view fixed as select aa_sha256,family_id,false as unmapped from dt")
   e("create table dict as select row_number()over(order by family_id)::int fid,family_id from (select distinct family_id from dt union select aa_sha256 as family_id from 's2/dictionary/train/members.parquet' where aa_sha256=family_id)")
  dump(c,"from dict order by fid",d/'dict.parquet')
  e("create table z as select wid,relative_ORF,if(same_strand=1,fid,-fid)::int as token,aa_sha256,unmapped,neighbor_locus_id from required join fixed using(aa_sha256) join dict using(family_id)")
  n=e("select count(*) from keys0").fetchone()[0]
  assert e("select count(*),count(distinct (wid,relative_ORF)),min(abs(token)) from z").fetchone()[:2]==(20*n,20*n)
  dump(c,'from z order by wid,relative_ORF',d/'tokens.parquet')
  write_matrix(c,d,'keys0','z')
  if combo:
   assert not e(f"""(from 's2/symmetric/matrix.parquet' except from '{d}/matrix.parquet') limit 1""").fetchone()
   # Recover ambiguity of projected positions, cross-boundary exact center and partner leakage.
   e("""create table center as select query_id,aa_sha256,set_id from 's1/anchors.parquet' join sp using(mag_key)""")
   dump(c,"""with h as (select aa_sha256 from center where set_id='discovery'), x as (select distinct query_id from center semi join h using(aa_sha256) where set_id='holdout')
   select w.query_id AS target,w.wid,w.center_query_id,w.is_anchor,x.query_id is not null center_leak,
    sum(if(z.unmapped,1::int<<(if(relative_ORF<0,relative_ORF+10,relative_ORF+9))::int,0))::int AS missing,
    sum(if(p.exact_shared,1::int<<(if(relative_ORF<0,relative_ORF+10,relative_ORF+9))::int,0))::int AS repeats,
    sum(if(p.mapping='tied',1::int<<(if(relative_ORF<0,relative_ORF+10,relative_ORF+9))::int,0))::int AS ties
   from (from 's2/symprojection/index.parquet' where set_id='holdout') w join z using(wid) join 's2/dictionary/project/members.parquet' p using(aa_sha256)
   left join x on x.query_id=w.query_id group by all""",d/'mask.parquet')
  counts=e('select set_id,sum(is_anchor::int),count(*),count(distinct mag_key) from w group by all').fetchall()
  put(d/'input.OK',dict(utc=now(),n=n,counts=counts,unknown=e("select countif(unmapped) from z").fetchone()[0],code=digest('bin/sympanel.py')))
 c.close()
 if not (d/'FREEZE.json').exists():execute(d,db(6,14))
if __name__=='__main__':make(sys.argv[1])
