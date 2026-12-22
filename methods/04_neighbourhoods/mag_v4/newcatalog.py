from catalog import *
def build(src,panel=None):
 label=panel or src
 source=Path('s2/dictionary')/src
 d=Path('s2')/label;d.mkdir(exist_ok=True)
 assert (source/'DONE.json').exists()
 c=db(8,24);e=c.execute
 if not (d/'input.OK').exists():
  if not (d/'dict.parquet').exists():
   dump(c,f"select row_number()over(order by family_id)::int fid,family_id from (select distinct family_id from '{source}/members.parquet')",d/'dict.parquet')
  e(f"create table fmap as select aa_sha256,fid from '{source}/members.parquet' join '{d}/dict.parquet' using(family_id)")
  e("create view a as from 's1/anchors.parquet'")
  e("create view w as from 's1/original_windows.parquet'")
  e("create table keys0 as select row_number()over(order by sha256('anon|'||center_query_id))::int wid,center_query_id from (select distinct center_query_id from w union select query_id from a)")
  dump(c,'select w.*,wid from w join keys0 using(center_query_id)',d/'index.parquet')
  dump(c,'from keys0 order by wid',d/'key.parquet')
  e("create table allids as select row_number()over(order by query_id)::int cid,query_id from 's1/data/p*/centers.parquet'")
  dump(c,'from allids order by cid',d/'centers.parquet')
  gdir=d/'by_part';gdir.mkdir(exist_ok=True)
  for p in sorted(Path('s1/data').glob('p*')):
   ok=gdir/(p.name+'.OK')
   if ok.exists():continue
   path=Path('s2/geometry')/p.name;f=gdir/(p.name+'.parquet')
   e(f"create or replace temp table tags as select query_id,fid from '{p}/genes.parquet' join fmap using(aa_sha256)")
   dump(c,f"""select cid,relative_ORF,if(same_strand=1,fid,-fid) token from '{path}/edges.parquet' z join tags t on t.query_id=z.neighbor_id join allids c on c.query_id=z.center_id order by cid,relative_ORF""",f)
   cnt=e(f"select count(*) from '{f}'").fetchone()[0];assert cnt==load(path/'DONE.json')['edges'],(p,cnt)
   put(ok,dict(utc=now(),n=cnt,sha=digest(f)));print(now(),'mapped',p,cnt,flush=True)
  e(f"create temp table z as select wid,relative_ORF,token from '{gdir}/p*.parquet' join allids using(cid) join keys0 on query_id=center_query_id")
  dump(c,'from z order by wid,relative_ORF',d/'tokens.parquet')
  write_matrix(c,d,'keys0','z')
  chk=e("select count(*) from (select a.query_id,a.ord0,a.n_after,count(z.token)n from a join keys0 on query_id=center_query_id left join z using(wid) group by 1,2,3 having n<>least(10,a.ord0)+least(10,a.n_after))").fetchone()[0];assert chk==0
  check=e(f"select count(*),count(distinct wid) from '{d}/index.parquet'").fetchone();assert check==(183315,183024)
  put(d/'input.OK',dict(utc=now(),original=check,ids=e('select count(*) from keys0').fetchone()[0],centers=e('select count(*) from allids').fetchone()[0]))
 c.close()
 if not (d/'FREEZE.json').exists():execute(d,db(6,16))
if __name__=='__main__':build(sys.argv[1])
