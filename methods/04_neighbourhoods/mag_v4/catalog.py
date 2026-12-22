from common import *
from itertools import combinations
import numpy as np
sys.path.insert(0,str(N/'CA_context_v4/scripts'))
import reference
def engine():
 binary=Path('bin/enumerate.'+digest('bin/enumerate.cpp')[:12])
 if not binary.exists():
  subprocess.run(['g++','-std=c++17','-O3','-o',str(binary)+'.tmp','bin/enumerate.cpp'],check=True)
  Path(str(binary)+'.tmp').replace(binary)
 return binary
def old(c,d):
 e=c.execute
 e("create view w as from 's1/original_windows.parquet'")
 e("create view n as select window_id,center_query_id,relative_ORF,same_strand,family_id from 's1/original_neighbors.parquet'")
 e("create table keys0 as select row_number() over(order by sha256('anon|'||center_query_id))::int wid,center_query_id,min(window_id) alias_id from w group by 2")
 dump(c,'select w.*,wid from w join keys0 using(center_query_id)',d/'index.parquet')
 chk=e("""select count(*) from n join keys0 k using(center_query_id) left join n m on k.alias_id=m.window_id and n.relative_ORF=m.relative_ORF where (m.family_id,m.same_strand) is distinct from (n.family_id,n.same_strand)""").fetchone()[0]
 assert not chk
 e("create table dict as select row_number() over(order by family_id)::int fid,family_id from (select distinct family_id from n)")
 dump(c,'from dict',d/'dict.parquet')
 e("""create table z as select k.wid,relative_ORF,if(same_strand=1,fid,-fid) token from keys0 k join n on k.alias_id=n.window_id join dict using(family_id)""")
 assert e('select count(*) from z').fetchone()[0]==e("select count(*) from n join keys0 on window_id=alias_id").fetchone()[0]
 dump(c,'select wid,relative_ORF,token from z order by wid,relative_ORF',d/'tokens.parquet')
 write_matrix(c,d,'keys0','z')
 return e('select count(*) from keys0').fetchone()[0]
def write_matrix(c,d,keys,z):
 pos=list(range(-10,0))+list(range(1,11))
 fields=','.join(f"coalesce(max(token)filter(where relative_ORF={i}),0) p{j}" for j,i in enumerate(pos))
 dump(c,f"select wid,{fields} from {keys} left join {z} using(wid) group by 1 order by wid",d/'matrix.parquet')
 mat=c.execute(f"from '{d}/matrix.parquet' order by wid").fetchnumpy()
 mat=np.stack(list(mat.values()),axis=1).astype(np.int32)
 assert np.array_equal(mat[:,0],np.arange(len(mat))+1)
 assert not np.any(np.diff((mat[:,1:11]!=0).astype('i'),axis=1)<0) and not np.any(np.diff((mat[:,11:]!=0).astype('i'),axis=1)>0)
 np.savetxt(d/'matrix.tmp',mat,delimiter='\t',fmt='%d');(d/'matrix.tmp').replace(d/'matrix.tsv')
def test(d,binary):
 # representative rows, including copied rows so singletons can be checked on the repeated-pattern interface
 mat=np.loadtxt(d/'matrix.tsv',dtype=np.int32,max_rows=1200)
 ids=[i for i,x in enumerate(mat) if 0 not in x][:32]+[i for i,x in enumerate(mat) if 0 in x][:8]
 seqs=np.repeat(mat[ids],2,axis=0);seqs[:,0]=np.arange(len(seqs))+1
 assert len(ids)>=32
 np.savetxt(d/'qa.tsv',seqs,fmt='%d',delimiter='\t')
 subprocess.run([binary,d/'qa.tsv',d/'qa'],check=True)
 actual=collections.defaultdict(lambda:collections.defaultdict(set))
 with (d/'qa.patterns.tsv').open() as fp,(d/'qa.hits.tsv').open() as fh:
  next(fp);next(fh)
  for row in fp:
   pid,kind,rep,mask,n,k=map(int,row.split())
   group=set()
   for i in range(k):
    p,w,b=map(int,next(fh).split());assert p==pid
    actual[w][kind].add(b);group.add(w)
   assert len(group)==n
  assert not fh.read()
 for w,*v in seqs.tolist():
  pos={i-10 if i<10 else i-9:(str(abs(x)),int(x>0)) for i,x in enumerate(v) if x}
  exp=collections.defaultdict(set)
  if len(pos)==20:
   for kind,keys in reference.signatures(pos):
    exp[{'pair_pos':2,'two_pos':3,'block':4}[kind]].add(sum(1<<(i+10 if i<0 else i+9) for i,*_ in keys))
   for k in [2,3,4]:assert actual[w][k]==exp[k]
  for k in [5,6,7]:assert actual[w][k]==actual[w][3]
  for l in range(11):
   for r in range(11):
    jj=list(range(10-l,10+r))
    if not all(v[x] for x in jj):continue
    for skip in range(3):
     if len(jj)-skip<3:continue
     for omit in combinations(jj,skip):
      b=sum(1<<x for x in jj if x not in omit)
      if skip<=1:exp[8].add(b)
      exp[9].add(b)
  for k in [8,9]:assert exp[k]==actual[w][k],(w,k,len(exp[k]),len(actual[w][k]))
 print('reference and insertion checks OK',len(seqs))
def execute(d,c):
 b=engine();test(d,b)
 report=dict(utc=now(),input=digest(d/'matrix.tsv'),source=digest('bin/enumerate.cpp'),binary=digest(b),columns='anonymous wid followed by 20 signed surrogate family keys, zero is invisible, center implicit',dictionary=digest(d/'dict.parquet'),reference_pass=True)
 for tag in ['blind','replay']:
  if tag=='replay':
   # rebuild independently with no functional fields in either projection
   c.execute(f"""copy (select * from '{d}/matrix.parquet' order by wid)to '{d}/stripped.tsv'(format csv,delimiter '\t',header false)""")
   assert digest(d/'stripped.tsv')==report['input']
  subprocess.run([b,d/('matrix.tsv' if tag=='blind' else 'stripped.tsv'),d/tag],check=True)
  for nm in ['patterns','hits']:
   src=d/(tag+'.'+nm+'.tsv');h=digest(src)
   if tag=='blind':report[nm]=h
   else:assert report[nm]==h;src.unlink()
 for nm in ['patterns','hits']:
  fn=d/('blind.'+nm+'.tsv')
  dump(c,f"from read_csv('{fn}',delim='\t',header=true,auto_detect=true)",d/(nm+'.parquet'))
  report['n_'+nm]=c.execute(f"select count(*) from '{d}/{nm}.parquet'").fetchone()[0]
 assert c.execute(f"select sum(n_embeddings) from '{d}/patterns.parquet'").fetchone()[0]==report['n_hits']
 dump(c,f"select kind,count(*) explicit_patterns,sum(n_windows) windows,sum(n_embeddings) embeddings from '{d}/patterns.parquet' group by 1 order by 1",d/'summary.tsv')
 report.update(completed=now(),annotation_invariance=True)
 put(d/'FREEZE.json',report);print(report)
if __name__=='__main__':
 d=Path('s2/v31');d.mkdir(exist_ok=True,parents=True)
 c=db(4,10)
 if not (d/'input.OK').exists():
  n=old(c,d);put(d/'input.OK',dict(n=n,utc=now()))
 execute(d,c)
