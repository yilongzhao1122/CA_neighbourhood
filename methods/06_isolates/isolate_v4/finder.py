from core import *
import numpy as np,pandas as pd
from collections import Counter
def scan(g):
 d=Path('calls',g);d.mkdir(exist_ok=True,parents=True)
 if (d/'DONE.json').exists():return
 c=db(8,18);e=c.execute;a=Path('align',g)
 t=load('scanner/INDEX.json')
 b=load(a/'DONE.json');batches=b['batches']
 assert sha(a/'family.parquet')==b['files']['family.parquet']
 rps=[str(Path('genomes',n,'replicons.tsv'))for n in batches];paths=[str(Path('genomes',n,'cds.parquet'))for n in batches]
 e(f"""create table reps as select * from read_csv({rps},all_varchar=true,delim='\t',header=true,union_by_name=true)""")
 e(f"""create temp table t as select a.oid,a.aid,a.rid,a.ord0,a.strand,a.is_full,a.pseudo,a.partial,a.aa_len,a.lo,a.hi_lift,
 (a.aa_sha256 is null and a.pseudo=0 or a.strand=0 or (a.aa_len>0 and a.partial=0 and a.pseudo=0 and a.is_full=0)) missing,
 b.qid,f.fid,f.tier,f.best_fid,f.pct,f.qcov,f.scov,f.bits,f.runner_bits,
 case when f.tier='exact' then 2 when f.tier='homolog'and f.pct>=50 and least(f.qcov,f.scov)>=.9 and coalesce(f.runner_bits,0)<=.9*f.bits then 1 else 0 end strong_fam
 from read_parquet({paths}) a left join '{a}/map.parquet'b using(oid)left join '{a}/family.parquet'f using(qid)""")
 # Every CDS occupies a position. Missing or disrupted candidates remain unclassifiable as a negative.
 e("""create temp table cds as select t.*,r.cds::int total,r.topology='circular' circ, r.molecule iloc,r.bp::int bp,
 case when r.topology='circular'then null else least(t.lo-1,r.bp::int-hi_lift)end edge_bp
 from t join reps r on t.rid=r.rid::int""")
 assert e('select count(*)=count(distinct oid),count(qid)from cds').fetchone()==(True,sum(z[2] for z in b['counts']))
 cols='oid rid ord0 strand fid flags'.split()
 ar=e("""select oid,rid,ord0,strand,if(pseudo=0 and is_full=1,coalesce(fid,0),0)::int fid,
 (circ::int + 2*(missing or (partial=1 and pseudo=0))::int +4*(is_full=1)::int)::int flags from cds order by oid""").fetchnumpy()
 inp=np.stack([ar[k]for k in cols],axis=1).astype('<i4')
 # Orientation 2 tests an opposed ORF at the projected position; a gap key is before oid.
 cmd=['scanner/arrange','scanner/keys.txt','actual']
 print(now(),g,'input',inp.shape,flush=True)
 p=subprocess.run(cmd,input=inp.tobytes(),stdout=subprocess.PIPE,check=True)
 A=np.frombuffer(p.stdout,dtype=[('oid','<i4'),('pid','<i4'),('mask','<i4'),('mode','i1'),('shift_l','i1'),('shift_r','i1'),('flag','u1')])
 frame=pd.DataFrame(A);c.register('arr',frame)
 print(now(),g,'hits',len(A),flush=True)
 n=sqlcopy(e,"""select oid,pid,mask,mode,shift_l,shift_r,
 flag & 1>0 native_match,flag & 2>0 internal_geometry,(flag >> 2)&3 skipped_inside,
 flag & 16>0 complete,flag & 32>0 uncertain,flag & 64>0 wrap,flag & 128>0 center_full from arr""",d/'embeddings.parquet')
 assert n==len(A)
 q=sqlcopy(e,"""select oid,aid,rid,ord0,strand,lo,hi_lift,aa_len,is_full,circ,total,iloc,bp,edge_bp,pseudo,partial,missing,qid,fid,tier,strong_fam::tinyint strong_fam,
 if(tier in ('homolog','exact','outside','exact_outside'),best_fid,null) flank_fid
 from cds order by oid""",d/'ledger.parquet')
 ss=Counter()
 # Separate completeness of order from translation and ORF eligibility.
 dims=[]
 for rid,v,circ,first,last,total in e("select rid,list(missing or (partial=1 and pseudo=0)order by ord0),any_value(circ),min(oid),max(oid),any_value(total) from cds group by rid").fetchall():
  assert len(v)==total==last-first+1
  z=np.array(v,dtype='i4');idx=np.arange(len(z));full=(len(z)>=21)&(circ|((idx>=10)&(idx+10<len(z))))
  tmp=np.pad(z,10,mode='wrap' if circ and total>=21 else 'constant')
  misses=np.convolve(tmp,np.ones(21,dtype='i4'),mode='valid')-z
  dims.append(pd.DataFrame({'oid':idx.astype('i4')+first,'complete':full,'wrap':full&((idx<10)|(idx>=len(z)-10)),'uncertainty':misses.astype('i1')}))
 vm=pd.concat(dims,ignore_index=True);c.register('dims',vm)
 sqlcopy(e,'from dims',d/'visibility.parquet')
 checks=e("""select count(*) filter(where (flag & 16>0)<>complete),count(*)filter(where (flag & 32>0)<>(uncertainty>0)),count(*)filter(where (flag & 64>0)<>wrap) from arr join dims using(oid)where mode=1""").fetchone()
 assert not any(checks),checks
 counts=e("select mode as orientation,count(*) embeddings,countif(flag & 1>0) native_matches,countif(flag & 16>0) complete from arr group by 1 order by 1").fetchall()
 put(d/'DONE.json',dict(utc=now(),cds=q,g=g,embeddings=n,counts=counts,visibility_errors=checks,batches=batches,library=t['sha'],cpp=t['cpp'],script=sha(__file__),sha={z.name:sha(z)for z in d.glob('*.parquet')}));print(now(),counts)
if __name__=='__main__':scan(sys.argv[1])
