from core import *
import numpy as np,pandas as pd
def run(g):
 c=db(6,15);e=c.execute
 d=Path('reverse',g);d.mkdir(exist_ok=True,parents=True)
 if (d/'DONE.json').exists():return
 b=Path('calls',g)
 data=load(b/'DONE.json')
 ar=e(f"""select oid,rid,ord0,strand,if(pseudo=0 and is_full=1,coalesce(fid,0),0)::int fid,
 (circ::int + 2*(missing or (partial=1 and pseudo=0))::int +4*(is_full=1)::int)::int flags,
 if(pseudo=0 and is_full=1,coalesce(flank_fid,0),0)::int flank,strong_fam from '{b}/ledger.parquet' order by oid""").fetchnumpy()
 inp=np.stack(list(ar.values()),axis=1).astype('<i4')
 print(now(),g,'scoring',len(inp),flush=True)
 p=subprocess.run(['scanner/reverse','scanner/keys.txt','actual'],input=inp.tobytes(),stdout=subprocess.PIPE,check=True)
 A=np.frombuffer(p.stdout,dtype=[('oid','<i4'),('pid','<i4'),('mask','<i4'),('mode','i1'),('shift_l','i1'),('shift_r','i1'),('flag','u1'),('ref_wid','<i4'),('agree_mask','<i4'),('tied','<u2'),('support','u1'),('grade','u1')])
 print(now(),g,len(A),flush=True)
 frame=pd.DataFrame(A);c.register('arr',frame)
 n=sqlcopy(e,"""select oid,pid,mask,mode,shift_l,shift_r,flag & 1>0 native_match,flag & 2>0 internal_geometry,(flag >> 2)&3 skipped_inside,
 flag & 16>0 complete,flag & 32>0 uncertain,flag & 64>0 wrap,flag & 128>0 center_full,
 nullif(ref_wid,0) ref_wid,agree_mask,bit_count(agree_mask) flank_matches,tied,support,grade&3 strength,grade>=4 extra from arr order by oid,mode,pid,mask""",d/'sites.parquet')
 check=e(f"""with x as (select * exclude(ref_wid,agree_mask,flank_matches,tied,support,strength,extra) from '{d}/sites.parquet' where not extra)
 select count(*) from (from '{b}/embeddings.parquet'except all from x)""").fetchone()[0]
 old_count=e("select count(*) from arr where grade<4").fetchone()[0]
 assert check==0 and old_count==data['embeddings'],(check,old_count,data['embeddings'])
 counts=e('select mode,support,count(*),countif(grade>=4) from arr group by 1,2 order by 1,2').fetchall()
 print(now(),counts)
 put(d/'DONE.json',dict(utc=now(),sites=n,verified=old_count,difference=check,counts=counts,sha=sha(d/'sites.parquet'),recipe=sha('scanner/reverse.json'),script=sha(__file__)))
if __name__=='__main__':run(sys.argv[1])
