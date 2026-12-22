from core import *
import numpy as np,pandas as pd
def run(g):
 c=db(6,15);e=c.execute
 d=Path('curated',g);d.mkdir(exist_ok=True,parents=True)
 if (d/'DONE.json').exists():return
 b=Path('calls',g)
 data=load(b/'DONE.json')
 e(f"""create table ledger as select l.*exclude(fid,flank_fid,strong_fam),if(x.qid is null,l.fid,null) fid,if(x.qid is null,l.flank_fid,null) flank_fid,if(x.qid is null,l.strong_fam,0)strong_fam,x.qid is not null affected from '{b}/ledger.parquet'l left join 'qc/discordant.parquet'x using(qid)""")
 e("create table rerun as select oid from ledger semi join (select rid from ledger where affected) using(rid)")
 print(now(),g,'affected',e('select count(*)from rerun').fetchone(),flush=True)
 ar=e(f"""select oid,rid,ord0,strand,if(pseudo=0 and is_full=1,coalesce(fid,0),0)::int fid,
 (circ::int + 2*(missing or (partial=1 and pseudo=0))::int +4*(is_full=1)::int)::int flags,
 if(pseudo=0 and is_full=1,coalesce(flank_fid,0),0)::int flank,strong_fam from ledger semi join rerun using(oid) order by oid""").fetchnumpy()
 inp=np.stack(list(ar.values()),axis=1).astype('<i4')
 print(now(),g,'scoring',len(inp),flush=True)
 p=subprocess.run(['scanner/reverse','scanner/keys.txt','actual'],input=inp.tobytes(),stdout=subprocess.PIPE,check=True)
 A=np.frombuffer(p.stdout,dtype=[('oid','<i4'),('pid','<i4'),('mask','<i4'),('mode','i1'),('shift_l','i1'),('shift_r','i1'),('flag','u1'),('ref_wid','<i4'),('agree_mask','<i4'),('tied','<u2'),('support','u1'),('grade','u1')])
 print(now(),g,len(A),flush=True)
 frame=pd.DataFrame(A);c.register('arr',frame)
 e('create temp table fixed as '+"""select oid,pid,mask,mode,shift_l,shift_r,flag & 1>0 native_match,flag & 2>0 internal_geometry,(flag >> 2)&3 skipped_inside,
 flag & 16>0 complete,flag & 32>0 uncertain,flag & 64>0 wrap,flag & 128>0 center_full,
 nullif(ref_wid,0) ref_wid,agree_mask,bit_count(agree_mask) flank_matches,tied,support,grade&3 strength,grade>=4 extra from arr""")
 e(f"create view original as from 'reverse/{g}/sites.parquet'")
 e("create temp table old as from original semi join rerun using(oid)")
 for direction,qa,qb in [('lost','old','fixed'),('added','fixed','old')]:
  sqlcopy(e,f"from {qa} except all from {qb}",d/(direction+'.parquet'))
 extra=e("select count(*)from (select oid,pid,mask,mode,shift_l,shift_r from fixed where not extra except all select oid,pid,mask,mode,shift_l,shift_r from old where not extra)").fetchone()[0]
 assert not extra,extra
 n=sqlcopy(e,"from original anti join rerun using(oid)union all from fixed",d/'sites.parquet')
 counts=e(f"select mode,support,count(*),countif(extra) from '{d}/sites.parquet' group by 1,2 order by 1,2").fetchall()
 delta=e("select (select count(*)from old where mode=1),(select count(*)from fixed where mode=1),(select count(*)from old where support>=2),(select count(*)from fixed where support>=2)").fetchone()
 print(g,delta,flush=True)
 put(d/'DONE.json',dict(utc=now(),g=g,sites=n,counts=counts,delta=delta,sha=sha(d/'sites.parquet'),recipe=sha('scanner/reverse.json'),script=sha(__file__)))
if __name__=='__main__':run(sys.argv[1])
