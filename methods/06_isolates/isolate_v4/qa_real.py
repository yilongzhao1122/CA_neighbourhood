from statlib import *
import numpy as np
c,e,save=setup(13,35)
d=Path('qc')
# Deterministic sample independent of the C++ traversal and scoring logic.
e("create view emb as from 'curated/G*/sites.parquet'")
e("create view lib as from 'scanner/library.parquet'")
e("create table candidates as select o.* from emb o semi join (select distinct oid from 'evidence/*/sites.parquet') w using(oid)")
e("""create temp table q as select u.*,l.kind,l.rels,l.signed_fid,w.aid,w.rid,w.ord0,w.strand,w.total,w.circ,
 w.central,l.n,l.nl,if(c.batch like 'dna%',true,false)local_pred,
 case when mode>=3 then 'junction'when wrap then 'origin'when l.n>1 and list_unique(list_transform(l.signed_fid,k->abs(k)))<l.n then 'duplicated_family'
 when not native_match then 'shifted'when c.batch like 'dna%'then 'local_prediction'when w.strand=-1 then 'minus' else 'plus'end bucket
 from candidates u join lib l using(pid)join 'calls/*/ledger.parquet'a using(oid)
 join (select g.oid,g.aid,g.rid,g.ord0,g.strand,g.total,g.circ,g.central from 'gene_index/G*.parquet'g)w on u.oid=w.oid join cohort c on c.aid=w.aid
 qualify row_number()over(partition by bucket,l.kind order by hash(u.oid,u.pid,u.mode,u.mask,20261216))<=40""".replace("join 'calls/*/ledger.parquet'a using(oid)",""))
# Derive order afresh from input coordinates, without using the final ord0 values.
e("""create temp table g as select x.oid,x.aid,x.rid,x.strand,x.lo,x.hi_lift,x.is_full,x.pseudo,x.partial,x.aa_sha256,x.protein_id,
 row_number()over(partition by x.rid order by lo,hi_lift,strand,protein_id,feature_id,oid)-1 j,
 count(*)over(partition by x.rid)nn
 from 'genomes/*/cds.parquet'x semi join q using(rid)""")
e("""create temp table ids as select q.oid,q.pid,q.mode,q.mask,g.rid,g.j pre_i,g.nn,g.strand st,if(q.mode<3,if(q.mode=1,g.strand,-g.strand),if(q.mode=3,1,-1))ori
 from q join g using(oid)""")
e("""create temp table around0 as select i.*,z.oid neighbor,z.strand,z.is_full,z.pseudo,z.partial,z.aa_sha256,z.protein_id,z.j,z.lo,z.hi_lift,
 if(i.ori=1,z.j-i.pre_i,i.pre_i-z.j) delta from ids i join g z on z.rid=i.rid
 where abs(i.pre_i-z.j)<=11 or i.nn-abs(i.pre_i-z.j)<=11""")
e("""create temp table fresh as select distinct neighbor,aa_sha256 from around0""")
e("""create temp table comp as select x.neighbor,f.fid from fresh x join 'align/*/map.parquet'm on x.neighbor=m.oid join 'align/*/family.parquet'f using(qid,aa_sha256)
 anti join 'qc/discordant.parquet'using(qid)""")
matrix=collections.defaultdict(dict)
for u,p,md,m,j,t,st,ori,v,b,ok,s,i,L,H,f in e("""select oid,pid,mode,mask,pre_i,nn,st,ori,neighbor,strand,is_full,protein_id,j,lo,hi_lift,fid from around0 left join comp using(neighbor)""").fetchall():
 matrix[(u,p,md,m)][i]=(v,b,ok,s,L,H,f,j,t,st,ori)
report=[];diff=[]
z=e("select oid,pid,mode,mask,kind,rels,signed_fid,aid,rid,ord0,strand,total,circ,n,nl,bucket,native_match,wrap,support from q order by 1,2")
for u,p,md,m,k,rels,fids,aid,rid,ix,st,total,circ,n,nl,bucket,native,wrap,sup in z.fetchall():
 ar=matrix[(u,p,md,m)];v,b,ok,s,L,H,f,j,t,st0,ori=next(iter(ar.values()))
 err=[]
 if (j,t,st0)!=(ix,total,st):err+=['order']
 obs=[];des=[];coords=[];used=set();cross=False
 for r in [*range(-10,0),*range(1,11)]:
  raw=j+ori*r
  if md>2 and raw>j:raw-=1
  if not 0<=raw<t:
   if not circ or t<21:continue
   raw%=t;cross=True
  if m&(1<<(r+10 if r<0 else r+9)):
   g=ar[raw];fid=g[6]
   if not fid or not g[2]:err.append('invalid')
   obs.append((fid or 0)*g[1]*ori);des.append(r);used.add(g[0]);coords.append((r,g[0],g[3],g[4],g[5],g[1]))
 if len(used)!=n:err.append('reuse')
 if cross!=wrap:err.append('wrap')
 if k in (1,5):ok=sorted(map(abs,obs))==sorted(map(abs,fids))
 elif k==6:ok=list(map(abs,obs))==list(map(abs,fids))and sum(r<0 for r in des)==nl
 else:ok=obs==fids and sum(r<0 for r in des)==nl
 if not ok:err.append('family')
 if k in (2,3,4):correct=des==rels
 elif k in (8,9):correct=max([0,*des])-min([0,*des])-n<=k-7
 else:correct=True
 if native!=correct:err.append('geometry')
 row=dict(oid=u,pid=p,aid=aid,rid=rid,kind=k,mode=md,bucket=bucket,mask=m,native=int(native),wrap=int(wrap),strand=st,positions=','.join(map(str,des)),coordinates=json.dumps(coords),errors=','.join(err))
 if err:diff.append(row)
 report.append(row)
write(d/'real_sample.tsv',report)
put(d/'real_differences.json',diff)
stats=collections.Counter(j['bucket']for j in report);print(now(),len(report),stats,len(diff),flush=True)
assert not diff and len(stats)==7 and len(set(j['kind']for j in report))==9
put(d/'ORACLE.json',dict(utc=now(),count=len(report),cases=stats,errors=len(diff),script=sha(__file__)))
