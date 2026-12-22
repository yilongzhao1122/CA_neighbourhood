from core import *
import numpy as np
d=Path('scanner');d.mkdir(exist_ok=True)
cc=['g++','-std=c++14','-O3','-Wall','bin/arrange.cpp','-o','scanner/arrange']
subprocess.run(cc,check=True)
c=db(7,20);e=c.execute
def save(s,n):return sqlcopy(e,s,d/(n+'.parquet'))
ld='panel/layouts.parquet'
supp=[]
for pid,x,y in [(100000001,[-9,-8,-7],[__CA_FAMILY_001__,__CA_FAMILY_002__,__CA_FAMILY_003__]),(100000002,[-7,-6,-5,-4,-3,-2],[__CA_FAMILY_009__,__CA_FAMILY_022__,__CA_FAMILY_007__,__CA_FAMILY_007__,__CA_FAMILY_010__,__CA_FAMILY_023__])]:
 supp.append([pid,4,x,y])
for i,(u,v,pid)in enumerate(e("select f1,f2,pid from 'panel/sbt_variants.parquet'order by f1,f2").fetchall()):
 if pid=='NA':supp.append([100000010+i,3,[1,2],[u,v]])
e("create table custom(pid int,kind int,rels int[],signed_fid int[])")
c.executemany("insert into custom values(?,?,?,?)",supp)
save("""with t as (select distinct pid,kind,rel rel0,token from 'panel/controls/direct.parquet' anti join 'panel/layouts.parquet'using(pid))
select pid,kind,rels,signed_fid,'special' origin from custom union all
select pid,kind,[rel0],[token],'historical_or_direct' from t""",'additional')
save("""with aa as (select pid,kind,rels,signed_fid,'base' origin from 'panel/layouts.parquet' union all from 'scanner/additional.parquet')
select pid::int pid,kind::tinyint kind,rels::tinyint[] rels,signed_fid::int[] signed_fid,origin,(list_count(rels))::tinyint n, list_sum(list_transform(rels,x->if(x<0,1,0)))::tinyint nl,
list_sum(list_transform(rels,x->1::int<<(if(x<0,x+10,x+9))::int))::int mask from aa""",'library')
e("create table library as from 'scanner/library.parquet'")
assert e("select count(*)-count(distinct pid)from library").fetchone()[0]==0
idx=d/'keys.txt'
with idx.open('w',buffering=2**22)as f:
 z=e('from library')
 while True:
  rows=z.fetchmany(4000)
  if not rows:break
  f.writelines(f"{p} {k} {n} {m} "+' '.join(f"{i} {j}"for i,j in zip(x,y))+'\n' for p,k,x,y,o,n,l,m in rows)
# Reuse only existing hits. First six checks and an original positive sample per definition.
e("""create table tests as with a as (select m.kind,m.pid,w.wid,w.mask,coalesce(c.panel,'') panel from 'panel/positive.parquet'w join library m using(pid)
 left join 'panel/controls/panel_ids.parquet'c using(pid) where key_level='main')
 select distinct * from a where panel in ('C01','C02','C04','C07','C08','C09')
 union select * from a qualify row_number()over(partition by kind order by hash(pid,wid,mask))<=250""")
save("from tests",'expected')
e(f"""create table raw as select distinct t.wid,relative_ORF,token from '{B}/s2/union/tokens.parquet't semi join tests using(wid)""")
mat=e("select wid,"+','.join(f'coalesce(max(token)filter(where relative_ORF={x}),0)' for x in [*range(-10,0),*range(1,11)])+" from raw group by wid order by wid").fetchall()
assert len(mat)==e('select count(distinct wid)from tests').fetchone()[0]
out=subprocess.run(['scanner/arrange',str(idx),'qa'],input=np.array(mat,dtype='<i4').tobytes(),stdout=subprocess.PIPE,check=True)
found={tuple(map(int,i[:3]))for i in np.frombuffer(out.stdout,dtype='<i4').reshape(-1,4)}
check=[];miss=[]
for k in ('C01','C02','C04','C07','C08','C09')+tuple('kind'+str(i)for i in range(1,10)):
 qq=e("select distinct wid,pid,mask from tests where "+('panel=?' if k.startswith('C')else 'kind=?'),[k if k.startswith('C')else int(k[-1])]).fetchall()
 diff=[t for t in qq if t not in found];check.append(dict(group=k,expected=len(qq),recovered=len(qq)-len(diff),errors=len(diff)));miss+=diff
print(check)
write(d/'qa.tsv',check)
put(d/'mismatch.json',miss)
assert not miss,len(miss)
put(d/'INDEX.json',dict(utc=now(),layouts=e('select count(*)from library').fetchone()[0],expected=e('select count(*)from tests').fetchone()[0],source_windows=len(mat),missing=len(miss),sha=sha(idx),cpp=sha('bin/arrange.cpp'),build=cc))
