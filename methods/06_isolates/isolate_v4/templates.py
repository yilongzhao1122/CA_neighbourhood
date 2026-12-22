from core import *
import numpy as np
d=Path('scanner')
c=db(6,14);e=c.execute
# Retrieve stored anchor coordinates only. The C01 and C02 records draw on their original selected anchors.
e("""create table templ as
 select distinct pid::int pid,wid::int wid from 'panel/positive.parquet'
 union select pid,wid from 'panel/controls/direct_loci.parquet'where t=1
 union select pid,wid from 'panel/controls/c07.parquet' c join 'scanner/additional.parquet' k on k.signed_fid=[c.f1,c.f2] where k.pid>=100000010
 union select 100000001,wid from 'panel/positive.parquet'where pid=__CA_PATTERN_001__
 union select 100000002,wid from 'panel/positive.parquet'where pid=__CA_PATTERN_016__""")
e(f"""create table mm as select distinct t.wid::int wid,t.relative_ORF,t.fid*if(t.same_strand=1,1,-1) tok
 from '{B}/s5/members/local.parquet't semi join templ using(wid)""")
print(e("select count(*),count(distinct pid),count(distinct wid) from templ").fetchone())
print(e("select n,count(*) from (select wid,count(*) n from mm group by wid)group by n order by 1").fetchall())
k=e('select count(*)from (select distinct wid from templ anti join mm using(wid))').fetchone()[0]
assert not k,k
s="select wid,"+','.join(f'coalesce(max(tok)filter(where relative_ORF={x}),0)::int p{x+10}'for x in [*range(-10,0),*range(1,11)])+" from mm group by wid order by wid"
sqlcopy(e,s,d/'template_coordinates.parquet')
for n,q in [('contexts',s),('templates','select pid,wid from templ order by pid,wid')]:
 a=e(q).fetchnumpy();m=np.stack(list(a.values()),axis=1).astype('<i4')
 atomic(d/(n+'.bin'),m.tobytes());print(n,m.shape)
print(e("select origin,count(*) from 'scanner/library.parquet' anti join templ using(pid)group by 1").fetchall())
put(d/'templates.json',dict(utc=now(),sha={p.name:sha(p)for p in d.glob('*.bin')}))
