"""Look up a frozen anonymous key. Calls read-only sources; writes only under s6/exports."""
from atlas_svg import Chart,palette,zh
from common import *
import argparse,math
def decode(v,r,cls):
 items=[];k=r['kind'];cols=[]
 for i,z in enumerate(v):
  if not (r['mask']>>i)&1:continue
  pos=i-10 if i<10 else i-9
  assert z and abs(z) in names
  strand='→' if z>0 else '←'
  word=(f'{pos:+} 'if k in (2,3,4)else ''if k in (1,5)else '上游 'if pos<0 else '下游 ')+names[abs(z)]+(' '+strand if k not in(1,5,6)else '')
  items.append((pos,word));cols.append(dict(fid=abs(z),direction=strand,rel=pos,family_id=full[abs(z)]))
 items.append((0,zh.get(cls,'中心占位符')+' →'))
 suffix=['','窗口内单家族','定点单家族','双伙伴固定位置','连续片段','仅共现，不限先后','先后与所在侧','先后、所在侧与方向','总计至多插入 1 个 ORF','总计至多插入 2 个 ORF'][k]
 return ' / '.join(s for _,s in sorted(items))+' （'+suffix+'）',cols
def main(outdir,pid,shard=None,cls=None,pages='1'):
 global full,names
 where='pool' if shard else 'union'
 assert 0<pid<2**40 and (not shard or re.fullmatch(r'k[1-9]_[0-9]{1,2}',shard)) and (not cls or cls in zh)
 d=outdir/((shard or 'union')+'_'+str(pid)+'_'+(cls or 'all'));d.mkdir(exist_ok=True,parents=True)
 c=db(3,6);e=c.execute
 b='s2/union/' if not shard else 's2/pool/parts/'+shard+'_'
 uid='cid' if shard else 'wid';k='s3/resampling/assigned_ids.parquet'if shard else 's2/union/key.parquet'
 nq='query_id'if shard else 'center_query_id'
 pat=dicts(e(f"from '{b}patterns.parquet' where pid={pid}"))
 if not pat:raise KeyError('Outside the multiwindow catalog. Use read_window.py for singleton keys.')
 assert len(pat)==1
 z=pat[0]
 e(f"create table hits as select * from '{b}hits.parquet' where pid={pid}")
 count=e(f"select count(*),count(distinct {uid})from hits").fetchone()
 assert count==(z['n_embeddings'],z['n_windows'])
 tok=','.join(f'p{i}'for i in range(20))
 e(f"create table obs as select h.*,k.{nq} centre,[{tok}]v from hits h join '{k}' k using({uid}) join 's2/{where}/matrix.parquet'm using({uid})")
 rep=e(f"select v from obs where {uid}=? and mask=?",[z['rep'],z['mask']]).fetchone()[0]
 a=tuple(sorted(set([0]+[abs(t)for t in rep])))
 full={i:s for i,s in e(f"select fid,family_id from 's2/union/dict.parquet' where fid in {a}").fetchall()}
 names={i:(lab or '匿名家族')+' ['+full[i]+']'for i,lab in e(f"select fid,unanimous from 's5/members/families.parquet' where fid in {a}").fetchall()}
 title,toks=decode(rep,z,cls);write(d/'signature_example.tsv',toks)
 e("""create table allobs as select o.*,a.CA_class,a.mag_key,a.genus,a.study_id,a.full_window,a.GUNC_status,a.tree,a.branch from obs o left join 's4/atlas/loci.parquet' a on a.query_id=o.centre""")
 dump(c,f"select * exclude(v),coalesce(mag_key,split_part(centre,'_',1)) window_mag from allobs order by {uid},mask",d/'occurrences.tsv')
 # Full member identity recovered independently from positions. Background CA_class labels, when present on a role, designate the matched class.
 e("""create table positions as select o.centre,o.mask,o.pid,if(i<10,i-10,i-9) rel,abs(v[i+1])fid,if(v[i+1]>0,1,-1) orientation
 from obs o cross join range(20)t(i)where (mask&(1<<i))<>0""")
 assert e("select count(*)from positions").fetchone()[0]==len(toks)*count[0]
 if shard:
  e("""create table genes as select t.*,g.*exclude(fid),x.family_id from positions t join 's5/members/orf_map.parquet' j on t.centre=j.query_id join 's5/members/orf_map.parquet'g on j.mag_key=g.mag_key and j.contig=g.contig and g.ord0=j.ord0+t.rel*if(j.strand='+',1,-1) and g.fid=t.fid join 's2/union/dict.parquet'x on x.fid=t.fid""")
  dump(c,"""select distinct h.cid,w.query_id centre,r.*exclude(cid),g.target_id,g.mag_key,g.stratum,g.genus,g.study_id from hits h join 's3/resampling/assigned_ids.parquet'w using(cid)join 's3/resampling/roles.parquet'r using(cid) join 's3/resampling/groups.parquet'g on r.tid=g.tid order by r.tid,h.cid""",d/'roles.tsv')
  dump(c,f"""select a.*,c.stratum from 's3/resampling/support/{shard}_map.parquet' a join read_csv('s3/resampling/classes.tsv',header=true,delim='\t')c using(cls)where pid={pid}""",d/'eid.tsv')
  if cls:
   from armread import export
   for v in csv.DictReader((d/'eid.tsv').open(),delimiter='\t'):
    if v['stratum']==cls:export(shard,int(v['eid']),d/'arm_cells.tsv')
 else:
  e("""create table genes as select t.*,l.*exclude(center_query_id,relative_ORF,fid),x.family_id from positions t join 's5/members/local.parquet'l on l.center_query_id=t.centre and l.relative_ORF=t.rel and l.fid=t.fid join 's2/union/dict.parquet'x on t.fid=x.fid""")
  dump(c,"""select k.* from 's3/union/primary/class/membership.parquet' k semi join hits using(wid) order by stratum,target,t desc""",d/'primary_roles.tsv')
  dump(c,"""select k.*from 's2/union/index.parquet'k semi join hits using(wid)""",d/'original_roles.tsv')
  dump(c,f"from 's3/resampling/zeros/tested.parquet'where pid={pid}",d/'tests.tsv')
  dump(c,f"from 's5/functional/titles.parquet'where pid={pid}",d/'member_names.tsv')
  dump(c,f"from 's5/primary_names/part_*.parquet'where pid={pid}",d/'primary_names.tsv')
  inv=Path('s5/inventory/inventory.sql').read_text().strip().rstrip(';')
  dump(c,f"select * from ({inv}) where pid={pid}",d/'visibility.tsv')
 assert e("select count(*)from genes").fetchone()[0]==len(toks)*count[0]
 dump(c,"""select g.*,f.architecture,f.labels,f.positions_aa,f.accepted_ko,f.accepted_defs,f.prior_match from genes g left join 's5/functional/members.parquet'f using(aa_sha256) order by centre,mask,rel""",d/'matched_members.tsv')
 npage=math.ceil(count[0]/50)
 pgs=range(npage) if pages=='all'else [int(v)-1 for v in pages.split(',')]
 for j in pgs:
  assert 0<=j<npage
  records=dicts(e(f"from allobs order by CA_class,centre,mask limit 50 offset {50*j}"))
  s=Chart(1380,175+len(records)*28)
  s.txt(25,37,'匿名排列 '+str(pid)+'　/　'+(shard or 'union')+'　·　第 '+str(j+1)+' / '+str(npage)+' 页',23,bold=600)
  s.txt(25,69,f"共 {count[1]} 个窗口，{count[0]} 个嵌入。每行展示一个嵌入，同窗检验只计一次。按中心转录方向排列，短横线表示不可见。",15)
  s.txt(25,99,'实际中心位点',14);s.txt(199,99,'类型',14)
  for a in range(-10,11):s.txt(396+(a+10)*41,99,f'{a:+d}'if a else '中心',13,anchor='middle')
  s.txt(1270,99,'掩码',14)
  for i,r in enumerate(records):
   y=126+i*28
   if i%2==0:s.rect(18,y-13,1346,26,'#f0f5f5')
   s.txt(24,y+5,r['centre'],14,tip=str(r['branch']));s.txt(198,y+5,zh.get(r['CA_class'],'普通中心'),13)
   col=0
   for rel in range(-10,11):
    px=396+(rel+10)*41
    if not rel:s.arrow(px,y,1,'#bd522e','center');continue
    k=rel+10 if rel<0 else rel+9;t=r['v'][k]
    if not t:s.line(px-6,y,px+6,y);continue
    color='#bccdd3'
    if r['mask']&(1<<k):color=palette[col%len(palette)];col+=1
    s.arrow(px,y,1 if t>0 else -1,color,'F'+str(abs(t))+' '+str(names.get(abs(t),'')))
   s.txt(1270,y+4,str(r['mask']),13)
  s.txt(27,152+len(records)*28,'彩色为命中位置，橙红为中心。功能与序列摘要请见 matched_members.tsv。各类分母另见检验表。',14)
  s.save(d/('p%05d.svg'%(j+1)))
 put(d/'README.json',dict(utc=now(),dictionary=where,shard=shard,pattern=z,title=title,all_pages=npage,pages_requested=pages,unit='one row per embedding, deduplicate by role/wid for matched statistics; cls selects only the arm matrix; no filtering of raw occurrences. Core positions in non-fixed keys are examples. For background roles class names refer to the corresponding real target only.'))
 print(d,z,flush=True)
