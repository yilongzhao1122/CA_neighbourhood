from base import *
import fcntl
J=B/'independent_checks_20261215'
lock=open(J/'geometry.lock','a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
assert (J/'GEOMETRY_FOLLOWUP_CN.md').exists() and not (J/'GEOMETRY_DONE.json').exists()
c=db(4);e=c.execute
e(f"""create table a as select v.shard,v.query_id,v.aa_sha256,v.mag_key,v.sites,v.extra_competing,v.strict_context,v.r70,v.r90,v.full_window,g.flip_block,g.clear_other_flags,g.positive_after,g.comp_after,coalesce(g.flip_both,false) flip_both from 'deliverables/anchors_v3.parquet' v
 left join '{J}/gamma_members.parquet' g using(shard,query_id,aa_sha256)
 where v.lane='gamma' and (v.strict_context or g.flip_both)""")
assert e("select count(*),countif(strict_context),countif(flip_both) from a").fetchone()==(7623,3436,4187)
roles={r['id']:r['role']for r in rows('gamma/roles_WT.tsv')}
src=[r for r in rows('deliverables/source_blocked.tsv')if r['lane']=='gamma']
unit={r['id']:r['held_block']for r in src}
rmt={k:set()for k in sorted(set(unit.values()))}
for r in src:rmt[unit[r['id']]].update(filter(bool,r['removed_templates'].split('|')))
assert sum(len(v)for v in rmt.values())==6
data=e("select distinct aa_sha256,sites,extra_competing,strict_context,flip_block,positive_after,comp_after from a").fetchall()
todo={r[0]:r[1:]for r in data};assert len(todo)==len(data)
def test(g,remove,sites):
 d=collections.defaultdict(list)
 for j,z in g.items():
  if j not in remove and z[2]>=100 and z[3]>=60 and z[5].startswith('HHH:'):d[z[5][4:]].append(j)
 hit=d.get(sites,[])
 return len(hit)>=3 and len(set(hit)-{'9QEV'})>=2 and len(d)==1,len(hit)
def derive():
 for v,wt in zip(rows('gamma/comparisons.tsv'),rows('gamma/cad_WT.tsv'),strict=True):
  k=v['aa_sha256'];assert k==wt['id']
  if k not in todo:continue
  sites,y,strict,focus,p0,c0=todo.pop(k)
  d=json.loads(v['panel']);d['CAD']=[float(wt['identity']),float(wt['coverage']),int(wt['span']),int(wt['score'])]
  g=json.loads(v['geometry']);p={};n={}
  for j,(pid,cov,span,score)in d.items():
   if span<70 or score<50:continue
   if roles[j]=='pos'and pid>=.4 and cov>=.8:p[j]=score
   if roles[j]in ('nd','other'):n[j]=score
  if y:n['YrdA']=int(y)
  if strict:assert test(g,set(),sites)[0] and max(p.values())*10>=11*max(n.values(),default=0)
  for block in (list(rmt) if strict else [focus]):
   remain={j:t for j,t in p.items()if unit[j]!=block}
   comp=max((t for j,t in n.items()if unit[j]!=block),default=0);ps=max(remain.values(),default=0)
   support=sorted(j for j,t in remain.items()if t*10>=comp*11)
   sb=sorted({unit[j]for j in support})
   geo,votes=test(g,rmt[block],sites)
   if not strict:assert support and (ps,comp)==(p0,c0)
   yield dict(aa_sha256=k,removed=block,geometry=geo,template_votes=votes,margin_ok=bool(support),joint=geo and bool(support),support_blocks=len(sb),retained_groups='|'.join(sb),retained_parents='|'.join(support))
 assert len(todo)==0
if not (J/'geometry.tsv').exists():
 tab(J/'geometry.tmp',derive());(J/'geometry.tmp').replace(J/'geometry.tsv')
e(f"""create table g as select * from a join read_csv_auto('{J}/geometry.tsv',header=true,delim='\t',sample_size=-1) using(aa_sha256)""")
assert e("select count(*) from g").fetchone()[0]==3436*len(rmt)+4187
e("""create table sg as select shard,query_id,strict_context,mag_key,aa_sha256,clear_other_flags,r70,r90,full_window,flip_block,
 bool_and(joint) robust,bool_and(geometry) stable_geo,bool_and(margin_ok) stable_margin,min(support_blocks) min_support_blocks,min(template_votes) min_template_votes,
 string_agg(removed,'|' order by removed) filter(where not geometry) fail_geometry,string_agg(removed,'|' order by removed) filter(where not margin_ok) fail_margin from g group by all""")
assert e("select count(*),count(distinct (shard,query_id)) from sg").fetchone()==(7623,7623)
dump(c,"select * from g order by shard,query_id,removed",str(J/'gamma_geometry_long.parquet'))
dump(c,"select * from sg order by shard,query_id",str(J/'gamma_geometry_loci.parquet'))
dump(c,"""select strict_context,removed,count(*) loci,countif(geometry) geometry_pass,countif(margin_ok) margin_pass,countif(joint) joint_pass,countif(clear_other_flags and joint) clear_joint,countif(clear_other_flags and joint and support_blocks>=2) multi_clear_joint,countif(clear_other_flags and joint and support_blocks>=2 and r70 and full_window) multi_70 from g group by all order by 1 desc,2""",str(J/'geometry_by_group.tsv'))
dump(c,"""select strict_context,clear_other_flags,stable_geo,stable_margin,robust,count(*) loci,count(distinct aa_sha256) aa,count(distinct mag_key) mags,countif(r70 and full_window) w70,countif(r90 and full_window) w90,countif(min_support_blocks>=2) multi from sg group by all order by 1 desc,2 desc,5 desc""",str(J/'geometry_summary.tsv'))
res=e("""select countif(strict_context and robust) core_all,countif(not strict_context and robust) still_pass,countif(clear_other_flags and robust) clear_all,countif(clear_other_flags and robust and min_support_blocks>=2) multi_clear_all from sg""")
put(J/'GEOMETRY_DONE.json',dict(utc=now(),**dict(zip([x[0]for x in res.description],res.fetchone())),row_count=7623,distinct_aa=len(data),templates_removed={k:sorted(v)for k,v in rmt.items()},followup=True,release_changed=False))
print((J/'GEOMETRY_DONE.json').read_text())
