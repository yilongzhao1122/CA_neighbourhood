from domain import *
from collections import defaultdict
import numpy as np
o=Path('s6/next/seven');o.mkdir(exist_ok=True,parents=True)
c=db(4,7);e=c.execute
mols={};aud={};pool={}
for r in ['s5/regions','s5/nar/regions']:
 for a in tsv(r+'/audit.tsv'):aud[a['query_id']]=a
 for a in dicts(e(f"from '{r}/contexts.parquet'")):
  if a['rel']==0:assert a['anchor']==a['query_id']
  key=(a['anchor'],a['rel'])
  if key in mols:assert mols[key]==a
  mols[key]=a
terms=tsv('s4/local_cases/analysis/terminal_cases.tsv')
neg={(int(r['pid']),r['query_id']):r['neg_in_split'] or r['neg_outside_split'] for r in terms if r['mask']=='core50'}
other=defaultdict(list)
for r in tsv('s5/regions/closest_other.tsv'):
 other[int(r['pid']),r['carrier']].append(r['comparator'])
spec=defaultdict(list)
pids=tuple(int(r['pid'])for r in tsv('s5/nar/check/seven_by_side.tsv'))
assert len(pids)==20
for p,rel,ori,fid,fam in e(f"""select t.pid,t.rel,t.orientation,t.fid,d.family_id from 's5/fixed/tokens.parquet' t join 's2/union/dict.parquet' d using(fid)
 where t.pid in {pids} order by 1,2""").fetchall():spec[p].append((rel,ori,fid,fam))
asm=tuple(aud)
rows=dicts(e(f"""select s.pid,1 as y,k.* from 's4/atlas/support.parquet's join 's4/atlas/loci.parquet'k using(query_id)where s.pid in {pids} and s.query_id in {asm} and s.query_id in (select query_id from read_csv('s5/nar/focal.tsv',header=true,delim='\t')) order by s.pid,s.CA_class,k.query_id"""))
domain=defaultdict(list)
for r in dicts(e(f"""select * from 's4/domain_map.parquet' where query_id in {asm} order by query_id,start_aa,end_aa""")):domain[r['query_id']].append(r)
fg=tsv('s5/nar/focal.tsv')
msa=fa('s5/nar/CA/core50.afa')
mat={k:np.array(list(s))for k,s in msa.items()}
nt={r['query_id']:r['leaf']for r in fg}
arr={(r['query_id'],int(r['relative_ORF'])):r for r in tsv('s5/nar/members.tsv')}
all_pos=defaultdict(set)
for r in rows:all_pos[r['pid']].add(r['query_id'])
for p in sorted(pids):
 for q in sorted(all_pos[p]):
  if q not in nt:continue
  a=mat[nt[q]]
  z=[]
  for u,k in nt.items():
   if u.split('_')[0]==q.split('_')[0]or u in all_pos[p]:continue
   b=mat[k];x=(a!='-')&(b!='-')&(a!='X')&(b!='X')
   if x.sum()<.6*max((a!='-').sum(),(b!='-').sum()):continue
   z.append((-((a==b)&x).sum()/x.sum(),-x.sum(),u))
  if z:neg[p,q]=min(z)[2]
labels={k:v['label']for k,v in load('CA_context_v4/inputs/design.json')['existing_class_mapping'].items()}
targets=[];manifest=[];sequences={}
anno={r['aa_sha256']:r for r in dicts(e(f"""select aa_sha256,accepted_ko,accepted_defs,labels,positions_aa from 's5/functional/members.parquet' semi join (select aa_sha256 from 's5/regions/contexts.parquet'union all select aa_sha256 from 's5/nar/regions/contexts.parquet') using(aa_sha256)"""))}
stud=defaultdict(set)
for r in rows:
 if r['study_id']:stud[r['pid'],r['CA_class']].add(r['study_id'])
for r in rows:
 q=r['query_id'];p=r['pid'];a=aud[q];cls=r['CA_class'];mag=r['mag_key']
 rs=sorted([0]+[z[0]for z in spec[p]]);ic=rs.index(0)
 partners=[];parts=[];orient=[];label=[]
 common=dict(module_id=p,center_query_ids=q)
 reason={__CA_PATTERN_001__:'跨类位置相同及近缘反例，核对长侧翼',__CA_PATTERN_002__:'跨类携带和成员注释歧义',__CA_PATTERN_003__:'反向核苷转运系统同源伙伴，正例稀少',__CA_PATTERN_004__:'同一 α 同源树内 HHH 和 HHQ 的近缘比较',__CA_PATTERN_005__:'微区室相关已知系统参照',__CA_PATTERN_006__:'高频 β-CA 两侧不同代谢酶组合的参照'}.get(p,'七个位置的匿名家族全部固定，另查硝酸盐还原系统及邻近折叠酶样域是否保持')
 for j in rs:
  g=mols[q,j];name=g['query_id'];h=g['aa_sha256'];assert H(g['sequence'])==h
  sequences[name+'|'+h]=g['sequence']
  direction=('→'if g['strand']==r['strand'] else '←')
  if j:
   rel,ori,fid,fam=next(z for z in spec[p]if z[0]==j)
   assert fid==g['fid'] and (ori==1)==(direction=='→')
   ai=arr.get((q,j),anno.get(h,{}))
   val=lambda k:ai.get(k)if ai.get(k) not in [None,'NA','']else None
   ko=val('accepted_ko');pf=val('positions_aa')
   title=(ko+' '+(val('accepted_defs')or '')+' 同源注释')if ko and '|'not in ko else (val('labels')+' 域架构'if val('labels') else '未注释家族')
   title+=' ['+fam+']'
   partners.append(name);bounds=pf or '未定域，保留全长'
  else:
   title=labels[cls];fam='CA';ko=None
   bounds='|'.join(str(t['model'])+'['+str(t['start_aa'])+'-'+str(t['end_aa'])+']'for t in domain[q])
  label.append((f'{j:+d} ' if j else '')+title+' '+direction)
  orient.append(direction)
  manifest.append(dict(**common,role='center' if not j else 'partner',relative_ORF=j,orientation=direction,query_id=name,mag_key=mag,contig=g['contig'],cds_1based_start=g['cds_from'],cds_1based_end=g['cds_to'],strand=g['strand'],partial=g['partial'],aa_sha256=h,aa_length=g['aa_len'],family_id=fam,domain_evidence=bounds,accepted_ko=ko,display_name=title))
  if j==0:ca_bounds=bounds
 missing='左右均完整'if r['full_window']else '短窗，完整范围待外查'
 flag=f"{missing} | GUNC={r['GUNC_status']} | MGE={int(r['mobile_n'])} | partial={a['truncated']} | edge_bp={a['edge_bp']} | N={a['unknown_bases']} | translation_check={a['translation_differences']} | header_cov={a['coverage_header']} | spanning_reads=NA"
 counter=','.join(t for t in ([neg.get((p,q))]+other[p,q])if t)or 'NA'
 targets.append(dict(module_id=p,priority_reason=reason,center_class=labels[cls],center_query_ids=q,center_domain_bounds=ca_bounds,partner_query_ids=','.join(partners),family_manifest_path='family_manifest.tsv',expected_order=' / '.join(label),orientations=' '.join(orient),insertions_allowed='精确位置 0；另查核心间总计 1 或 2 个非核心 ORF，分表，不并入精确命中',region_bounds=r['contig']+':'+str(a['left_nt'])+'-'+str(a['right_nt'])+' ('+r['strand']+')',near_counterexamples=counter,independent_sources='本行登记项目 '+(r['study_id']or '未知')+'，清单该组不同登记项目 '+str(len(stud[p,cls]))+'，独立采样未证实',assembly_flags=flag,search_version='CA4_20261215_1512Z_query_seven_v1',deferred='yes',query_flank='±10 ORF；同一复制子；不足按可见性判定',mag_key=mag,group_code=cls,subgroup=r['CA_subgroup'],branch=r['branch']or 'NA',source_fasta_sha=a['source_sha'],nearest_method='在 212 个复核位点中按局部比对共同残基一致率取另一 MAG 的该七位置阴性，阴性可能有不同亚型'))
write(o/'external_queue.tsv',targets);write(o/'family_manifest.tsv',manifest)
writefa(o/'query.faa',sorted(sequences.items()))
readback=fa(o/'query.faa')
assert all(H(v)==k.split('|')[-1] for k,v in readback.items())and len(sequences)==len(readback)
assert len({(x['module_id'],x['center_query_ids'])for x in targets})==len(targets)
dump(c,"""select module_id,center_class,count(*) query_records,count(distinct mag_key) mags,count(distinct subgroup) subgroups,countif(near_counterexamples='NA')without_counter from read_csv('s6/next/seven/external_queue.tsv',header=true,delim='\t',all_varchar=true)group by 1,2 order by 1,2""",o/'summary.tsv')
put(o/'DONE.json',dict(utc=now(),n=len(targets),sequences=len(sequences),loci=len({t['center_query_ids']for t in targets}),members=len(manifest),no_counter=sum(t['near_counterexamples']=='NA'for t in targets),sha={f.name:digest(f) for f in o.iterdir()if f.suffix in ('.tsv','.faa')},status='deferred query design only; no isolate database queried, no sequences uploaded. All reviewed MAG positives for the 20 exact seven-position keys selected for verification. Terminal branch NA not pooled.'))
