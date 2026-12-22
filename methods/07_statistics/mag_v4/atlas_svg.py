from branches import *
from html import escape as esc
from xml.etree import ElementTree as ET
import itertools
out=Path('s4/atlas')
dst=out/'svg';dst.mkdir(exist_ok=True)
palette=['#168178','#3174ae','#9070ae','#b9752d','#528f38','#8b4c65','#196d82']
zh={k:v['label'] for k,v in load('CA_context_v4/inputs/design.json')['existing_class_mapping'].items()}
titles={__CA_PATTERN_001__:'−9 磷酸盐转运系统通透酶样蛋白 →　−7 磷酸盐转运系统 ATP 结合蛋白样 →　CA 中心 →',
__CA_PATTERN_002__:'−9 支链氨基酸转运系统通透酶样蛋白 →　−7 ATP 结合蛋白样或苯乙酸辅酶 A 连接酶样蛋白 →　CA 中心 →',
__CA_PATTERN_003__:'−6 核苷转运系统通透酶样蛋白（K23536）←　−5 核苷转运系统通透酶样蛋白（K23535）←　CA 中心 →',
__CA_PATTERN_004__:'CA 中心 →　+1 未注释家族（__CA_FAMILY_013__）→　+2 钠依赖性神经递质转运蛋白家族同源物 →',
__CA_PATTERN_005__:'−3 核酮糖二磷酸羧化酶大亚基样蛋白　β-CA →　+3 细菌微区室壳蛋白样',
__CA_PATTERN_006__:'−1 酰基辅酶 A 脱氢酶样蛋白　β-CA →　+1 异柠檬酸脱氢酶激酶／磷酸酶样蛋白',
__CA_PATTERN_008__:'−5 匿名家族 F__CA_FAMILY_007__ →　−4 匿名家族 F__CA_FAMILY_007__ →　β-CA →　｜　常见硝酸盐还原酶样大、小亚基，按位置分别核对'}
def shr(s,n):return s if len(s)<=n else s[:n-1]+'…'
class Chart:
 def __init__(self,w,h):
  self.el=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" font-family="Microsoft YaHei, Noto Sans CJK SC, Arial, sans-serif"><rect width="100%" height="100%" fill="white"/>']
 def txt(self,x,y,t,size=14,color='#1b3649',bold=400,anchor='start',tip=''):
  tip='<title>'+esc(str(tip))+'</title>' if tip else ''
  self.el.append(f'<text x="{x}" y="{y}" fill="{color}" font-size="{size}" font-weight="{bold}" text-anchor="{anchor}">{tip}{esc(str(t))}</text>')
 def line(self,x,y,r,s,color='#617780',w=1):
  self.el.append(f'<line x1="{x}" x2="{r}" y1="{y}" y2="{s}" stroke="{color}" stroke-width="{w}"/>')
 def rect(self,x,y,w,h,color):self.el.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{color}"/>')
 def spot(self,x,y,tip):
  self.el.append(f'<circle cx="{x}" cy="{y}" r="3.4" fill="#196e6c"><title>{esc(tip)}</title></circle>')
 def arrow(self,x,y,d,col,tip):
  a,b=x-13*d,x+13*d;h=6
  self.el.append(f'<polygon points="{a},{y-h} {b-6*d},{y-h} {b},{y} {b-6*d},{y+h} {a},{y+h}" fill="{col}"><title>{esc(str(tip))}</title></polygon>')
 def save(self,f):
  s=''.join(self.el)+'</svg>';ET.fromstring(s);atomic(f,s)
def tid(v):return v.name
def support(q):
 a,b=sup(q);return f'SH-aLRT {a:g}% / UFBoot {b:g}%'
def draw(g,kind,pid,f,head,mode='CA',name=None):
 tr=Phylo.read(f,'newick');tr.ladderize()
 tiplist=tr.get_terminals()
 if name is None:name=kind+'_'+g+'_'+str(pid)
 spec=layouts[pid];req=spec['mask']
 pos={u for u, in e("select wid from 's4/atlas/support.parquet'where pid=?",[pid]).fetchall()}
 subset={q.name for q in tiplist}
 groups=collections.defaultdict(list)
 if mode=='CA':
  for u in subset:
   groups[u].extend(leaves.get((g,u),[]))
 elif mode=='partner':
  for row in tsv(f.parent/'loci.tsv'):
   if row['leaf']in subset and row['target'] in loc:groups[row['leaf']].append(loc[row['target']])
 elif mode=='Nar':
  for row in tsv(f.parent/'loci.tsv'):
   if row['leaf']in subset:groups[row['leaf']].append(loc[row['query_id']])
 elif mode=='NarCA':
  for row in tsv('s5/nar/focal.tsv'):
   if row['leaf']in subset:groups[row['leaf']].append(loc[row['query_id']])
 for k,h in groups.items():groups[k]=list({r['query_id']:r for r in h}.values())
 def call(r):return int(r['wid']in pos)if r['l']>=spec['need_l'] and r['r']>=spec['need_r'] else None
 # Backbone figures annotate actual backbone tips only. No artificial query subclades.
 reps={k:min(h,key=lambda x:(not x['full_window'],not x['paired'],H('atlas|'+x['query_id'])))for k,h in groups.items()if h}
 dp=tr.depths();mx=max(dp.values());assert mx>0
 step=28;Y=222;L=32;R=359;start=715;dx=32;W=1610
 def xx(j):return start+dx*(j+10)
 def xp(q):return L+dp[q]*(R-L)/mx
 yp={q:Y+step*i for i,q in enumerate(tiplist)}
 for node in tr.get_nonterminals(order='postorder'):yp[node]=(yp[node.clades[0]]+yp[node.clades[-1]])/2
 total=len(tiplist);hh=Y+step*total+69
 chart=Chart(W,hh);T=chart.txt
 chart.rect(0,0,W,9,'#18695f')
 T(30,49,head,26,bold=700)
 T(32,85,shr(titles.get(pid,shortlabels[pid]),116),17,'#204157',500,tip=shortlabels[pid])
 T(32,116,f'排列 {pid}    |    共 {total} 个树端，展示 {len(reps)} 个环境代表窗。每叶优先展示完整、配对窗口，随后按固定哈希选取。右栏给该叶全部已映射位点的命中／可见数。',15)
 T(32,145,'树端只展示实际序列，分叉处的绿点表示 SH-aLRT ≥80% 且 UFBoot ≥95%。按无根树读图。分支长度为每位点替换数。基因按转录方向排列，等宽不代表物理距离。',14,'#4c6772')
 for k,(col,t)in enumerate([('#be4933','CA 中心'),('#168178','指定位置一'),('#3174ae','指定位置二'),('#899c6b','其他位置同簇'),('#bdcbd0','其他邻居'),('#677b86','短横线表示不可见')]):
  x=35+k*185
  if k==5:chart.line(x-6,171,x+12,171,col,2)
  else:chart.arrow(x,171,1,col,'')
  T(x+20,176,t,14)
 T(1214,176,'M 表示移动标志，P 表示部分 ORF',14)
 for x,t in [(32,'拓扑与支持'),(371,'实际中心位点'),(518,'属'),(648,'组'),(1388,'命中／可见'),(1484,'项目')]:T(x,201,t,13,'#45606c',600)
 for j in range(-10,11):T(xx(j),201,f'{j:+d}' if j else 'CA',13,'#345663',600,'middle')
 base={};core=sorted(reqs[pid]);family={z[2]for z in core}
 for idx,node in enumerate(tiplist):
  y=yp[node];u=node.name;r=reps.get(u)
  if idx%2==0:chart.rect(361,y-13,W-374,26,'#f5f8f9')
  chart.line(xp(node),y,R+3,y,'#c4d1d6',.8)
  meta=refs.get((g,u))
  if not r:
   T(371,y+5,'参考  '+str(meta['parent'] if meta else u)+'   ·   '+str(meta['role']if meta else '无对应窗口'),13,'#965728',500,tip=u)
   assert meta,(name,u)
   continue
  key=r['query_id'];m=matrix[r['wid']];obs=[call(s)for s in groups[u]];n=sum(v!=None for v in obs);p=obs.count(1)
  stat='NA' if not n else f'{p}/{n}'
  label=call(r);gen=(r['genus']or '未定').removeprefix('g__');cls=r['CA_class'];proj=r['study_id'] or '未登记'
  if p:chart.rect(360,y-11,4,22,'#138276')
  T(370,y+5,key,14,'#173e51',600 if label else 400,tip=u+' / '+r['aa_sha256'])
  T(520,y+5,shr(gen,15),13,tip=gen+' / '+str(r['phylum']))
  T(663,y+5,abbr[cls],14,'#1e5063',600,'middle',zh[cls])
  chart.line(xx(-10)-13,y,xx(10)+13,y,'#d4dcde',1)
  for j in range(-10,11):
   if j==0:chart.arrow(xx(j),y,1,'#be4933',zh[cls]);continue
   token=m[j+10 if j<0 else j+9]
   if not token:chart.line(xx(j)-6,y,xx(j)+6,y,'#677b86',1.5);continue
   fid=abs(token);ori=1 if token>0 else -1;item=(j,ori,fid)
   col=palette[core.index(item)%len(palette)] if item in core else '#899c6b' if fid in family else '#bdcbd0'
   chart.arrow(xx(j),y,ori,col,f'{key}   {j:+d}   F{fid}   '+('同向' if ori>0 else '反向'))
  T(1418,y+5,stat,14,'#115b58'if p else '#536b78',600 if p else 400,'middle',f'{len(obs)-n} NA, representative={label}')
  T(1466,y+5,('M' if r['mobile_n'] else '')+('P'if r['partial_n']else ''),12,'#9c4d36',600,'middle')
  T(1483,y+5,shr(proj,14),12,'#405c6a',tip=proj)
  records.append(dict(panel=name,tree=g,pid=pid,row=idx+1,leaf=u,example=key,example_hit=label,all_loci=len(obs),observable=n,positive=p,unseen=len(obs)-n,genus=gen,project=proj))
 for q in tr.get_nonterminals():
  chart.line(xp(q),yp[q.clades[0]],xp(q),yp[q.clades[-1]],'#4e6874',1.05)
  for child in q.clades:
   chart.line(xp(q),yp[child],xp(child),yp[child],'#4e6874',1.1)
   if not child.is_terminal() and strong(child):chart.spot(xp(child),yp[child],support(child))
 scale=10**math.floor(math.log10(mx/3));sc=scale*(R-L)/mx
 chart.line(L,hh-53,L+sc,hh-53,'#254757',2);T(L+sc+12,hh-48,f'{scale:g} 替换／位点',13)
 T(370,hh-48,'叶上有混合状态时请看右栏实际分母。未进入骨架的放置记录在 leaves.parquet。特定位置和方向不同的同簇成员不计为精确命中。',14)
 T(370,hh-23,'F 编号只在本轮词典内有效，完整序列簇标识见 panel_keys.tsv。图中符号对应组名见图册首页。',14,'#546e79')
 chart.save(dst/(name+'.svg'))
 panels.append(dict(panel=name,group=g,kind=kind,pid=pid,tips=total,displayed_windows=len(reps),leaf_loci=sum(len(h)for h in groups.values()),heading=head,interpretation=titles.get(pid,shortlabels[pid]),full_title=longlabels[pid],source=str(f),tree_sha=digest(f)))
 print(now(),name,total,flush=True)
def inputs():
 global layouts,leaves,loc,matrix,refs,reqs,shortlabels,longlabels
 ps=tuple(sorted(chosen))
 layouts={r['pid']:r for r in dicts(e(f"from '{out}/layouts.parquet'where pid in {ps}"))}
 reqs=collections.defaultdict(list)
 for p,r,v,u in e(f"select pid,rel,orientation,fid from 's5/fixed/tokens.parquet' where pid in {ps}").fetchall():reqs[p].append((r,v,u))
 longlabels={};shortlabels={}
 for p,k,n in e(f"select pid,stratum,full_arrangement from 's5/functional/titles.parquet' where t=1 and pid in {ps} order by stratum").fetchall():
  longlabels[p]=(longlabels[p]+'　｜　' if p in longlabels else '')+n
  shortlabels[p]=re.sub(r'\[[0-9a-f]{64}\]','',n)
 # Titles for the generic backbone examples retain the group's CA name and show actual positions.
 for p in chosen:
  if p not in titles:
   shortlabels[p]=re.sub(r'\[[0-9a-f]{64}\]','',longlabels[p])
 leaves=collections.defaultdict(list);loc={}
 for t in dicts(e(f"""select tree,leaf,query_id,genus,phylum,CA_class,study_id,wid,paired,full_window,aa_sha256,l,r,mobile_n,partial_n from '{out}/leaves.parquet'""")):
  leaves[t['tree'],t['leaf']].append(t);loc[t['query_id']]=t
 refs={(r['tree'],r['leaf']):r for r in tsv('s4/references.tsv')if r['status']=='included'}
 matrix={v[0]:v[1:] for v in e("from 's2/union/matrix.parquet'").fetchall()}
abbr=dict(alpha='α',beta='β',gamma='γ',HHQ='HHQ',zeta='ζ',delta='δ',theta_LCIB='θ',iota_MICAH='ι-M',iota_LCIP='ι-L')
if __name__=='__main__':
 c=db(3,8);e=c.execute
 back=dict(alpha_HHQ=__CA_PATTERN_011__,beta=__CA_PATTERN_006__,CsoSCA=__CA_PATTERN_005__,delta=__CA_PATTERN_012__,iota_MICAH=5342264,iota_LCIP=__CA_PATTERN_013__,zeta=__CA_PATTERN_014__,theta=__CA_PATTERN_015__,gamma=__CA_PATTERN_009__)
 labels=dict(alpha_HHQ='α-CA 与 η-CA 样（HHQ 位点型）',beta='β-CA',CsoSCA='β-CA（CsoSCA 子型）',delta=zh['delta'],gamma=zh['gamma'],zeta=zh['zeta'],theta=zh['theta_LCIB'],iota_LCIP=zh['iota_LCIP'],iota_MICAH=zh['iota_MICAH'])
 panels=[];records=[];chosen=set(back.values())|set(titles);inputs()
 for g,p in back.items():draw(g,'backbone',p,root/g/'core50.treefile',labels[g]+'   /   分域骨架与实测邻域')
 for group in sorted((root/'local_cases').glob('*/core50.treefile')):
  g=group.parent.name
  for p in sorted({int(q['pid'])for q in tsv(group.parent/'leaves.tsv')if q['y']=='1'}):
   draw(g,'local',p,group,labels[g]+'   /   实际序列和近缘反例')
 for group in sorted((root/'partners').glob('*/core50.treefile')):
  g=group.parent.name;p,rel=map(int,g.split('_'))
  draw(g,'partner',p,group,f'邻居同源区   /   位置 {rel:+d}   ·   与原 CA 位点的对应关系','partner')
 for f,t in [('panels',panels),('rows',records)]:write(out/(f+'.tsv'),t)
 dump(c,f"""select t.pid,t.rel,t.orientation,t.fid,d.family_id from 's5/fixed/tokens.parquet't join 's2/union/dict.parquet'd using(fid) where t.pid in {tuple(chosen)} order by 1,2""",out/'panel_keys.tsv')
 put(out/'PANELS.json',dict(utc=now(),figures=len(panels),rows=len(records),scope='Full actual tips. Base panels show class examples selected for frequency, with CsoSCA separate. Post-hoc local trees and neighbors show all tips. Compound classes share reference domains where appropriate. No placement shown as an independent supported query clade.'))
