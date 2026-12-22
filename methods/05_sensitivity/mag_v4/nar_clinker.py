from common import *
from ca_tree import tsv
from Bio import SeqIO
from concurrent.futures import ThreadPoolExecutor
d=Path('s5/nar/regions');o=d/'clinker';o.mkdir(exist_ok=True)
env=Path('__CA_CLINKER_ENVIRONMENTS__/mag_mining/bin')
c=db(1,3);e=c.execute
# Deterministic representatives stratified by orientation/spacing among matched MAGs, include noncarriers from index branch.
cases=e("""select query_id from read_csv('s5/nar/motif.tsv',delim='\t',header=true) where
(a=1 and hit=1 and "group" in ('KKGHJI·β','未见完整同向四亚基架构')) or
(a=1 and hit=0 and "group" in ('KKGHJIβ','KKGHJI··β','未见完整同向四亚基架构')) or
(a=0 and hit=1 and "group" in ('KKGHJI·β','KGHJI··β'))
qualify row_number()over(partition by a,hit,"group"order by sha256('nar|'||query_id))<=2 order by a desc,hit desc,"group",query_id""").fetchall()
book={__CA_PATTERN_008__:[z[0]for z in cases]};selected=[dict(pid=__CA_PATTERN_008__,query_id=q)for q in book[__CA_PATTERN_008__]]
assert len(selected)>=10
write(o/'cases.tsv',selected)
dump(c,f"""select a.pid,a.query_id as window_center,q.query_id,q.rel,q.fid,q.aa_sha256,q.center_strand=q.strand as same_direction,t.rel is not null as member,q.rel=0 as slot
 from read_csv('{o}/cases.tsv',delim='\t',header=true)a join '{d}/contexts.parquet' q on a.query_id=q.anchor left join 's5/fixed/tokens.parquet' t on a.pid=t.pid and t.rel=q.rel and q.fid=t.fid and t.orientation=if(q.center_strand=q.strand,1,-1) order by 1,2,4""",o/'features.tsv')
c.close()
def one(pid):
 folder=o/str(pid);folder.mkdir(exist_ok=True)
 flag=folder/'DONE.json'
 if flag.exists():return load(flag)
 inputs=[str(d/'gbk'/(k+'.gbk'))for k in book[pid]]
 cmd=[str(env/'clinker'),*inputs,'-j','2','-i','0.3','-s',str(folder/'session.json'),'-p',str(folder/'index.html'),'-o',str(folder/'alignments.tsv'),'-dl','\t','-dc','6','-ufo']
 print(now(),pid,cmd,flush=True)
 assert not (folder/'session.json').exists()
 with (folder/'native.log').open('w') as f:
  subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,check=True,env=dict(os.environ,PATH=str(env)+':'+os.environ['PATH'],MPLCONFIGDIR=str(N/'tmp')))
 obj=load(folder/'session.json')
 assert obj and (folder/'index.html').stat().st_size>500
 m=dict(utc=now(),pid=pid,cmd=cmd,inputs={k:digest(k)for k in inputs},sha={k:digest(folder/k) for k in ['session.json','alignments.tsv','index.html']},version='0.0.31')
 put(flag,m);return m
res=[one(__CA_PATTERN_008__)]
put(o/'DONE.json',dict(utc=now(),n=len(res),regions=len(selected),pids=list(book)))


from common import *
from ca_tree import tsv
from Bio import SeqIO
import itertools,statistics
d=Path('s5/nar/regions');x=d/'clinker'
m=load(x/'DONE.json')
allrows=[];summary=[];qa=[];case={};rel={}
for r in tsv(x/'features.tsv'):
 rel[int(r['pid']),r['window_center'],r['query_id']]=r
for pid in m['pids']:
 f=x/str(pid)
 j=load(f/'session.json')
 for l in j['loci'].values():
  q=l['name'];gs=[j['genes'][u] for u in l['genes']]
  rec=SeqIO.read(d/'gbk'/(q+'.gbk'),'genbank')
  assert len(gs)==len(rec.features)
  for a,b in zip(gs,rec.features):
   name=b.qualifiers['locus_tag'][0]
   assert a['label']==name and a['start']==int(b.location.start) and a['end']==int(b.location.end),(a['label'],name,a['start'],a['end'],b.location)
  assert any(g['label']==q for g in gs)
  qa.append(dict(pid=pid,query_id=q,features=len(gs),registered_center=1,core_genes=sum(rel[pid,q,g['label']]['member']=='true'for g in gs)))
 pairs={}
 for ln in (f/'alignments.tsv').read_text().splitlines():
  if ' vs ' in ln:
   a,b=ln.split(' vs ');pairs[a,b]=[];continue
  if '\t'not in ln or ln.startswith('Query'):continue
  g,h,ide,sim=ln.split('\t')[:4]
  u=rel[pid,a,g];v=rel[pid,b,h]
  item=dict(pid=pid,a=a,b=b,g=g,h=h,rel1=int(u['rel']),rel2=int(v['rel']),identity=float(ide),similarity=float(sim),
  aligned_position=int(u['rel']==v['rel']),same_family=int(u['fid']==v['fid'] and u['fid']!='NA'),same_orientation=int(u['same_direction']==v['same_direction']),core_match=int(u['member']==v['member']=='true'))
  pairs[a,b].append(item);allrows.append(item)
 assert len(pairs)==len(j['loci'])*(len(j['loci'])-1)//2,(pid,len(pairs),len(j['loci']))
 for (a,b),z in pairs.items():
  flank=[r for r in z if r['aligned_position'] and r['rel1']!=0 and r['same_orientation']]
  ident=[r['identity']for r in flank]
  summary.append(dict(pid=pid,a=a,b=b,links=len(z),flank_matched=len(flank),same_family=sum(r['same_family']for r in flank),partner_links=sum(r['core_match']for r in flank),slot_linked=sum(r['rel1']==r['rel2']==0 for r in z),mean_identity=statistics.mean(ident)if ident else None,min_identity=min(ident,default=None)))
write(x/'details.tsv',allrows);write(x/'summary.tsv',summary);write(x/'qa.tsv',qa)
put(x/'CHECK.json',dict(utc=now(),windows=len(qa),features=sum(r['features']for r in qa),comparisons=len(summary),aligned=len(allrows),annotated_CDS_only=True,qa='All labels, starts, ends and center inclusion compared to GenBank; no parent gene records; CDS coordinates used. Identity is clinker output, not independent functional evidence.'))
