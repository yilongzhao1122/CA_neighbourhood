from common import *
from ca_tree import tsv
from Bio import SeqIO
import itertools,statistics
d=Path('s5/regions');x=d/'clinker'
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
