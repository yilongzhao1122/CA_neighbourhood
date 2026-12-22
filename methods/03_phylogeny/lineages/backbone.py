"""Traceable pruning of the two GTDB R226 phylogenies, preserving the original root and all retained splits."""
from core import *
from Bio import Phylo
from Bio.Phylo.Newick import Clade,Tree
from collections import Counter
from hashlib import md5
x,l=load()
main=x[x.collection=='GTDB']
assert len(main)==97808 and main.gtdb_accession.is_unique and main.link.eq('direct').all()
class Node:
 def __init__(self,name,length,children=()):
  self.name=name;self.length=length;self.children=children
def extract(node,keep):
 if not node.clades:
  return Node(keep[node.name],node.branch_length) if node.name in keep else None
 kids=[z for c in node.clades if (z:=extract(c,keep)) is not None]
 if not kids:return None
 if len(kids)==1:
  kids[0].length+=node.branch_length or 0.
  return kids[0]
 return Node(None,node.branch_length or 0.,kids)
def terminals(n):
 if not n.children:return [n.name]
 return sum([terminals(c) for c in n.children],[])
def text(n):
 return ('('+','.join(text(c) for c in n.children)+')' if n.children else n.name)+':'+format(n.length,'.12g')
def collapse(n):
 if not n.children:return n
 kids=[collapse(c) for c in n.children]
 if all(not c.children for c in kids) and len({c.name for c in kids})==1:return Node(kids[0].name,0)
 return Node(None,0,kids)
def topology(n):
 if not n.children:return n.name
 return '('+','.join(topology(c) for c in n.children)+')'
traits=['any']+groups+['PF00484','CsoSCA']
splits=[];checks=[]
for marker in ['bac120','ar53']:
 raw=Phylo.read(gtdb/(marker+'_r226.tree'),'newick')
 tips={a.name for a in raw.get_terminals()}
 sub=main[main.marker==marker]
 assert set(sub.representative)<=tips
 phy=sub.drop_duplicates('representative').set_index('representative').phylum.to_dict()
 subtr=extract(raw.root,phy)
 small=collapse(subtr)
 collapsed=terminals(small)
 print('pruned',marker,len(phy),len(collapsed),len(set(collapsed)),[k for k,v in Counter(collapsed).items() if v>1])
 assert len(set(collapsed))==len(collapsed)==sub.phylum.nunique()
 (trees/(marker+'_phyla.nwk')).write_text(topology(small)+';\n')
 for i,p in enumerate(collapsed):splits.append([marker,i+1,p])
 direct=sub[sub.exact_tip.eq(True)]
 for label,y in [('direct',direct),('quality90',direct[direct.quality_90_5])]:
  keep=y.reset_index().set_index('gtdb_accession').mag_key.to_dict()
  dt=extract(raw.root,keep)
  zero=[nm for nm in raw.get_terminals() if nm.name in keep and nm.branch_length==0]
  if zero:
   print('zero tips:',[n.name for n in zero])
   for n in zero:del keep[n.name]
   dt=extract(raw.root,keep)
  dt.length=0.
  keys=terminals(dt)
  assert len(keys)==len(keep)==len(set(keys))
  basename=marker+'_'+label
  (trees/(basename+'.nwk')).write_text(text(dt)+';\n')
  export=[];ordering=[]
  def visit(n):
   ix=len(export);export.append(None)
   if n.children:
    assert len(n.children)==2,len(n.children)
    i,j=map(visit,n.children)
   else:
    i=j=-1;ordering.append(n.name)
   assert n.length>0 or ix==0,(ix,n.name,n.length)
   export[ix]=[i,j,n.length]
   return ix
  visit(dt)
  assert ordering==keys
  trts=y.loc[keys,traits].gt(0).astype(int)
  nm=trees/(basename+'.txt')
  with nm.open('w')as f:
   print(len(export),len(keys),len(traits),file=f)
   for i,j,ln in export:print(i,j,format(ln,'.12g'),file=f)
   print(' '.join(traits),file=f)
   for row in trts.itertuples(index=False,name=None):print(*row,file=f)
  trts.to_csv(trees/(basename+'_tips.tsv.gz'),sep='\t',compression={'method':'gzip','mtime':0})
  checks.append([marker,label,len(tips),len(sub),len(phy),len(collapsed),len(y),len(zero),len(keys),int(trts['any'].sum())])
  print(basename,trts.sum().to_dict(),len(keys))
 del raw
save(pd.DataFrame(splits,columns=['marker','tree_order','phylum']),'phylum_order.tsv')
save(pd.DataFrame(checks,columns=['marker','subset','official_tips','source_genomes','represented_species','represented_phyla','eligible_tips','zero_tips_removed','analysed_tips','carriers']),'host_counts.tsv')
