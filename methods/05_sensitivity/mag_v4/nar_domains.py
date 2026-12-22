from ca_tree import *
from post import waitstage
z=Path('s5/nar')
waitstage('nar_parse')
d=z/sys.argv[1]
a=load(d/'INPUT.json')
if a['tips']>=4:
 if not (d/'masks.json').exists():align(d,3)
 for key in ['core50','core80']:
  if key=='core80' and digest(d/'core50.afa')==digest(d/'core80.afa'):
   atomic(d/'core80.treefile',(d/'core50.treefile').read_text())
   put(d/'identical_masks.json',dict(utc=now(),sha=digest(d/'core80.afa'),reference='core50.treefile'));continue
  run(d,'ml_'+key,[IQ,'-s',key+'.afa','-st','AA','-m','LG+G4','-B',1000,'--alrt',1000,'-bnni','-T',3,'-seed',20261219,'--prefix',key],expected=[key+s for s in ['.treefile','.iqtree','.log']])
  assert {p.name for p in Phylo.read(d/(key+'.treefile'),'newick').get_terminals()}==set(fa(d/(key+'.afa')))
 put(d/'DONE.json',dict(utc=now(),model='LG+G4',n=a['tips'],sha=digest(d/'core50.treefile'),purpose='Supplemental post-discovery neighbor-domain tree, fixed LG+G4 sensitivity to occupancy. Not a classification backbone.'))
else:put(d/'UNRESOLVED.json',a)
