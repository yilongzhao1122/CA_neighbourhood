from base import *
import fcntl
# Resolve previously unprojectable homologous regions only. Never replace valid placements.
lane=sys.argv[1]
src=(J/'code/place.py').read_text()
src=src[:src.index('al=Align.PairwiseAligner')].replace("tree=wd/'phylo'","tree=wd/'map_gap'")
exec(compile(src,'place.py','exec'))
prior=wd/'phylo'
info=json.load(open(prior/'DESIGN.json'));assert keep==info['keep']
todo={v['qid']for v in rows(prior/'core/summary.tsv') if v['decision']=='unplaced'}&focus
print('insufficient',len(todo))
def resolve(name,leaves,both):
 base=prior/name
 if not (base/'ref.afa').exists():return {}
 d=tree/name;d.mkdir(exist_ok=True)
 for f in ['ref.afa','input.faa']:
  if not (d/f).exists():(d/f).write_bytes((base/f).read_bytes())
 r=fasta_dict(d/'ref.afa')
 writefa(d/'missing.faa',{q:aa[q]for q in sorted(todo)})
 native([mafft,'--addfragments','missing.faa','--keeplength','--thread','3','ref.afa'],d,'mafft',d/'combined.afa')
 q=fasta_dict(d/'combined.afa')
 for k in r:assert q.pop(k)==r[k]
 assert set(q)==todo
 out=[]
 for tag in (['all','occ50']if both else ['occ50']):
  orig=base/tag;u=d/tag;u.mkdir(exist_ok=True)
  for f in ['mask.txt','reference.afa','reference.afa.iqtree','reference.afa.treefile','tree.json']:
   if not(u/f).exists():(u/f).write_bytes((orig/f).read_bytes())
  mask=[v=='1' for v in (u/'mask.txt').read_text()]
  if not any(len(''.join(itertools.compress(v,mask)).replace('-',''))>=40 for v in q.values()):return {}
  out.append(setting((d,tag,mask,r,q)))
 return {k:(out[0].get(k,{}).get('call','unplaced') if len(set(x.get(k,{}).get('call','unplaced')for x in out))==1 else 'limited') for k in todo}
if todo:
 main=resolve('core',keep,True)
 variants={key:resolve(key,v,False)for key,v in info['arms'].items()}
 def results():
  for k,ds in main.items():
   rev=[v for v,rr in variants.items()if rr.get(k,'limited')not in ['unplaced','limited',ds]]
   yield dict(qid=k,dual=ds,stable=ds if not rev or ds in ('limited','unplaced')else 'limited',focus=True,reversed=','.join(rev),**{v:rr.get(k,'NA')for v,rr in variants.items()})
 if main:
  tab(tree/'calls.tsv',results());print(collections.Counter(v['stable']for v in results()))
put(tree/'DONE.json',dict(utc=now(),initial_missing=len(todo),method='project previously insufficient (<40) focus regions on original fixed backbone via MAFFT, identical tree, model and masks'))

