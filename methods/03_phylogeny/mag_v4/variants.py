from ca_tree import *
import numpy as np
def variants(g):
 d=root/g
 original=load(d/'core50.result.json')
 t=len(os.sched_getaffinity(0))
 a=fa(d/'core50.afa');x=Phylo.read(d/'core50.treefile','newick')
 tip={p.name:p.branch_length for p in x.get_terminals()}
 # Long terminal branches: Tukey upper outer fence, at least 75% of tips retained.
 q1,q3=np.quantile(list(tip.values()),[.25,.75])
 thr=q3+3*(q3-q1)
 long=[k for k in tip if tip[k]>thr]
 failed=[m[1] for q in (d/'core50.log').read_text().splitlines() if (m:=re.search(r'^\s*\d+\s+(\S+)\s+[0-9.]+%\s+failed',q))]
 write(d/'composition.tsv', (dict(leaf=k,length=v,long=int(k in long),composition_failed=int(k in failed),outer_fence=thr) for k,v in tip.items()))
 run(d,'concord',[IQ,'-t','core50.treefile','-s','core50.afa','--scf',100,'--seed',20261216,'--prefix','sites','-T',t],expected=['sites.cf.stat'])
 if long:writefa(d/'reduced.afa',[(k,v) for k,v in a.items() if k not in long])
 model=original['BIC']; alts=[('newseed','core50',model,20261216),('occup80','core80',model,20261215),('allcolumns','unmasked',model,20261215),('altmodel','core50','LG+G4' if model!='LG+G4' else 'WAG+G4',20261215)]
 if long:alts.append(('shorter','reduced',model,20261215))
 def variant_run(job):
  tag,mask,m,seed=job
  run(d,tag,[IQ,'-s',mask+'.afa','-st','AA','-m',m,'-B',1000,'--alrt',1000,'-bnni','-seed',seed,'-T',1 if g=='theta' else t,'--prefix',tag],expected=[tag+s for s in ['.treefile','.iqtree','.log']])
  leaves={p.name for p in Phylo.read(d/(tag+'.treefile'),'newick').get_terminals()};assert leaves==set(fa(d/(mask+'.afa')))
 if g=='theta':
  from concurrent.futures import ThreadPoolExecutor
  with ThreadPoolExecutor(t) as pool:list(pool.map(variant_run,alts))
 else:
  for job in alts:variant_run(job)
 put(d/'variants.json',dict(utc=now(),long=long,composition_failed=failed,alternatives=alts,hashes={v[0]:digest(d/(v[0]+'.treefile')) for v in alts}))
if __name__=='__main__':
 for g in sys.argv[1:]:
  if not (root/g/'variants.json').exists():variants(g)
