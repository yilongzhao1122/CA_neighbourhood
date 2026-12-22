from ca_tree import *
import itertools
import numpy as np
def compare(a,b):
 idx=[(x,y)for x,y in zip(a,b) if x not in '-X?' and y not in '-X?']
 n=len(idx)
 return sum(x==y for x,y in idx)/max(1,n),n/max(1,sum(x not in '-X?' for x in a)),n/max(1,sum(y not in '-X?' for y in b)),n
def audit(g):
 d=root/g;allref=tsv(root/'references.tsv')
 meta={r['leaf']:r for r in allref if r['tree']==g and r['status']=='included'}
 aln=fa(d/'core50.afa')
 assert set(meta)=={v for v in aln if v.startswith('R_')}
 graph={k:{k} for k in meta};pairs=[]
 for u,v in itertools.combinations(sorted(meta),2):
  ident,cu,cv,n=compare(aln[u],aln[v]);same=meta[u]['parent']==meta[v]['parent']
  tight=ident>=.8 and min(cu,cv)>=.8
  if tight or same:graph[u].add(v);graph[v].add(u)
  pairs.append(dict(tree=g,a=u,b=v,same_parent=same,near=tight,identity=ident,coverage_a=cu,coverage_b=cv,aligned=n,same_role=meta[u]['role']==meta[v]['role']))
 for x in graph:
  while True:
   z=set.union(*(graph[y] for y in graph[x]))
   if z==graph[x]:break
   graph[x]=z
 write(d/'reference_pairs.tsv',pairs)
 write(d/'reference_blocks.tsv',(dict(leaf=u,group_id=min(graph[u]),parent=meta[u]['parent'],role=meta[u]['role'],block_members=','.join(sorted(graph[u]))) for u in meta))
 test=[];adj=[]
 for mask in ['core50','core80','unmasked']+(['noHHQ']if g=='alpha_HHQ' else []):
  aa=fa(d/(mask+'.afa'))
  for u in sorted(meta):
   candidates=[]
   for v in sorted(set(meta)-{u}):
    i,cu,cv,n=compare(aa[u],aa[v])
    if n>=40 and min(cu,cv)>=.50:candidates.append((i,n,v))
   for mode in ['parent','near_block','source']:
    valid=set(meta)-({k for k in meta if meta[k]['parent']==meta[u]['parent']} if mode=='parent' else graph[u] if mode=='near_block' else {k for k in meta if meta[k]['source']==meta[u]['source']})
    eligible=sorted((t for t in candidates if t[2] in valid),reverse=True)
    truth=meta[u]['role'];num=len({meta[v]['parent'] for v in valid if meta[v]['role']==truth})
    top=eligible[0] if eligible else (None,None,None)
    ties={t[2]for t in eligible if t[:2]==top[:2]};roles={meta[v]['role']for v in ties}
    pred=next(iter(roles)) if len(roles)==1 else 'NA'
    reason='no_independent_source' if num==0 else 'single_role_panel' if len({meta[k]['role']for k in valid})<2 else 'unassigned' if pred=='NA' else 'same' if pred==truth else 'different'
    test.append(dict(tree=g,mask=mask,removed=mode,leaf=u,truth=truth,predicted=pred,nearest=','.join(sorted(ties)),identity=top[0],aligned=top[1],independent_parents=num,result=reason))
  for u in sorted(set(aa)-set(meta)):
   best=sorted((*compare(aa[u],aa[v]),v) for v in meta)[-1]
   adj.append(dict(tree=g,mask=mask,query=u,closest=best[-1],role=meta[best[-1]]['role'],identity=best[0],qcov=best[1],rcov=best[2],aligned=best[3],near=int(best[0]>=.8 and min(best[1:3])>=.8)))
 write(d/'reference_holdout.tsv',test)
 write(d/'backbone_exposure.tsv',adj)
 return test
if __name__=='__main__':
 results=[]
 for row in tsv(root/'tree_input.tsv'):
  results.extend(audit(row['tree']))
 write(root/'all_reference_holdout.tsv',results)
 c=db(2,2)
 dump(c,"""select tree,mask,removed,result,count(*) n from read_csv('s4/all_reference_holdout.tsv',header=true,delim='\t') group by all order by 1,2,3,4""",root/'holdout_counts.tsv')
 put(root/'REFERENCE_QA.json',dict(utc=now(),n=len(results),method='nearest aligned panel role by identity with >=40 aligned and reciprocal coverage >=50%, near block = single linkage >=80% identity and >=80% bilateral coverage or parent; fixed 3-4 alignments, masks not independently trained; roles only, not activity predictions',hash=digest(root/'all_reference_holdout.tsv')))
