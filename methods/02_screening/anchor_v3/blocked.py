from features import *
import panel,itertools
from scipy.stats import beta as bt
def ci(x,n):
 if not n:return 'NA'
 return '%.4f–%.4f'%(bt.ppf(.025,x,n-x+1)if x else 0,bt.ppf(.975,x+1,n-x)if x<n else 1)
allseq=dict(fasta('controls/all.faa'));output=[];edges=[]
for l,train in [('beta',b),('gamma',g)]:
 panel.prep(l);refs=dict(train)
 src={i:cat[l][i][1]for i in train}
 for r in rows('controls/exposure.tsv'):
  if r['family']==l:refs[r['id']]=allseq[r['id']];src[r['id']]=r['study']
 group={k:{k}for k in refs}
 for i,j in itertools.combinations(refs,2):
  s,t=refs[i],refs[j]
  v=pair(s,t)if len(t)<=len(s)else pair(t,s)
  if src[i]==src[j]or(v[0]>=.5 and v[1]>=.8)or s in t or t in s:
   edges.append(dict(lane=l,left=i,right=j,same_study=src[i]==src[j],identity=v[0],coverage=v[1]))
   a=group[i]|group[j]
   for h in a:group[h]=a
 for k,s in refs.items():
  u=panel.assess((k,s));geo=json.loads(u[2]);sim=json.loads(u[3]);rms=group[k]&set(train)
  rmtemp=set()
  for j in template[l]:
   for m in group[k]:
    s1,t1=pdb[j],refs[m];z=pair(s1,t1)if len(t1)<=len(s1)else pair(t1,s1)
    if z[0]>=.5 and z[1]>=.8:rmtemp.add(j)
  z=classify(l,geo,sim,rms,rmtemp)
  isC=l=='beta' and k in ['CAref_HnCsoSCA','CAref_CyCsoSCA','test_Tcr0841']
  keep=z['support'] and (isC or z['site_ok'])
  endpoint=cat[l][k][0]if k in train else next(i['endpoint']for i in rows('controls/exposure.tsv')if i['id']==k)
  y={'positive':'pos','positive_conditional':'pos','reported_nd':'nd'}.get(endpoint,endpoint)
  output.append(dict(lane=l,id=k,source=src[k],endpoint=y,held_block=min(group[k]),removed='|'.join(sorted(rms)),removed_templates='|'.join(sorted(rmtemp)),from_reference=k in train,retained=keep,**z))
tab('deliverables/block_edges.tsv',edges);tab('deliverables/blocked_component.tsv',output)
summary=[]
for l in ['beta','gamma']:
 for y in ['pos','rival','nd','other']:
  aa=[r for r in output if r['lane']==l and r['endpoint']==y]
  if not aa:continue
  n=len(aa);m=sum(r['retained']for r in aa);cc=len(set(r['held_block']for r in aa))
  summary.append(dict(lane=l,endpoint=y,parents=n,blocks=cc,pass_filter=m,undecided=n-m,frac=m/n,descriptive_parent_ci=ci(m,n)))
  print(l,y,m,n,cc,[r['id']for r in aa if r['retained']])
tab('deliverables/block_summary.tsv',summary)
for k in ['controls/exposure.tsv','controls/outcomes.tsv','controls/external_placements.tsv','controls/edges.tsv','beta/stability.tsv','beta/votes.tsv','sources/structures.tsv','sources/metals.tsv']:
 import shutil
 shutil.copyfile(k,Path('deliverables')/Path(k).name)
put('controls/BLOCKED.json',dict(utc=now(),scope='held source and homolog blocks in comparative sequence filter. Original reference trees and public profile construction not independently fitted. Not an end-to-end activity validation.',rows=len(output)))
