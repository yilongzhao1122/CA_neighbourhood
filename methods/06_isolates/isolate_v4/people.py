from core import *
from eligibility import collection,present
def clean(s):return re.sub('[^a-z0-9]','',s.lower())
def name(s):
 x=s.split()
 if len(x)!=2 or not all(re.fullmatch('[a-z][a-z-]{1,}',t)for t in x)or x[1] in ('sp','species','bacterium','archaeon','spp','uncultured','symbiont','bacteria')or x[0]in('candidatus','uncultured','unclassified','unidentified','synthetic'):return ''
 return s
def strain(v):
 s=v['strain']if present(v['strain'])else v['isolate']if present(v['isolate'])else v['collection']
 z=clean(re.sub(r'^strain\s*','',s,flags=re.I))
 if z in ('environmental','notapplicable','typestrain','wildtype','type','reference','anonymous','isolate','unknownstrain','na','unidentified'):return ''
 return z
alias=collection.__self__
def cc(v):
 return {clean(j[0])for k in ('strain','isolate','collection')for j in alias.finditer(v[k])}
def summary(label,d):
 t={};g=set()
 for a in d:
  s=name(a['species']);q=strain(a)
  if s and q:t[s,q]=1
  if s:g.add(s)
 return dict(stage=label,raw=sum(int(a.get('pair_count',1))for a in d),rows=len(d),biosamples=len(set(a['biosample'] for a in d)-{''}),labelled_strains=len(t),valid_binomials=len(g),no_strain_or_no_binomial=sum(not strain(a)or not name(a['species'])for a in d))
r=list(read('inventory_v2/raw.tsv.gz'));d=list(read('census/assembly_inventory.tsv.gz'));a=sorted(read('census/accepted.tsv'),key=lambda j:int(j['aid']))
qa=[summary('received',r),summary('current',[i for i in r if i['current']=='1']),summary('dedup',d)]
for decision in sorted(set(i['decision']for i in d)):
 qa.append(summary(decision,[i for i in d if i['decision']==decision]))
write('census/stages.tsv',qa)
prior=collections.defaultdict(set);samples=set();ccs=set()
for i in read('inputs/prior.tsv'):
 prior[i['source']].add(i['panel'])
 for k in json.loads(i['aliases']):
  if k['namespace']=='biosample':samples.add(k['identifier'])
  if k['namespace']=='culture_collection':ccs.add(clean(k['identifier']))
old=[i for i in d if i['accession']in prior or i['paired']in prior or i['biosample']in samples]
write('census/panels.tsv',({k:x[k]for k in 'accession paired decision aid strain species biosample project'.split()}|{'panels':','.join(sorted(prior.get(x['accession'],set())|prior.get(x['paired'],set())))}for x in old))
sp={name(i['species']) for i in old}-{''};sample={i['biosample']for i in old}|samples;projs={i['project']for i in old}-{''};ccs.update(set().union(*[cc(i) for i in old]))
def tokens(j):
 s=name(j['species']);q=strain(j)
 labels={('s',s,q)} if s and q else set()
 if j['biosample']:labels.add(('b',j['biosample']))
 return labels|{('c',c)for c in cc(j)}
prev=set().union(*(tokens(j)for j in old))
ids={};uf=list(range(len(a)))
def root(i):
 while uf[i]!=i:uf[i]=uf[uf[i]];i=uf[i]
 return i
for k,x in enumerate(a):
 for t in tokens(x):
  v=root(ids.setdefault(t,k));u=root(k);uf[max(u,v)]=min(u,v)
groups=collections.defaultdict(list)
for k,v in enumerate(a):groups[root(k)].append(v)
out=[]
for i,m in groups.items():
 strong=any(name(j['species'])and strain(j)or cc(j) for j in m)
 sid='S%05d'%(i+1)if strong else ''
 rep=min(m,key=lambda j:(j['batch'].startswith('dna'),not j['accession'].startswith('GCF'),-(int(j['annotation_date'].replace('-','')[:8]or 0)),j['accession']))
 oldid=any(tokens(j)&prev or cc(j)&ccs for j in m)
 for j in m:
  x=name(j['species']);y=j['biosample']in sample;z=j['project']in projs
  ev=','.join(sorted(prior.get(j['accession'],set())|prior.get(j['paired'],set())))
  cat='panel'if ev else 'same_sample'if y else 'resubmitted_or_alias'if oldid else 'same_project' if z else 'same_named_species'if x and x in sp else 'uncertain' if not (sid and j['biosample'] and j['project']and x)else 'other_source'
  out.append({k:j[k]for k in 'aid accession paired biosample project genus organism strain collection origin domain batch review_url'.split()}|dict(named_species=x,sid=sid,strain_group_size=len(m),strain_rep=int(strong and j==rep),panels=ev,panel_sample=int(y),panel_strain=int(oldid),panel_project=int(z),panel_species=int(x in sp),exposure=cat,normalized_strain=strain(j),cc_aliases=','.join(sorted(cc(j)))))
write('census/prior_exposure.tsv',sorted(out,key=lambda x:int(x['aid'])))
assert len(a)==len(out)==3862
print(qa[:3],collections.Counter(j['exposure']for j in out))
print('old',len(old),'biosamples',len(sample),'known strains',sum(j['strain_rep']for j in out),'no_name',sum(not j['sid'] for j in out),'species',len({j['named_species']for j in out}-{''}))
put('census/identity.json',dict(utc=now(),exposure=collections.Counter(j['exposure']for j in out),old=len(old),prior_projects=sorted(projs),named_strains=sum(j['strain_rep']for j in out),species=len({j['named_species']for j in out}-{''}),missing=sum(not j['sid']for j in out),sha=sha('census/prior_exposure.tsv')))
