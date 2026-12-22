"""Host D summaries and matched-tip Mantel tests with unrestricted and phylum-restricted nulls."""
from core import *
from Bio import Phylo
from scipy.stats import rankdata,spearmanr,false_discovery_control
summary=[]
for marker in ['bac120','ar53']:
 for s in ['direct','quality90']:
  for trait,g in rd(f'D_{marker}_{s}').groupby('trait'):
   obs=g.observed.iloc[0];ran=g.permuted.mean();bm=g.Brownian.mean()
   if g.permuted.isna().all():continue
   assert len(g)==999 and g.observed.nunique()==1
   summary.append([marker,s,trait,g.tips.iloc[0],g.carriers.iloc[0],obs,bm,ran,(obs-bm)/(ran-bm),(1+(g.permuted<=obs).sum())/1000])
summary=pd.DataFrame(summary,columns='marker subset trait tips carriers observed mean_Brownian mean_permuted D p'.split())
summary['q']=summary.groupby('subset').p.transform(lambda a:false_discovery_control(a))
save(summary,'S9_signal.tsv')
def pairwise(t,names):
 idx={v:k for k,v in enumerate(names)}
 out=np.zeros((len(idx),len(idx)))
 def walk(cl,dep):
  dep+=cl.branch_length or 0.
  if not cl.clades:return [(idx[cl.name],dep)] if cl.name in idx else []
  accum=[]
  for c in cl.clades:
   el=walk(c,dep)
   for i,di in accum:
    for j,dj in el:out[i,j]=out[j,i]=di+dj-2*dep
   accum+=el
  return accum
 assert len(walk(t.root,0))==len(idx)==len(names)
 return out
def norm(a):
 z=rankdata(a);z-=z.mean()
 return z/np.linalg.norm(z)
def test(n,H,P,phy,seed):
 # H and P are patristic distance matrices on the same set of distinct tips.
 ij=np.triu_indices(n,1)
 h=norm(H[ij]);p=norm(P[ij]);rho=h@p
 assert abs(rho-spearmanr(H[ij],P[ij]).statistic)<1e-10
 R=np.zeros_like(H);R[ij]=h;R+=R.T
 rng=np.random.default_rng(seed)
 def permute(blocks):
  out=[]
  for k in range(0,9999,100):
   m=min(100,9999-k); ix=np.tile(np.arange(n),(m,1))
   for b in blocks:
    if len(b)>1:ix[:,b]=rng.permuted(ix[:,b],axis=1)
   out.extend(np.sum(R[ix[:,ij[0]],ix[:,ij[1]]]*p,axis=1))
  out=np.array(out)
  return (np.count_nonzero(out>=rho-1e-12)+1)/10000, out.mean()
 block=[np.flatnonzero(phy==p) for p in np.unique(phy)]
 return (rho,*permute([np.arange(n)]),*permute(block),sum(len(b) for b in block if len(b)>1))
x,l=load()
m=protein('Table_S10_').merge(l[['query_id','mag_key','domains','CA_class']],validate='m:1')
m=m.join(x[['phylum','gtdb_accession']],on='mag_key')
m['copies']=m.groupby(['mag_key','tree']).query_id.transform('nunique')
alltests=[];allpairs=[];alltips=[];prune=[]
for marker in ['bac120','ar53']:
 ids=rd(marker+'_direct_tips','trees').mag_key
 host=Phylo.read(trees/(marker+'_direct.nwk'),'newick')
 for ix,t in enumerate(trees9):
  a=m[(m.tree==t)&m.mag_key.isin(ids)]
  b=a[(a.domains==1)&(a.copies==1)]
  c=b[b.kind=='backbone']
  d=c.sort_values('gtdb_accession').drop_duplicates('leaf').reset_index(drop=True)
  n=len(d);assert n==d.mag_key.nunique()
  prune.append([marker,t,len(a),len(b),len(c),n,d.phylum.nunique()])
  if n<10: continue
  alltips.append(d[['tree','mag_key','gtdb_accession','phylum','query_id','leaf']].assign(marker=marker))
  u,v=np.triu_indices(n,1)
  hostdist=pairwise(host,d.mag_key)
  res=dict(marker=marker,tree=t,n=n,phyla=d.phylum.nunique())
  for model in ['core50','newseed','occup80','allcolumns','altmodel']:
   pt=Phylo.read(root/'protein/trees'/(t+'_'+model+'.nwk'),'newick')
   pdist=pairwise(pt,d.leaf)
   assert abs(pt.distance(d.leaf[0],d.leaf[1])-pdist[0,1])<1e-8
   res[model]=norm(hostdist[u,v])@norm(pdist[u,v])
   if model=='core50':
    rho,p,pm,pb,pbm,changeable=test(n,hostdist,pdist,d.phylum.values,4602+ix)
    res.update(p=p,permuted_mean=pm,p_block=pb,block_mean=pbm,exchangeable=changeable)
    allpairs.append(pd.DataFrame(dict(marker=marker,tree=t,host1=d.mag_key.values[u],host2=d.mag_key.values[v],tip1=d.leaf.values[u],tip2=d.leaf.values[v],host_distance=hostdist[u,v],protein_distance=pdist[u,v])))
  alltests.append(res)
  print(t,n,rho,p,pb,flush=True)
 del host
a=pd.DataFrame(alltests)
a['q']=false_discovery_control(a.p);a['q_block']=false_discovery_control(a.p_block)
save(a,'S10_correlations.tsv')
save(pd.concat(allpairs),'S10_distances.tsv.gz');save(pd.concat(alltips),'S10_pairs.tsv')
save(pd.DataFrame(prune,columns='marker tree occurrences single_copy_single_domain backbone distinct_tips phyla'.split()),'S10_sampling.tsv')
