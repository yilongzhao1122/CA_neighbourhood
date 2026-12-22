from core import *
from scipy.stats import hypergeom
x,l=load()
v=x.query("collection=='GTDB' and phylum=='Halobacteriota'").copy()
rows=[]
for sub,p in [('All',v),('quality90',v[v.quality_90_5]),('direct',v[v.exact_tip.eq(True)])]:
 for rank in ['phylum','class_name','order_name','family','genus']:
  freq=np.array([1.]);exp=0.;exch=0;npart=0;both=0
  for key,r in p.groupby(rank,dropna=False):
   n=len(r);a=(r.beta>0).sum();b=(r.gamma>0).sum();h=((r.beta>0)&(r.gamma>0)).sum()
   exp+=a*b/n;both+=h
   prob=hypergeom.pmf(np.arange(0,min(a,b)+1),n,a,b)
   freq=np.convolve(freq,prob)
   if (prob>0).sum()>1:exch+=n;npart+=1
  assert np.isclose(freq.sum(),1)
  rows.append([sub,rank,len(p),sum(p.beta>0),sum(p.gamma>0),both,exp,np.argmax(np.cumsum(freq)>=.025),np.argmax(np.cumsum(freq)>=.975),freq[:both+1].sum(),exch,npart])
print(pd.DataFrame(rows).to_string(index=False))
save(pd.DataFrame(rows,columns='subset rank screened beta gamma both expected lo hi P_lower variable_genomes variable_strata'.split()),'S12_Halobacteriota.tsv')
b=v.assign(b=v.beta>0,g=v.gamma>0,both=(v.beta>0)&(v.gamma>0)).groupby(['class_name','order_name']).agg(n=('any','size'),beta=('b','sum'),gamma=('g','sum'),both=('both','sum')).reset_index()
save(b,'S12_orders.tsv')
print(b.nlargest(10,'n').to_string(index=False))
