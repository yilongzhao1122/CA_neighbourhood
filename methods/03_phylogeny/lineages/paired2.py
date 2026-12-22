from core import *
import re
x,_=load(); z=x[(x.collection=='GTDB')&x.exact_tip.eq(True)].copy()
assert len(z)==71728 and z.gtdb_accession.is_unique
s=rd('Liu_S3','inputs').set_index('id')
assert s.index.is_unique and s.Liu_hits.sum()==254549 and len(s)==103280
tips=set()
for k in ['bac120','ar53']:
 t=set(re.findall(r'(?:GB|RS)_GC[FA]_\d+\.\d+',(gtdb/(k+'_r226.tree')).read_text()))
 print(k,len(t),'reported',len(t.intersection(s.index)))
 tips.update(t)
print('missing from R226',len(set(s.index)-tips))
assert not set(z.gtdb_accession)-tips
z=z.join(s,on='gtdb_accession')
print('mismatching taxonomy',sum(z.tax.notna()&(z.tax.str.split(';').str[1]!=('p__'+z.phylum))))
z['alpha_KO']=z[['K01672','K01674','K18245']].sum(axis=1)
z['combined']=z[groups].sum(axis=1)
z['classical']=z[groups[:3]].sum(axis=1)
z['Liu_3']=z[['alpha_KO','K01673','K01726']].sum(axis=1)
z['Liu_gamma_extended']=z[['K01726','gammaC','gammaW']].sum(axis=1)
z['Liu_beta_extended']=z[['K01673','betaWP']].sum(axis=1)
pairs=[('combined','Liu_hits'),('alpha','alpha_KO'),('beta','K01673'),('gamma','K01726'),('classical','Liu_3'),('gamma','Liu_gamma_extended'),('beta','Liu_beta_extended')]
z['S3_listed']=z.Liu_hits.notna()
# A zero means absent from the released positive list, not a validated negative.
fields=list(dict.fromkeys([j for i in pairs for j in i]))
z[fields]=z[fields].fillna(0).astype(int)
save(z[['gtdb_accession','domain','phylum','S3_listed','quality_90_5']+fields].reset_index(),'S18_matched.tsv.gz')
rows=[]
for name,f in [('all',z),('quality90',z[z.quality_90_5])]:
 for k,data in [('pooled',z[['gtdb_accession']].index),*f.groupby('domain').groups.items(),*f.groupby('phylum').groups.items()]:
  t=f.loc[data] if k!='pooled' else f
  for study,pub in pairs:
   a,b=t[study]>0,t[pub]>0
   rows.append([name,k,study,pub,len(t),a.sum(),b.sum(),(a&b).sum(),(a&~b).sum(),(~a&b).sum(),(~a&~b).sum(),100*a.mean(),100*b.mean(),100*(a.mean()-b.mean())])
r=pd.DataFrame(rows,columns='quality host group Data_S3 n here Liu both here_only Liu_only neither here_pct Liu_pct difference_pp'.split())
save(r,'S18_paired_counts.tsv')
print(r[(r.host.isin(['Bacteria','Archaea','pooled'])) & ((r.quality=='all')|r.group.isin(['combined','gamma'])) & ~r.Data_S3.str.contains('extended')].round(2).to_string(index=False))
