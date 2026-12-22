"""Sensitivity to residual repetition of original bin names across the environmental catalogue."""
from core import *
x,l=load()
a=rd('S6_loci');x=x.join(rd('screen_minimal').set_index('mag_key')[['contigs','N50']])
x['name']=x.genome_id.str.split('__').str[1]
cols=['source','name','contigs','N50']
g=x[x.duplicated(cols,keep=False)].copy()
assert len(g)==23404 and g.groupby(cols).size().eq(2).all()
for fields,name in [(['aa_sha256'],'proteins'),(['CA_class','aa_sha256','contig','cds_from','cds_to','strand'],'coordinates'),(['CA_subgroup'],'PC'),(['tree','branch','assignment_status'],'placement')]:
 h=a[a.mag_key.isin(g.index)]
 g[name]=h[fields].astype(str).agg('|'.join,axis=1).groupby(h.mag_key).apply(lambda q:';'.join(sorted(q))).reindex(g.index,fill_value='')
g['CA_hits']=g[groups].sum(axis=1)
comparisons=['completeness','contamination','PC','coordinates','proteins','placement','CA_hits']
checks=g.groupby(cols)[comparisons].nunique(dropna=False)
checks['hit']=g.groupby(cols).carrier.any()
for k in ['representative_main70_5','representative_sensitivity90_5']:
 checks[k]=g.groupby(cols)[k].sum()
print('differences',(checks[comparisons]>1).sum().to_dict())
print('both selected',(checks[['representative_main70_5','representative_sensitivity90_5']]>1).sum().to_dict())
print('hit',checks.groupby('source').hit.agg(['size','sum']))
ids=g.reset_index().groupby(cols).mag_key.agg(['min','max'])
save(checks.join(ids).reset_index(),'S13_all_pairs.tsv.gz')
print('name only',x.duplicated(['source','name']).sum())
y=x.drop_duplicates(cols)
assert len(y)==205042
x['combined']=x[groups].sum(axis=1);x['classical']=x[groups[:3]].sum(axis=1)
pairs=rd('S12_Cam_pairs')
scores=[]
for sub,j in [('all',x),('SMAG_only',x.drop(g[g.collection=='SMAG'].duplicated(cols).loc[lambda e:e].index)),('one_per_pair',x.loc[y.index])]:
 z=a[a.mag_key.isin(j.index)]
 for v in ['combined','classical']+groups:
  scores.append([sub,v,len(j),j[v].gt(0).sum(),100*j[v].gt(0).mean(),j[v].sum(),j[v].gt(1).sum(),z.CA_subgroup.nunique() if v=='combined' else None])
 print(sub,len(j),j.carrier.sum(),j.combined.sum(),j.carrier.mean()*100,z.CA_subgroup.nunique(),z.assigned.sum(),z.branch.nunique(),z.aa_sha256.nunique(),'Cam',pairs.mag_key.isin(j.index).sum(),(j[groups].gt(0).sum(axis=1)>=2).sum(),((j.alpha>0)&(j.beta>0)).sum())
 print([j[v].gt(0).mean()*100 for v in groups[:3]])
 u=j.groupby('collection')[groups[:3]].agg(lambda v:(v>0).mean())
 assert ((u.beta>u.alpha)&(u.alpha>u.gamma)).all()
save(pd.DataFrame(scores,columns='subset group screened carriers percent loci multicopy total_PCs'.split()),'S13_repetition.tsv')
