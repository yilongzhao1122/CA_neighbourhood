from core import *
from scipy.stats import entropy
x,l=load()
y=x[x.collection=='GTDB']; a=l.drop(columns=['phylum','main70']).join(y[['phylum','class_name','marker']],on='mag_key')
r=a[a.assigned].copy();t=protein('Table_S7_')
trim=lambda z:z.drop(columns=['phylum_known','phyla','in_neighbourhood_set'],errors='ignore')
rows=[]; totals=['any']+groups+['PF00484','CsoSCA']
z=x[groups].gt(0).astype(int)
save(z.T.dot(z).rename_axis('group').reset_index(),'S4_codetection.tsv')
save(z.sum(axis=1).value_counts().sort_index().rename_axis('groups').reset_index(name='genomes'),'S4_richness.tsv')
save(x[['collection']+groups+['CsoSCA','PF00484']].reset_index(),'S4_genomes.tsv.gz')
for key,sub in [('All',x),*[(i,x[x.collection==i])for i in snames],('quality90',x[x.quality_90_5]),('quality70',x[x.quality_70_5]),('representative70',x[x.representative_main70_5]),('representative90',x[x.representative_sensitivity90_5])]:
 for i in totals:
  v=sub[i] if i!='any' else sub[groups].sum(axis=1)
  rows.append([key,i,len(sub),v.sum(),(v>0).sum(),(v>0).mean()*100,(v>1).sum(),v.max()])
save(pd.DataFrame(rows,columns='scope group screened loci carriers percent multicopy max_copies'.split()),'S4_counts.tsv')
for rank,cols in [('domain',['marker']),('phylum',['marker','phylum']),('class',['marker','phylum','class_name'])]:
 rows=[]
 for subset,v in [('all',y),('quality90',y[y.quality_90_5]),('species_representatives',y[y.exact_tip.eq(True)])]:
  for nm,part in v.groupby(cols):
   g=part[totals].gt(0).sum().to_frame('genomes')
   g['loci']=part[totals].sum();g.loc['any','loci']=part[groups].sum().sum()
   g['multicopy']=part[totals].gt(1).sum();g.loc['any','multicopy']=(part[groups].sum(axis=1)>1).sum()
   g['screened']=len(part);g['percent']=g.genomes/len(part)*100
   g['subset']=subset
   for label,value in zip(cols,nm if isinstance(nm,tuple) else [nm]):g[label]=value
   rows.append(g.rename_axis('group').reset_index())
 save(pd.concat(rows),'S5_'+rank+'.tsv')
samples=[]
for tt in trees9:
 sub=a[a.tree==tt]; assigned=sub[sub.assigned]
 for label,part in [('all',sub),('GTDB',sub[sub.marker.notna()])]:
  hit=part[part.assigned]; nhit=hit.groupby('mag_key').branch.nunique()
  many=part.groupby('mag_key').size().gt(1)
  samples.append([label,tt,part.mag_key.nunique(),sum(many),sum(hit.groupby('mag_key').size()>=2),sum(nhit>1),sum(hit[hit.recurrent].groupby('mag_key').branch.nunique()>1)])
save(pd.DataFrame(samples,columns='scope tree carriers multicopy two_or_more_assigned different_groups different_recurrent_groups'.split()),'S6_copies.tsv')
save(trim(protein('Table_S6_')),'S6_trees.tsv')
save(a,'S6_loci.tsv.gz')
b=trim(t).sort_values(by=['tree','loci','branch'],ascending=[True,False,True],key=lambda x:x.map({k:i for i,k in enumerate(trees9)}) if x.name=='tree' else x)
b.insert(0,'column',range(1,len(b)+1))
stats=[]
for row in b.itertuples():
 k=r[r.branch==row.branch].dropna(subset='phylum').drop_duplicates('mag_key')
 count=k.phylum.value_counts()
 assert row.loci==(r.branch==row.branch).sum()
 h=entropy(count) if len(count) else np.nan
 stats.append([row.branch,len(k),len(count),k.class_name.nunique(),h,np.exp(h),count.index[0] if len(count) else None,count.max() if len(count) else 0])
b=b.merge(pd.DataFrame(stats,columns='branch GTDB_genomes GTDB_phyla GTDB_classes Shannon_nats effective_phyla top_phylum top_count'.split()),on='branch')
save(b,'S7_groups.tsv')
for key,ix in [('phylum',['marker','phylum']),('class',['marker','phylum','class_name'])]:
 u=r.dropna(subset=['marker']).drop_duplicates(['mag_key','branch']).groupby(ix+['branch']).size().unstack('branch')
 u=u.reindex(index=y.groupby(ix).size().index,columns=b.branch).fillna(0).astype(int)
 u.columns=b.column.values
 u.insert(0,'screened',y.groupby(ix).size())
 save(u.reset_index(),'S8_'+key+'_by_group.tsv')
d=protein('Table_S10_').merge(a[['query_id','mag_key','phylum']],validate='m:1')
E=d.groupby(['tree','display_edge','phylum'],dropna=False).size().reset_index(name='occurrences')
E.phylum=E.phylum.fillna('Outside GTDB subset')
save(E,'S8_edge_hosts.tsv')
assert E.occurrences.sum()==110741
print(b.loc[b.GTDB_genomes>0].shape)
print(b[['column','tree','loci','recurrent','reference_names','GTDB_genomes','GTDB_phyla','effective_phyla','top_phylum']].query('reference_names.notna()').sort_values('loci',ascending=False).head(14).to_string(index=False))
print(a.dropna(subset='marker').phylum.value_counts().head(14))
print('GTDB assigned',r.marker.notna().sum(),r[r.marker.notna()].mag_key.nunique(),'multicopy',sum(x[groups].sum(axis=1)>1))
