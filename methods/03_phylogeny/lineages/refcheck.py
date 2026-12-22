from core import *
a=rd('S6_loci');x,l=load()
j=a[a.tree.isin(['beta','gamma'])&a.marker.notna()]
stats=[]
for level,g in [('all',j),('quality90',j[j.mag_key.isin(x[x.quality_90_5].index)]),('species_representatives',j[j.mag_key.isin(x[x.exact_tip.eq(True)].index)])]:
 for k,v in g.groupby(['marker','tree']):
  passed=v[v.ref_test.eq(True)];stats.append([level,*k,len(v),v.mag_key.nunique(),len(passed),passed.mag_key.nunique()])
save(pd.DataFrame(stats,columns='subset marker tree loci genomes pass_loci pass_genomes'.split()),'S12_references_domain.tsv')
s=rd('S5_phylum').query('subset=="all"')
print(s[s.genomes>0].groupby(['group','marker']).size().unstack())
print(s[s.group=='gamma'].sort_values('genomes',ascending=False).head(12)[['marker','phylum','screened','genomes','percent']])
print(s[(s.group=='gamma')&(s.marker=='ar53')].nlargest(6,'genomes')[['phylum','screened','genomes','percent']])
print(a[a.tree=='gamma'].groupby(['marker','phylum']).ref_test.agg(['size','sum']).sort_values('size',ascending=False).head(12))
print(a[a.CA_class.isin(groups[:3])].mag_key.nunique())
print(a[a.assigned& (a.tree=='beta')].groupby('mag_key').branch.nunique().value_counts())
print('GTDB',len(a[a.marker.notna()]))
print('D mask',x[x.collection.eq('GTDB')].ncbi_genome_category.value_counts())
yx=x[x.collection=='GTDB']
cx=[]
for key,v in yx.groupby(['marker','phylum']):
 vals=v[groups].gt(0).astype(int);g=vals.T@vals
 for i,first in enumerate(groups):
  for second in groups[i+1:]:
   cx.append([*key,first,second,len(v),g.loc[first,first],g.loc[second,second],g.loc[first,second]])
save(pd.DataFrame(cx,columns='marker phylum first second genomes n_first n_second n_both'.split()),'S5_joint.tsv')
u=protein('Gamma_per_locus').merge(a[['query_id','mag_key','phylum','marker']],validate='m:1')
z=u[u.marker.notna()].copy()
k=z[z.joint].groupby(['marker','removed']).mag_key.nunique()
save(k.reset_index(),'S12_removals.tsv')
print(k)
print('alpha beta gamma',yx[yx.phylum=='Halobacteriota'].query('gamma>0 & beta>0').shape)
print(yx.query('alpha>0 & beta>0').phylum.value_counts().head(5))
print('alpha beta ratio',yx.query('alpha>0 & beta>0').shape)
print('only3',x.query('alpha>0 & beta>0 & gamma>0').shape)
vv=rd('S7_groups');print(vv[vv.reference_names.isin(['CAS2','CcaA','UNP_P40881','CamH'])][['column','loci','genomes','GTDB_genomes','top_phylum','top_count','passed']])
print('GTDBphylum one',sum(vv.GTDB_phyla==1),sum(vv.GTDB_phyla>1))
