"""A single long-form worksheet for Supplementary Note 1. Keep input, release and environmental counts separate."""
from analysis import pd,info,out,x,t,r,read
items=[]
def add(section,scope,metrics,unit='records'):
    for name,v in metrics.items():
        assert int(v)==v
        items.append([section,scope,name,int(v),unit])
z=info('release')
add(1,'Release attribution',pd.DataFrame(z['traceability']).groupby('traceability_level')['count'].sum().to_dict())
add(1,'Input quality',z['failures'])
q=info('filter_audit')
add(1,'Input sensitivity',{k:q[k]for k in ['n_50_10','n_50_5','n_diff']})
add(1,'Release',{'passing 90/5':z['quality']['hq_numeric'],'original domain label':info('classification')['rank_availability']['d'],**dict(info('classification')['available_domains'])})
add(1,'Release',{'assembly length':z['overview']['bp']},'bp')
add(1,'Release',{'all':z['overview']['contigs']},'contigs')
tax=read(t/'GTDB_R226.csv')
add(1,'GTDB R226',tax.groupby('domain').MAGs.sum().to_dict())
add(1,'GTDB R226',tax.groupby('domain').size().to_dict(),'phyla')
c=z['clustering']
add(2,'Release',{'first round':c['round1_distinct_representatives'],'second round':c['final_representatives'],'one input':c['cluster_size_distribution']['1'],'multiple inputs':c['final_representatives']-c['cluster_size_distribution']['1'],'cross-collection':c['cross_dataset_clusters'],'assemblies in skani pairs':z['assemblies_in_pairs']})
add(2,'Release',{'distinct FASTA digests':z['overview']['n']-z['duplicates']},'SHA-256 digests')
add(2,'Release',{'identical FASTA':z['duplicates'],'skani':z['residual_pairs']},'pairs')
add(2,'Environmental catalogue',{'possible duplicates by metadata':x.ikey.duplicated().sum()},'pairs')
for k,v in info('scope').items():add(3,'Screen '+k,v)
p=info('projects')
add(3,'Project assignments',p['registration_status_counts'])
add(3,'Project assignments',{'resolved':p['resolved_registered_project_MAGs'],'unresolved':p['unresolved_registered_project_MAGs'],'conflicts included under run priority':p['assembly_and_run_primary_project_disagreement_MAGs']})
add(3,'Project assignments',{'registered projects':p['registered_project_groups']},'BioProjects')
v=read(r/'locations.csv.gz')
add(3,'Earlier map',{'placed':v.genomes.sum(),'no usable coordinates':26334,'conflicting':5175})
add(3,'Earlier map',{'all':len(v),'multiple sources':v.n_groups.gt(1).sum()},'coordinate pairs')
add(3,'Reviewed map',x['mode'].value_counts().to_dict())
a=read(t/'a_source.csv')
add(3,'Reviewed map',{'occupied':len(a),'multiple sources':a.n_groups.gt(1).sum(),'at least 100 MAGs':a.genomes.ge(100).sum()},'cells')
add(3,'Reviewed map',{'north of equator':a[a.final_lat>0].genomes.sum(),'in cells with at least 100 MAGs':a[a.genomes>=100].genomes.sum()})
y=x[x.quality_90_5]
un=y[~(y.needs_RNA&y[['rRNA_5S_copies','rRNA_16S_copies','rRNA_23S_copies']].notna().all(axis=1))]
bound=un.completeness.eq(90)|un.contamination.eq(5)
add(4,'90/5 rRNA',{'eligible':len(y),'unassessed before adding boundary records':(~bound).sum(),'unassessed boundary':bound.sum(),'unassessed total':len(un),'assessed':len(y)-len(un),**read(t/'d_rRNA.csv').set_index('marker').detected.to_dict()})
add(5,'70/5',info('edges'),'edges or pairs')
add(5,'Selection',{'selected at 70/5':x.representative_main70_5.sum(),'selected at 90/5':x.representative_sensitivity90_5.sum(),'both':(x.representative_main70_5 & x.representative_sensitivity90_5).sum(),'only at 90/5':(~x.representative_main70_5 & x.representative_sensitivity90_5).sum()})
for _,row in read(t/'retention.csv').iterrows():add(6,row.cohort,{k:row[k] for k in ['clusters','single','shared','all_six','single_MAG']},'PCs')
out(pd.DataFrame(items,columns=['Note_1_section','scope','metric','value','unit']),'Note_1_counts')
print(len(items),'audit rows')
