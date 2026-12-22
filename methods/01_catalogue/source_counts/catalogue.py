"""Compile the source ledger and independent checks on coverage, selection and rRNA."""
from analysis import r,t,info,read,pd,np,labels,x,out,pools,shutil,palette,l
for k in ['source_colours','b_flow','b_quality','b_settings']:
    shutil.copyfile(r/(k+'.csv'),t/(k+'.csv'))
rel=info('release');a=read(r/'release_index.csv.gz')
legacy=read(r/'locations.csv.gz')
assert len(legacy)==7255 and legacy.genomes.sum()==185235 and legacy.n_groups.gt(1).sum()==1704
p=info('projects')
assert p['registered_project_groups']==6300 and p['resolved_registered_project_MAGs']==186917
assert sum(v for k,v in p['registration_status_counts'].items() if k.startswith('resolved_'))==186917
assert p['assembly_and_run_primary_project_disagreement_MAGs']==56
q=pd.DataFrame.from_dict(rel['source'],orient='index').join(pd.crosstab(a.study_id,a.old_scope))
q=q.rename_axis('key').reset_index()
q['source']=['GTDB','SPIRE','Mengyin','Collection only','SMAG','GOMC','GMR','GROWdb','Early-life gut','COVID-19 cohort','Vaginal collection']
assert list(q.key)==['gtdb_legacy','spire_2024','mengyin_legacy','legacy_unresolved','smag_2023','gomc_2024','gmr_2025_rep','growdb_2025','elgg_2022','covid19_2022','vmgc_2024']
q['input']=np.where(q.source.isin(['SPIRE','GMR']),q.source,'Archive')
assert (q[['include','excluded','unknown']].sum(axis=1)==q.representatives).all()
assert q[['input_count','qc','representatives','include','excluded','unknown']].sum().tolist()==[430279,394758,361940,216744,139273,5923]
assert [q.total_bp.sum(),q.contigs.sum(),a.total_predicted_proteins.sum()]==[1098998006810,77877192,1049933635]
out(q,'provenance')
env=a[a.old_scope=='include']
assert [env.total_predicted_proteins.sum(),env.contigs.sum()]==[634368760,60421241]
assert list(env.total_predicted_proteins.quantile([.25,.5,.75]))==[1893,2781,3729]
assert sum(info('scope')['excluded'].values())==139273 and sum(info('scope')['unknown'].values())==5923
assert pd.DataFrame(rel['traceability']).groupby('traceability_level')['count'].sum().to_dict()==dict(genome=306726,sample=39519,dataset=15695)
b=read(r/'drep_batches.csv')
assert b.groupby('stage').size().tolist()==[40,13]
assert b.groupby('stage').inputs.sum().tolist()==[394758,385225]
assert b.groupby('stage').winners.sum().tolist()==[385225,361940]
assert (b.groupby('stage').inputs.max().values<=[10000,30000]).all()
assert b[['primary_ANI','secondary_ANI','min_coverage','coverage_method','engine']].drop_duplicates().values.tolist()==[[.90,.95,.30,'larger','skani']]
assert [rel['duplicates'],rel['residual_pairs'],rel['assemblies_in_pairs']]==[12762,134230,219892]
assert rel['overview']['n50_percentiles_bp']['p50']==30077.5 and rel['quality']['hq_numeric']==193780
assert info('classification')['rank_availability']['d']==197171
u=x[x.group=='GTDB']
assert u.taxonomy.eq('R226').all() and u.groupby('domain').phylum.nunique().to_dict()==dict(Archaea=21,Bacteria=183)
out(u.groupby(['domain','phylum']).size().rename('MAGs').reset_index().sort_values('MAGs',ascending=False),'GTDB_R226')
grid=x[x.mapped].groupby(['grid_id','grid_lat','grid_lon','group']).size().unstack(fill_value=0)[labels]
grid['n_groups']=grid.gt(0).sum(axis=1);grid['genomes']=grid[labels].sum(axis=1)
grid=grid.reset_index().rename(columns={'grid_lat':'final_lat','grid_lon':'final_lon'})
assert ((grid[['final_lat','final_lon']]*2)%1==0).all().all()
assert len(grid)==2886 and grid.genomes.sum()==188145 and (grid.n_groups>1).sum()==1259
assert grid[grid.final_lat>0].genomes.sum()==166621
assert grid.genomes.ge(100).sum()==368 and grid[grid.genomes>=100].genomes.sum()==142283
out(grid,'a_source')
zz=x[x.jitter.notna()].copy()
assert len(zz)==200
out(zz[['id','group','completeness','contamination','N50','contigs','jitter']],'d_points')
boxes=[]
for k in ['completeness','contamination','N50','contigs']:
    div=1000 if k=='N50' else 1
    scale='log' if k in ('N50','contigs') else 'linear'
    boxes.append(['All',k,scale,div,len(x),*list(x[k].quantile([0,.25,.5,.75,1])/div)])
out(pd.DataFrame(boxes,columns='group key scale divisor n minimum q1 median q3 maximum'.split()),'d_boxes')
n90=pools['qc90']
fields=['rRNA_5S_copies','rRNA_16S_copies','rRNA_23S_copies']
rna=n90[n90.needs_RNA & n90[fields].notna().all(axis=1)].copy()
assert len(rna)==81377 and len(n90)-len(rna)==15509
boundary=n90.completeness.eq(90)|n90.contamination.eq(5)
assert int(boundary.sum())==79 and not n90.loc[boundary,'needs_RNA'].any()
assert n90[fields].notna().all(axis=1).sum()==81378
rna['three']=rna[fields].gt(0).all(axis=1)
rna['quartile'],cuts=pd.qcut(rna.N50,4,labels=['Q1','Q2','Q3','Q4'],retbins=True)
assert list(cuts[1:4])==[21112,43726,106141]
hits=[*rna[fields].gt(0).sum(),rna.three.sum()]
assert hits==[44881,36094,26772,17403]
out(pd.DataFrame(dict(group='All',assessed=len(rna),marker=['5S','16S','23S','All'],detected=hits,percent=np.array(hits)*100/len(rna))),'d_rRNA')
rows=[];quart=[]
for k in [*labels,'All']:
    g=x if k=='All' else x[x.group==k]
    h=l if k=='All' else l[l.group==k]
    rows.append([k,len(g),g.mapped.sum(),g.completeness.median(),g.contamination.median(),g.N50.median()/1000,
      len(h),h.id.nunique(),h.aa.nunique(),h.PC.nunique(),g.quality_70_5.sum(),g.representative_main70_5.sum(),
      g.quality_90_5.sum(),g.representative_sensitivity90_5.sum(),(g.representative_main70_5&g.representative_sensitivity90_5).sum(),palette.get(k,'#111111')])
    a=rna if k=='All' else rna[rna.group==k]
    for j,sub in a.groupby('quartile',observed=False):
        quart.append([k,j,len(sub),sub.three.sum(),100*sub.three.mean()])
q=pd.DataFrame(quart,columns=['group','quartile','assessed','all_three','percent'])
assert q[q.group=='All'].all_three.tolist()==[2096,3145,4141,8021]
out(q,'rRNA_by_N50')
src=pd.DataFrame(rows,columns='group genomes mapped completeness contamination N50_kb loci carriers sequences PCs qc70 rep70 qc90 rep90 both colour'.split())
out(src,'overview_source');out(src.iloc[:-1],'c_source')
print('Source, release, geospatial, taxonomic, project and rRNA checks passed.')
