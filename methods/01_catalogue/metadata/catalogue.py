"""Aggregate by the audited habitat assignments, retaining unclassified records for global totals."""
from analysis import *
for key in ['b_settings','b_quality','b_flow','habitat_colours','Supplementary_Table_1','catalogue_evidence']:
    shutil.copyfile(r/(key+'.csv'),t/(key+'.csv'))
assert read(r/'b_flow.csv').genomes.tolist()==[430279,394758,361940,216744]
grid=x[x.mapped].groupby(['grid_id','grid_lat','grid_lon','group']).size().unstack(fill_value=0)[labels]
grid['n_groups']=grid.gt(0).sum(axis=1);grid['genomes']=grid[labels].sum(axis=1)
grid=grid.reset_index().rename(columns={'grid_lat':'final_lat','grid_lon':'final_lon'})
assert ((grid[['final_lat','final_lon']]*2)%1==0).all().all()
assert len(grid)==2886 and grid.genomes.sum()==188145
assert grid[grid.final_lat>0].genomes.sum()==166621
assert grid.genomes.ge(100).sum()==368 and grid[grid.genomes>=100].genomes.sum()==142283
out(grid,'a_habitat')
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
src['contigs']=list(x.groupby('group').contigs.median().loc[labels])+[x.contigs.median()]
src['rRNA_assessed']=list(rna.groupby('group').size().reindex(labels,fill_value=0))+[len(rna)]
src['percent_70']=100*src.rep70/src.qc70
src['percent_90']=100*src.rep90/src.qc90
src['carrier_percent']=100*src.carriers/src.genomes
out(src,'overview_habitat');out(src.iloc[:-1],'c_habitat')
out(src[['group','genomes','qc70','rep70','qc90','rep90','both','percent_70','percent_90']],'selection_by_habitat')
out(x.groupby(['habitat4','decision']).size().rename('MAGs').reset_index(),'habitat_decisions')
out(x.groupby(['habitat4','mode'],dropna=False).size().rename('MAGs').reset_index(),'mapping_coverage')
g=l.groupby('CA_class').agg(loci=('PC','size'),distinct_sequences=('aa','nunique'),MAGs=('id','nunique'),PCs=('PC','nunique'))
base=read(r/'group_counts.csv').set_index('CA_class')
pd.testing.assert_frame_equal(g.sort_index(),base[g.columns].sort_index())
out(base.reset_index(),'group_counts')
v=read(r/'provenance_flow.csv')
assert v.input_count.sum()==430279 and v.failed_QC.sum()==35521 and v.not_selected_dRep.sum()==32818
assert (v.representatives==v.include+v.excluded+v.unknown).all()
# Only released, included records carry habitat annotations. Never back-assign them to excluded records.
order=['Input assemblies','Passed QC','Released','Included','Excluded','Pending','Failed QC','Removed by dRep']
totals=[v[k].sum() for k in ['input_count','qc','representatives','include','excluded','unknown','failed_QC','not_selected_dRep']]
assert totals==[430279,394758,361940,216744,139273,5923,35521,32818]
out(pd.DataFrame({'stage':order+labels,'records':totals+list(src.genomes.iloc[:-1])}),'flow_totals')
# Whole-catalogue and habitat PC counts use the same cluster IDs. A grey record adds no habitat.
allm=pairs.groupby(['PC','group']).size().unstack(fill_value=0)[labels]
shared_ids=breadth(allm).loc[lambda a:a>=2].index
seen=l[l.group.isin(named)]
assert seen.PC.nunique()==2705
st2=[]
for group in labels+['Assigned']:
    mask=x.group==group if group!='Assigned' else x.group.isin(named)
    g=x[mask];q=l[l.id.isin(g.id)]
    st2.append([group,len(g),g.mapped.sum(),len(q),q.aa.nunique(),q.id.nunique(),q.PC.nunique(),
              q[q.PC.isin(shared_ids)].PC.nunique() if group!=unknown else None])
for title,(name,pool) in zip(['All MAGs','70/5 eligible','70/5 selected','90/5 eligible','90/5 selected'],pools.items()):
    q=l[l.id.isin(pool.id)]
    z=describe(name,pool,q)
    st2.append([title,len(pool),pool.mapped.sum(),len(q),q.aa.nunique(),q.id.nunique(),q.PC.nunique(),z['shared']])
st=pd.DataFrame(st2,columns='group MAGs mapped loci sequences carriers PCs shared_PCs'.split())
st['shared_PCs']=st.shared_PCs.astype('Int64')
out(st,'Supplementary_Table_2')
# Table 39 follows each stage using its own PC-by-MAG-by-habitat incidence.
eligible=l[l.id.isin(pools['qc70'].id)]
rep=l[l.id.isin(pools['representatives'].id)]
full=rep[rep.full_window]
paired=full[full.paired70]
selected=paired[paired.main70]
stages={'All environmental MAGs':l,'MAGs meeting 70/5':eligible,'70/5 representatives':rep,'Complete windows':full,'≥5 eligible controls':paired,'Selected anchors':selected}
assert [len(k) for k in stages.values()]==[110679,88792,62053,24887,23826,21528]
assert [k.id.nunique() for k in stages.values()]==[83583,66657,46205,20108,19223,19223]
assert [k.PC.nunique() for k in stages.values()]==[3080,2742,2684,1597,1560,1510]
assert not selected.duplicated(['id','CA_class']).any()
st39=[];stagegroups=[]
for name,z in stages.items():
    sub=describe(name,x[x.id.isin(z.id)],z)
    st39.append(sub)
    for group in labels:
        q=z[z.group==group]
        stagegroups.append([name,group,len(q),q.id.nunique(),q.PC.nunique()])
out(pd.DataFrame(st39)[['cohort','loci','carriers','clusters','assigned','shared','all_four','single','unknown']],'Supplementary_Table_39')
out(pd.DataFrame(stagegroups,columns='stage habitat loci carriers PCs'.split()),'window_coverage')
# Figure 2 and the numerical data for the habitat panel.
d=[]
for name,mag in {'All':x,**{h:x[x.group==h] for h in labels},'Bacteria':x[x.R226_domain=='Bacteria'],'Archaea':x[x.R226_domain=='Archaea']}.items():
    q=l[l.id.isin(mag.id)]
    for k in ['any',*base.index]:
        loc=q if k=='any' else q[q.CA_class==k]
        n=loc.id.value_counts()
        d.append([name,k,len(mag),len(loc),len(n),100*len(n)/len(mag),(n>=2).sum(),n.max() if len(n) else 0])
d=pd.DataFrame(d,columns='scope group screened loci carriers percent multicopy max_copies'.split())
out(d,'Fig2ab_detection')
assert x.groupby('R226_domain').R226_phylum.nunique().to_dict()==dict(Archaea=21,Bacteria=183)
assert x.R226_domain.value_counts().to_dict()=={'Bacteria':91957,'Archaea':5851}
out(x.groupby(['R226_domain','R226_phylum']).size().rename('MAGs').reset_index(),'R226_phyla')
sens=[]
for title,classes in [('Primary',x.habitat4),('Without soil study evidence',x.without_soil_study)]:
    zz=l.copy()
    zz['group']=zz.id.map(pd.Series(classes.values,index=x.id))
    sub=describe(title,x,zz)
    sub['assigned_MAGs']=classes.isin(named).sum()
    sens.append(sub)
out(pd.DataFrame(sens),'habitat_sensitivity')
print(st.to_string(index=False));print(pd.DataFrame(st39)[['cohort','clusters','assigned','shared','all_four','single','unknown']])
