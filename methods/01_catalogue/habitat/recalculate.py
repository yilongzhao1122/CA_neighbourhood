"""Recalculate the MAGdb summary from deidentified, joined genome records and release metadata."""
from pathlib import Path
import json
import pandas as pd
import numpy as np

base=Path(__file__).resolve().parent
def read(name):return pd.read_csv(base/'data'/name,low_memory=False)
def info(key):return json.loads((base/'data'/f'{key}.json').read_text(encoding='utf-8'))
def boolean(s):
    assert s.isin([True,False,'True','False']).all()
    return s.astype(str).eq('True')

def calculate():
    rel=info('release')
    project=info('projects')
    a=read('assemblies.csv.gz')
    coords=read('locations.csv.gz')
    source_ids=read('source_key.csv').set_index('source_key').group.to_dict()
    source_order=list(dict.fromkeys(source_ids.values()))
    prov=pd.DataFrame.from_dict(rel['source'],orient='index').join(pd.crosstab(a.study_id,a.old_scope))
    assert (prov[['include','excluded','unknown']].sum(axis=1)==prov.representatives).all()
    assert prov[['input_count','qc','representatives','include','excluded','unknown']].sum().tolist()==[430279,394758,361940,216744,139273,5923]
    assert prov.contigs.sum()==77877192 and prov.total_bp.sum()==1098998006810
    assert a.total_predicted_proteins.sum()==1049933635
    data=a[a.old_scope.eq('include')].copy()
    data['group']=data.study_id.map(source_ids)
    assert data.group.notna().all()
    data['mapped']=data.coord_status.eq('mapped')
    data['conflict']=data.coord_status.eq('conflict')
    data['unmapped']=data.coord_status.eq('unmapped')
    data['qc70']=(data.completeness>=70)&(data.contamination<=5)
    data['qc90']=(data.completeness>=90)&(data.contamination<=5)
    data['r70']=boolean(data.representative_main70_5)
    data['r90']=boolean(data.representative_sensitivity90_5)
    assert not (data.r70&~data.qc70).any() and not (data.r90&~data.qc90).any()
    data['both']=data.r70&data.r90
    data['assessed']=boolean(data.needs_RNA)
    data['strict_rna']=(data.completeness>90)&(data.contamination<5)
    assert (data.strict_rna|~data.assessed).all()
    data['n']=1
    sums=data.groupby('group')[['n','total_predicted_proteins','contigs','mapped','conflict','unmapped','qc70','r70','qc90','r90','both','assessed','strict_rna']].sum().astype(int)
    sums['pairs']=coords[source_order].gt(0).sum()
    p=pd.DataFrame(project['counts_by_source_catalogue'])
    sums['registered']=p.groupby(p.source_catalogue.map(source_ids)).project_resolved_MAGs.sum()
    sums=sums.loc[source_order]
    sums.loc['All']=sums.sum()
    sums.loc['All','pairs']=len(coords)
    assert list(sums.loc['All'])==[216744,634368760,60421241,185235,5175,26334,162597,111381,96886,69882,68221,81377,96807,7255,186917]
    assert (coords[source_order].sum()==sums.loc[source_order,'mapped']).all()
    assert (coords[source_order].sum(axis=1)==coords.genomes).all()
    assert (coords[source_order].gt(0).sum(axis=1)==coords.n_groups).all()
    med=['completeness','contamination','N50','contigs','total_predicted_proteins']
    srcmed=data.groupby('group')[med].median().reindex(source_order)
    srcmed.loc['All']=data[med].median()
    geo={'hemispheres':coords.groupby('hemisphere').genomes.sum().to_dict(),
         'at_least_100_pairs':int((coords.genomes>=100).sum()),'genomes_at_these_pairs':int(coords.loc[coords.genomes>=100,'genomes'].sum()),
         'shared_pairs':int((coords.n_groups>1).sum()),'genomes_at_shared_pairs':int(coords.loc[coords.n_groups>1,'genomes'].sum())}
    assert [geo['at_least_100_pairs'],geo['genomes_at_these_pairs'],geo['shared_pairs']]==[358,93899,1704]
    rr=data[data.assessed].copy()
    genes=['rRNA_5S_copies','rRNA_16S_copies','rRNA_23S_copies']
    assert rr[genes].notna().all().all()
    rr['three']=rr[genes].gt(0).all(axis=1)
    assert [*rr[genes].gt(0).sum(),rr.three.sum()]==read('d_rRNA.csv').detected.tolist()
    rr['bin'],cuts=pd.qcut(rr.N50,4,labels=['Q1','Q2','Q3','Q4'],retbins=True)
    parts={}
    for group in source_order+['All']:
        z=rr if group=='All' else rr.loc[rr.group.eq(group)]
        counts=z.groupby('bin',observed=False).three.agg(['sum','size'])
        parts[group]={str(q):[int(x['sum']),int(x['size'])] for q,x in counts.iterrows()}
    assert np.array_equal(cuts,[2777,21112,43726,106141,8693925])
    for group in ['GTDB','SPIRE','SMAG','GOMC','All']:
        assert (np.diff([x/y for x,y in parts[group].values()])>0).all()
    for group in ['Q1','Q2','Q3','Q4']:
        assert np.array_equal(np.sum([parts[g][group] for g in source_order],axis=0),parts['All'][group])
    assert sum(v[0] for v in parts['All'].values())==17403
    anchors=read('v4_anchor_groups.csv')
    cohorts=read('S2c_retention.csv')
    assert list(anchors[['loci','aa','protein_clusters']].sum())==[110679,82237,3080]
    assert (cohorts.clusters==cohorts.multiple_groups+cohorts.one_group).all()
    assert list(cohorts.genomes)==[216744,162597,111381,96886,69882]
    cross=read('v4_source_transitions.csv')
    assert (cross.initial_clusters==cross[['absent','one_source','multiple_sources']].sum(axis=1)).all()
    e=read('e_checkpoints.csv').set_index('checkpoint')
    gain=e.loc['All','expected_all']-e.loc['3/4','expected_all']
    single=e.loc['All','difference']-e.loc['3/4','difference']
    assert round(100*single/gain,1)==88.3
    assert np.isclose(read('S1b_intersections.csv').expected.sum(),read('S1_S3_union.csv').iloc[0].expected_union)
    results={'provenance':prov.to_dict('index'),'sources':sums.to_dict('index'),'medians':srcmed.to_dict('index'),
             'coordinates':geo,'rRNA_by_N50':parts,'bin_limits_bp':cuts.tolist(),
             'sequence_totals_by_scope':a.groupby('old_scope').total_predicted_proteins.sum().to_dict(),
             'expectation_last_quarter':{'increase':gain,'single_genome_contribution':single}}
    for label,df in [('environment',data),('representatives70',data[data.r70]),('representatives90',data[data.r90])]:
        results[label]=df[med].quantile([.25,.5,.75]).to_dict()
    return results
if __name__=='__main__':
    report=json.dumps(calculate(),indent=2,ensure_ascii=False)+'\n'
    ref=base/'verified.json'
    if ref.exists():
        assert json.loads(report)==json.loads(ref.read_text(encoding='utf8')), 'Results differ from the saved version'
        print('All saved numerical summaries reproduced.')
    else:ref.write_text(report,encoding='utf8')
