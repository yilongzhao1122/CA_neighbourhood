"""Check reported totals, table transitions and saved intervals, without drawing new samples."""
import json
from pathlib import Path
import pandas as pd
import numpy as np
BASE=Path(__file__).resolve().parent
DATA=BASE/'data'
def read(name):
    return pd.read_csv(DATA/(name+'.csv'))
def load(name):
    return json.loads((DATA/(name+'.json')).read_text(encoding='utf8'))
def interval(series):
    assert len(series)==2000
    return np.quantile(series,[0.025,0.975],method='inverted_cdf').tolist()
r=load('release')
f=load('filter_audit')
assert f['n_50_10']-f['n_50_5']==f['n_diff']==39564
assert sum(r['failures'].values())==430279
assert r['failures']['pass']==394758
batches=read('drep_batches')
assert batches.parameter_digest.nunique()==1
assert batches.groupby('stage').size().tolist()==[40,13]
assert batches.groupby('stage')[['inputs','winners']].sum().values.tolist()==[[394758,385225],[385225,361940]]
assert (batches.groupby('stage').inputs.max().values<=[10000,30000]).all()
tr=pd.DataFrame(r['traceability']).groupby('traceability_level')['count'].sum()
assert tr.to_dict()=={'dataset':15695,'genome':306726,'sample':39519}
assert r['overview']['n']-r['duplicates']==349178
assert r['clustering']['final_representatives']-r['clustering']['cluster_size_distribution']['1']==28201
for k,v in [('excluded',139273),('unknown',5923)]:assert sum(load('scope_notes')[k].values())==v
tax=load('classification')
assert sum(x[1] for x in tax['available_domains'])+tax['missing']==r['overview']['n']
g=tax['environmental_GTDB_R226']
assert g['bacterial']+g['archaeal']==97808
p=load('projects')
assert sum(v for k,v in p['registration_status_counts'].items() if k.startswith('resolved_'))==186917
check=load('comparison')
assert check['GUNC_scored_MAGs']+check['GUNC_unscored_quality_MAGs']==162597
assert check['skani_bilateral_AF30_ANI95_pairs']+check['additional_identical_pairs']==check['observed_unique_pairs']==51805
for k,n,npair in [('hypersaline soda lake sediment',958,4),('marine hydrothermal vent',1115,39)]:
    assert read('GTDB_habitat_examples').set_index('isolation_source').loc[k].tolist()==[n,n,npair]
v4=pd.read_csv(DATA/'anchors_reviewed.tsv',sep='\t').set_index('group')
assert v4.loc['all',['loci','aa','mags','visible10','targets','known_MAG']].tolist()==[110679,82237,83583,37830,21528,19223]
assert (v4.drop('all')[['loci','aa','mags']].sort_index().values==read('v4_anchor_groups').set_index('CA_class')[['loci','aa','mags']].sort_index().values).all()
for fname,size,shown in [('f_intersections',3080,2901),('S2b_intersections',2684,2561)]:
    a=read(fname)
    assert a.clusters.sum()==size and a[a.shown].clusters.sum()==shown
for key in ['S1','S3_70','S3_90']:
    draws=read(key+'_draws')
    for row in read(key+'_by_source').itertuples():
        assert interval(draws[row.group])==[row.lower,row.upper]
c=read('v4_breadth_controls')
draws=read('v4_breadth_draws')
for row in c.itertuples():
    if row.scope=='v4':
        selection=draws.loc[(draws.threshold==row.threshold)&(draws.design==row.design),row.outcome]
        assert interval(selection)==[row.lower,row.upper]
    if row.outcome=='any_source':assert row.observed>row.expected
    if row.outcome=='multiple_sources':assert row.observed<row.expected
print('Release, cohort, source labels, v4 figures and sampling intervals verified.')
