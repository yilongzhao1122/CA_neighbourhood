"""Reproduce the four habitat decisions and measure the effect of alternative labels.
The environmental inclusion set, candidate clusters and representative IDs remain fixed.
"""
from analysis import *
from functools import lru_cache

ev=x.merge(read(r/'metadata_tags.tsv.gz','\t').fillna(''),on='mag_key',validate='1:1')
assert ev.id.equals(x.id)

@lru_cache(None)
def choose(tags):
    tags=set(tags.split(' | '))
    options=tags.intersection(named)
    if len(options)>1: return unknown,'conflicting classes'
    if 'Outside or transitional' in tags:return unknown,'transitional or coastal'
    if 'Host' in tags and 'Soil' not in tags:return unknown,'host or culture'
    if options:return next(iter(options)),'single class'
    if 'Other environment' in tags:return unknown,'outside four or nonspecific'
    return unknown,'insufficient description'

recheck=pd.DataFrame(ev.matches.map(choose).tolist(),columns=['habitat','reason'])
assert recheck.habitat.equals(ev.candidate_class)
q=recheck.habitat[recheck.habitat.ne(unknown)&ev.sample_group.ne(0)].groupby(ev.sample_group).nunique()
clash=ev.sample_group.isin(q[q>1].index)
recheck.loc[clash]=[unknown,'same sample, conflicting habitats']
assert recheck.habitat.equals(ev.habitat4) and recheck.reason.equals(ev.decision)
gut=ev.gut_field.ne('')&ev.habitat4.ne(unknown)
assert gut.sum()==288 and ev.loc[gut,'gut_BioSample'].nunique()==8
out(ev.loc[gut,['mag_key','id','gut_BioSample','gut_field','habitat4','quality_70_5','representative_main70_5']],'gut_field_review')
out(ev.loc[gut].groupby(['gut_BioSample','gut_field','habitat4']).size().rename('MAGs').reset_index(),'gut_field_summary')
wide=(ev.gut_field.ne('')|ev.host_tag|ev.animal_label)
variants={'Primary':ev.habitat4,'No soil study evidence':ev.without_soil_study,
    'Set gut labels aside':ev.habitat4.mask(gut,unknown),
    'Set host tags, animal and gut labels aside':ev.habitat4.mask(wide,unknown)}
data=[];sums=[]
for title,classes in variants.items():
    group=pd.Series(classes.values,index=ev.id)
    for cohort,pool in pools.items():
        seen=l[l.id.isin(pool.id)].copy()
        seen['group']=seen.id.map(group)
        matrix=seen.drop_duplicates(['PC','id']).groupby(['PC','group']).size().unstack(fill_value=0)[labels]
        w=breadth(matrix)
        sizes=pool.id.map(group).value_counts()[named]
        target={'qc70':'representatives','qc90':'strict'}.get(cohort,cohort)
        rep_size=pools[target].id.map(group).value_counts()[named]
        depth=int(rep_size.min())
        prob=hypergeom.sf(0,sizes.to_numpy()[None,:],matrix[named].to_numpy(),depth)
        union=(1-(1-prob).prod(axis=1)).sum()
        one=sum((prob[:,k]*np.delete(1-prob,k,axis=1).prod(axis=1)).sum() for k in range(4))
        obs=(w>=2).sum()
        random_shared=np.nan
        if cohort in ('qc70','qc90'):
            m=hypergeom.pmf(0,sizes.to_numpy()[None,:],matrix[named].to_numpy(),rep_size.to_numpy()[None,:])
            random_shared=(1-m.prod(axis=1)).sum()-sum(((1-m[:,k])*np.delete(m,k,axis=1).prod(axis=1)).sum() for k in range(4))
        anchor=seen[seen.main70] if cohort=='representatives' else None
        s39=describe('anchors',pool,anchor) if anchor is not None else {}
        sums.append([title,cohort,sizes.sum(),(w>0).sum(),(w==1).sum(),obs,(w==4).sum(),depth,union,union-one,random_shared,s39.get('shared'),s39.get('all_four')])
        for j,name in enumerate(named):
            sub=seen[seen.group==name]
            data.append([title,cohort,name,sizes[name],sub.id.nunique(),100*sub.id.nunique()/sizes[name],sub.PC.nunique(),depth,prob[:,j].sum()])
checks=pd.DataFrame(sums,columns='rule cohort assigned_MAGs assigned_PCs one_habitat shared all_four depth union_equal_depth shared_equal_depth matched_expected_shared_in_selection selected_anchor_shared selected_anchor_all_four'.split())
values=pd.DataFrame(data,columns='rule cohort habitat MAGs carriers carrier_pct PCs depth expected'.split())
np.testing.assert_allclose(checks.iloc[:5].shared,read(t/'retention.csv').shared)
np.testing.assert_allclose(checks.iloc[:5].union_equal_depth,read(t/'equal_depth.csv').union)
np.testing.assert_allclose(values.iloc[:20].expected,read(t/'by_habitat.csv').expected)
out(checks,'metadata_sensitivity');out(values,'metadata_sensitivity_by_habitat')
print(checks.query("cohort=='screened'")[['rule','assigned_MAGs','assigned_PCs','shared','all_four','shared_equal_depth']].to_string(index=False))
print('Reconstructed all labels and decisions from metadata tags.')
