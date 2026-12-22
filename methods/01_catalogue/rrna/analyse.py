"""Reproduce the BiomeMAG panels from frozen *predictions*, without classifying genomes.
Run with python analyse.py. MAG records, not file-model calls, are the unit.
"""
from pathlib import Path
import gzip, hashlib, json
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parent
I=ROOT/'input'
OUT=ROOT/'data'
OUT.mkdir(exist_ok=True)
def read(prefix, index='mag_key'):
    df=pd.read_csv(next(I.glob(prefix+'*.tsv.gz')),sep='\t',low_memory=False)
    return df.set_index(index,verify_integrity=True) if index else df
def save(df,name):
    df.to_csv(OUT/(name+'.csv'),index=False,encoding='utf-8-sig',float_format='%.8f')
def ensure_equal(x,y):
    assert np.array_equal(np.asarray(x),np.asarray(y)), 'Tables do not match'
for line in (I/'archive_SHA256SUMS.txt').read_text(encoding='utf-8-sig').splitlines():
    digest,file=line.split(maxsplit=1)
    if (I/(file+'.gz')).is_file():
        assert hashlib.sha256(gzip.decompress((I/(file+'.gz')).read_bytes())).hexdigest()==digest

catalogue=read('catalogue')
all90=read('03_')
gap=read('01_')
model=read('02_',['run_key','model'])
index_check=read('08_')
assert (len(catalogue),len(all90),len(gap),len(model))==(216744,96886,15509,20441)
for cut,n in [(70,162597),(90,96886)]:
    taken=(catalogue.completeness>=cut)&(catalogue.contamination<=5)
    assert taken.sum()==n and taken.equals(catalogue[f'quality_{cut}_5'])
eligible=catalogue.loc[catalogue.quality_90_5]
assert set(eligible.index)==set(all90.index)
eligible=eligible.loc[all90.index]
for a,b in [('genome_id','genome_id'),('habitat4','habitat4'),('N50','n50'),('completeness','completeness'),('contamination','contamination'),('old_RNA_included','old_included')]:
    ensure_equal(eligible[a],all90[b])
assert set(gap.index)==set(all90.index[~all90.old_included])
for c in ['genome_id','sha256','habitat4','n50','result_source','run_key']:
    ensure_equal(gap[c], all90.loc[gap.index,c])
genes=['5S','16S','23S']
measures=genes+['All']
old=all90.old_included
dual=all90.result_source.eq('dual_pending_domain')
held=all90.result_source.eq('existing_identity_hold')
single=all90.result_source.eq('new_prior_domain')
assert (old.sum(),single.sum(),dual.sum(),held.sum())==(81377,4935,10573,1)
assert all90.index[held].tolist()==['__CA_MAG_001__']
assert all90.loc[dual,'run_key'].nunique()==7928 and all90.loc[single,'run_key'].nunique()==4585
for gene in genes:
    field='rRNA_'+gene+'_copies'
    ensure_equal(eligible.loc[old,field],all90.loc[old,field])
    assert all90.loc[dual,field].isna().all()
# Reconcile file/model outputs with each MAG copy, including all fragment/edge flags.
used=set()
for key in ['bac','arc']:
    part=gap[(gap.primary_model.isin([key,'dual']))&~gap.result_source.eq('existing_identity_hold')]
    keys=[(k,key) for k in part.run_key]
    used.update(keys)
    pred=model.loc[keys]
    for gene in genes:
        label='rRNA_'+gene+'_'
        fields=[label+x for x in ['fragment','edge','nonpartial']]
        ensure_equal(pred[fields].sum(axis=1),pred[label+'copies'])
        for f in fields+[label+'copies']:
            ensure_equal(pred[f],part[key+'_'+f])
            one=part.loc[part.primary_model.eq(key)]
            ensure_equal(one[key+'_'+f],all90.loc[one.index,f])
assert used==set(model.index)

# Recalculate the entire catalogue panel, checking the archived 200 plotted IDs.
boxes=pd.read_csv(I/'d_boxes.csv')
points=pd.read_csv(I/'d_points.csv',float_precision='round_trip')
assert len(points)==points.id.nunique()==200
points.insert(1,'mag_key',catalogue.index[points.id-1])
for b in boxes.itertuples():
    observed=catalogue[b.key].quantile([0,.25,.5,.75,1]).values/b.divisor
    assert np.allclose(observed,[b.minimum,b.q1,b.median,b.q3,b.maximum])
    ensure_equal(catalogue.loc[points.mag_key,b.key],points[b.key])
ensure_equal(catalogue.loc[points.mag_key,'habitat4'],points.group)
save(boxes,'Fig1d_boxes')
summary=catalogue.groupby('habitat4').agg(n_records=('N50','size'), median_contig_N50_bp=('N50','median'),median_contigs=('contigs','median')).reset_index()
summary.loc[len(summary)]=['Pooled',len(catalogue),catalogue.N50.median(),catalogue.contigs.median()]
save(summary,'assembly_by_habitat')
points.to_csv(OUT/'Fig1d_points.csv',index=False)
# Pooled empirical quantiles. Never split ties. Never recalculate by habitat.
qnames=['Q1','Q2','Q3','Q4']
cuts=all90.n50.quantile([.25,.5,.75]).values
quart=pd.cut(all90.n50,[-np.inf,*cuts,np.inf],labels=qnames,right=True).astype(str)
ensure_equal(quart,all90.n50_all_quartile)
groups=pd.read_csv(I/'habitat_colours.csv').group.tolist()
check=read('06_',None)
for r in check.itertuples():
    z=(quart==r.n50_all_quartile)&all90.habitat4.eq(r.habitat4)
    assert (z.sum(),(z&old).sum())==(r.target,r.old_included)
cutie=all90.groupby(quart).n50.agg(['size','min','max']).reset_index()
cutie.columns=['quartile','n_records','min_observed_bp','max_observed_bp']
cutie['from_bp_inclusive']=[1,*list(np.floor(cuts).astype(int)+1)]
cutie['through_bp_inclusive']=[*list(np.floor(cuts).astype(int)),'no upper limit']
save(cutie,'FigS1b_N50_boundaries')
# A model gives one 3-component vector. Compute the joint indicator WITHIN
# that vector. The two vectors are never pooled into a hybrid call.
def make_calls(metric):
    vectors=[]
    for k in ['bac','arc']:
        fields=[f'rRNA_{g}_{metric}' for g in genes]
        v=all90[fields].copy()
        v.loc[dual]=gap.loc[all90.index[dual],[k+'_'+j for j in fields]].to_numpy()
        assert not v.isna().any().any() and v.min().min()>=0
        v.columns=genes
        present=v.gt(0)
        present['All']=present.all(axis=1)
        vectors.append(present.astype('int8'))
    left,right=vectors
    lower=np.minimum(left,right)
    upper=np.maximum(left,right)
    # Assembly identity unresolved. Do not attach archived 0,1,1 to this
    # assembly in the main estimates. Preserve the record in the denominator.
    lower.loc[held,:]=0
    upper.loc[held,:]=1
    return left,right,lower,upper
bac,arc,lo,hi=make_calls('copies')
_,_,clean_lo,clean_hi=make_calls('nonpartial')
ensure_equal(bac.loc[~dual,'All'].astype(bool),all90.loc[~dual,'all_three'].astype(bool))
ensure_equal(clean_lo.loc[~dual,'All'].astype(bool),all90.loc[~dual,'three_clean'].astype(bool))
deviates=dual & bac.ne(arc).any(axis=1)
joint=dual & bac.All.ne(arc.All)
assert set(index_check.index)==set(all90.index[deviates]) and set(index_check.index[index_check.joint_diff])==set(all90.index[joint])
assert (deviates.sum(),joint.sum())==(352,37)
assert set(eligible.index[eligible.domain.notna()&deviates])==set()
assert np.array_equal(bac.loc[old].sum().values,[44881,36094,26772,17403])
assert np.array_equal(bac.loc[single].sum().values,[2787,2011,1410,960])
# Percentage bounds are per outcome and descriptive. They are not confidence intervals.
def pct(a,b,n):
    a,b=f'{100*a/n:.1f}',f'{100*b/n:.1f}'
    return a if a==b else a+'–'+b
def stat(m,metric='All',L=lo,H=hi):
    n=int(m.sum())
    a,b=int(L.loc[m,metric].sum()),int(H.loc[m,metric].sum())
    return dict(metric=metric,n=n,min_hits=a,max_hits=b,unresolved=b-a,min_pct=a*100/n,max_pct=b*100/n,display_pct=pct(a,b,n))
base=old|single|dual|held
fig1=pd.DataFrame([stat(base,key) for key in measures])
save(fig1,'Fig1d_rRNA')
cells=[]
byhab=[]
for g in ['Pooled',*groups]:
    which=base if g=='Pooled' else all90.habitat4.eq(g)
    byhab.append(dict(group=g,**stat(which)))
    series=[]
    for q in qnames:
        selection=which & quart.eq(q)
        item=dict(group=g,quartile=q,**stat(selection))
        cells.append(item)
        series.append(item)
    for a,b in zip(series,series[1:]):
        assert a['max_pct']<b['min_pct'], 'Trend can change under model choice'
s1=pd.DataFrame(cells)
save(s1,'FigS1b_joint_by_N50')
save(pd.DataFrame(byhab),'joint_by_group')
for field in ['n','min_hits','max_hits','unresolved']:
    assert s1.loc[s1.group.eq('Pooled'),field].sum()==s1.loc[~s1.group.eq('Pooled'),field].sum()==int(fig1.loc[fig1.metric.eq('All'),field].iloc[0])
# Warnings concern the status of the original entries. They are distinct from model disagreements.
S=[]
for name,mask in [('all_90_5',base),('old_81377',old),('new_single_4935',single),('dual_10573',dual),
                  ('hold_1',held),('remove_hold',~held),('unflagged_assembly_type',~all90.identity_not_confirmed),
                  ('exclude_putative_isolate_and_hold',~all90.assembly_type.isin(['putative_isolate','conflict'])),
                  ('exclude_source_warnings',~all90.source_warning),('exclude_assembly_and_source_warnings',~(all90.identity_not_confirmed|all90.source_warning)),
                  ('fully_invariant_all_three_individual_calls',~(deviates|held)),('invariant_joint_call_only',~(joint|held))]:
    for h in measures:S.append(dict(scope=name,criterion='any hit',**stat(mask,h)))
# Sensitivity to taking the archived counts at face value (not used in any panel).
archLo,archHi=lo.copy(),hi.copy()
archLo.loc[held]=archHi.loc[held]=bac.loc[held].to_numpy()
for h in measures:S.append(dict(scope='including___CA_MAG_001___as_archived',criterion='any hit',**stat(base,h,archLo,archHi)))
for q in ['Pooled',*qnames]:
    mask=base if q=='Pooled' else quart.eq(q)
    S.append(dict(scope='90_5_'+q,criterion='nonpartial and off contig edges for each gene',**stat(mask,'All',clean_lo,clean_hi)))
    for name,mask2 in [('assembly_type_MAG',~all90.identity_not_confirmed),('no_assembly_or_source_warning',~(all90.identity_not_confirmed|all90.source_warning))]:
        S.append(dict(scope=name+'_'+q,criterion='any hit',**stat(mask&mask2)))
save(pd.DataFrame(S),'sensitivity')
warn=all90.groupby(['result_source','assembly_type','identity_not_confirmed','source_warning','domain_conflict']).size().reset_index(name='n_MAG_records')
save(warn,'identity_flags')
cols=['genome_id','sha256','run_key','habitat4','n50','n50_all_quartile','result_source','assembly_type','identity_not_confirmed','source_warning','audit_action']
t=all90[cols].copy()
for m in measures:
    t[m+'_lower']=lo[m]
    t[m+'_upper']=hi[m]
t.to_csv(OUT/'MAG_90_5_call_bounds.tsv.gz',sep='\t',compression={'method':'gzip','mtime':0})
todo=t.loc[deviates|held].copy()
todo['affects_joint']=(joint|held).loc[todo.index]
for m in measures:
    todo[m+'_bac']=bac[m].where(dual).astype('Int8')
    todo[m+'_arc']=arc[m].where(dual).astype('Int8')
for h in ['domain','source_domain_hint','source_link_type','host_marker']:
    todo[h]=eligible[h]
todo['priority']=np.where(todo.affects_joint,1,2)
todo['follow_up']=np.where(todo.result_source.eq('existing_identity_hold'),'check assembly identity and archived GFF','determine domain independently')
todo=todo.sort_values(['priority','sha256','genome_id']).reset_index()
save(todo,'review_all_353')
save(todo[todo.affects_joint],'review_joint_38')
files=todo[~todo.result_source.eq('existing_identity_hold')].groupby('sha256',sort=False).agg(run_key=('run_key','first'),n_records=('mag_key','size'),affects_joint=('affects_joint','max'),mag_keys=('mag_key',lambda x:'|'.join(x))).reset_index()
save(files,'review_235_files')
assert len(files)==235 and files.affects_joint.sum()==26
print(fig1.to_string(index=False))
print(s1[s1.group.eq('Pooled')].to_string(index=False))
print(pd.DataFrame(S).query("metric=='All'").iloc[[5,6,7,8,10,11,12,-3]].to_string(index=False))
print('Verified 216,744 records, original points, 96,886 rows, 20,441 model outputs and 24 pooled/stratified cells.')
