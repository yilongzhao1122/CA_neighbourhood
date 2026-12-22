"""Recount any-model detection from archived predictions and verify every grouping."""
from pathlib import Path
import pandas as pd
import numpy as np
import gzip, hashlib
P=Path(__file__).resolve().parent
I=P/'input'; D=P/'data'; S=P/'sources'
for p in [D,S]:p.mkdir(exist_ok=True)
def read(x,idx='mag_key'):
    d=pd.read_csv(next(I.glob(x+'*.tsv.gz')),sep='\t',low_memory=False)
    return d.set_index(idx,verify_integrity=True) if idx else d
def save(d,fn):d.to_csv(fn,index=False,encoding='utf-8-sig',float_format='%.8f')
for line in (I/'archive_SHA256SUMS.txt').read_text(encoding='utf-8-sig').splitlines():
    digest,n=line.split(maxsplit=1)
    f=I/(n+'.gz')
    if f.exists():assert hashlib.sha256(gzip.decompress(f.read_bytes())).hexdigest()==digest
c=read('catalogue_216744')
g=read('catalogue_records')
x=read('03_')
gap=read('01_')
models=read('02_',None)
m=read('08_')
assert c.index.equals(g.index) and len(g)==216744
assert set(x.index)==set(g.index[(g.completeness>=90)&(g.contamination<=5)]) and len(x)==96886
assert len(gap)==15509 and set(gap.index)==set(x.index[~x.old_included])
for f,h in [('n50','N50'),('habitat4','habitat4'),('completeness','completeness'),('contamination','contamination')]:
    assert np.array_equal(x[f],g.loc[x.index,h])
assert (g.loc[x.index,'needs_RNA']==x.old_included).all()
assert not models.duplicated(['run_key','model']).any() and len(models)==20441
dual=x.result_source.eq('dual_pending_domain')
hold=x.result_source.eq('existing_identity_hold')
assert x.index[hold].tolist()==['__CA_MAG_001__']
genes=['5S','16S','23S']; metrics=genes+['All']
assert x.loc['__CA_MAG_001__',['rRNA_'+h+'_copies' for h in genes]].tolist()==[0,1,1]
arch=(I/'__CA_MAG_001__.gff').read_text()
assert [arch.count('Name='+h+'_rRNA') for h in genes]==[0,1,1]
def detect(measure):
    cols=['rRNA_'+t+'_'+measure for t in genes]
    by_model={}
    for model in ['bac','arc']:
        v=x[cols].copy()
        k=gap[gap.primary_model.isin([model,'dual']) & gap.result_source.ne('existing_identity_hold')]
        calls=models[models.model.eq(model)].set_index('run_key',verify_integrity=True)
        assert set(calls.index)==set(k.run_key)
        raw=calls.loc[k.run_key,cols].values
        assert np.array_equal(raw,k[[model+'_'+h for h in cols]].values)
        v.loc[dual]=gap.loc[x.index[dual],[model+'_'+h for h in cols]].values
        single=k.index[k.primary_model.eq(model)]
        assert np.array_equal(v.loc[single,cols],k.loc[single,[model+'_'+h for h in cols]])
        assert v.notna().all().all() and (v>=0).all().all()
        z=v.gt(0);z.columns=genes
        # Joint detection must be established separately within a model.
        z['All']=z.all(axis=1)
        by_model[model]=z
    a,b=by_model.values()
    return (a|b),a,b
y,bac,arc=detect('copies')
strict,_,_=detect('nonpartial')
dis=bac.ne(arc).any(axis=1)
joint=bac.All.ne(arc.All)
assert set(m.index)==set(x.index[dis]) and joint.sum()==37 and dis.sum()==352
assert y.sum().tolist()==[53878,42398,30651,19904]
assert y.loc[x.old_included].sum().tolist()==[44881,36094,26772,17403]
cuts=x.n50.quantile([.25,.50,.75]).to_list()
qs=['Q1','Q2','Q3','Q4']
q=pd.cut(x.n50,[-np.inf]+cuts+[np.inf],labels=qs,right=True).astype(str)
assert q.equals(x.n50_all_quartile)
order=pd.read_csv(I/'habitat_colours.csv').group.tolist()
def row(z,t='All'):
    n=len(z); hits=int(z[t].sum())
    return dict(metric=t,n=n,hits=hits,pct=100*hits/n,display_pct=f'{100*hits/n:.1f}')
a=pd.DataFrame([row(y,h) for h in metrics])
save(a,D/'Fig1d_rRNA.csv')
b=[];groups=[]
for h in ['Pooled']+order:
    mask=x.index.isin(x.index) if h=='Pooled' else x.habitat4.eq(h)
    groups.append(dict(group=h,**row(y[mask])))
    for label in qs:
        b.append(dict(group=h,quartile=label,**row(y[mask & q.eq(label)])))
b=pd.DataFrame(b)
assert b.groupby('group',sort=False).pct.apply(lambda z:z.is_monotonic_increasing).all()
assert (b[b.group=='Pooled'].set_index('quartile')[['n','hits']]==b[b.group!='Pooled'].groupby('quartile')[['n','hits']].sum()).all().all()
save(b,D/'FigS1b_joint_by_N50.csv')
save(pd.DataFrame(groups),D/'joint_by_group.csv')
bounds=x.groupby(q).n50.agg(['size','min','max']).reset_index()
bounds.columns=['quartile','n_records','min_observed_bp','max_observed_bp']
bounds['from_bp_inclusive']=[1]+[int(z)+1 for z in cuts]
bounds['through_bp_inclusive']=[int(z) for z in cuts]+['unbounded']
save(bounds,D/'FigS1b_N50_boundaries.csv')
boxes=pd.read_csv(I/'d_boxes.csv');pts=pd.read_csv(I/'d_points.csv',float_precision='round_trip')
pts.insert(1,'mag_key',c.index[pts.id-1])
for r in boxes.itertuples():
    assert np.allclose(c[r.key].quantile([0,.25,.5,.75,1])/r.divisor,[r.minimum,r.q1,r.median,r.q3,r.maximum])
    assert np.array_equal(c.loc[pts.mag_key,r.key],pts[r.key])
assert np.array_equal(c.loc[pts.mag_key,'habitat4'],pts.group)
save(boxes,D/'Fig1d_boxes.csv');pts.to_csv(D/'Fig1d_points.csv',index=False)
base=x[['genome_id','habitat4','n50','n50_all_quartile','result_source','identity_not_confirmed']].join(y.astype(int).add_prefix('detected_'))
base['model_disagrees']=dis;base['joint_disagrees']=joint
base.to_csv(D/'record_calls.tsv.gz',sep='\t',compression={'method':'gzip','mtime':0})
t=base.loc[dis|hold].join(x[['run_key','sha256']]).join(bac.loc[dual].astype(int).add_prefix('bac_')).join(arc.loc[dual].astype(int).add_prefix('arc_'))
t['action']=np.where(t.index=='__CA_MAG_001__','verify assembly identity','resolve domain independently')
save(t.reset_index(),D/'review_353.csv')
print(a);print(b.head(4));print('groups',groups)
sensitivity=[]
for title,z in [('any_prediction',y),('nonpartial_off_edge',strict),('exclude_identity_conflict',y[~hold]),('confirmed_MAG',y[~x.identity_not_confirmed]),('dual',y[dual]),('new_gaps',y[~x.old_included])]:
    for qq in ['Pooled']+qs:
        z1=z if qq=='Pooled' else z.loc[q.loc[z.index].eq(qq)]
        sensitivity.append(dict(definition=title,quartile=qq,**row(z1)))
sens=pd.DataFrame(sensitivity)
save(sens,D/'sensitivity.csv');print(sens[sens.quartile=='Pooled'])
def section(f):return pd.read_csv(I/f)
for f in ['overview_habitat.csv','c_habitat.csv']:
    z=section(f);z['rRNA_assessed']=z.qc90
    save(z,S/f)
z=section('catalogue_evidence.csv')
z=z[z.scope!='90/5 rRNA']
save(pd.concat([z,pd.DataFrame([['90/5 rRNA',k,v,'records'] for k,v in dict(eligible=len(x),assessed=len(x),**dict(zip(metrics,a.hits))).items()],columns=z.columns)]),S/'catalogue_evidence.csv')
z=a.rename(columns=dict(metric='gene',hits='detected',n='assessed',pct='percent'))[['gene','detected','assessed','percent']]
save(z,S/'rRNA_detection.csv')
z.insert(0,'group','All')
save(z.rename(columns=dict(gene='marker'))[['group','assessed','marker','detected','percent']],S/'d_rRNA.csv')
z=b.rename(columns=dict(n='assessed',hits='all_three',pct='percent'))[['group','quartile','assessed','all_three','percent']]
z['group']=z.group.replace('Pooled','All')
save(z,S/'rRNA_by_N50.csv')
save(z.merge(bounds[['quartile','from_bp_inclusive','through_bp_inclusive']],on='quartile'),S/'rRNA_quartiles.csv')
p=pd.DataFrame(groups)[['group','n','hits','pct']];p.insert(2,'assessed',p.n);p.insert(3,'omitted',0);p.insert(4,'assessed_pct',100)
save(p,S/'rRNA_coverage_by_habitat.csv')
z=x[['result_source']].join(g[['collection']])
tab=pd.crosstab(z.collection,z.result_source,margins=True)
save(tab.reset_index(),S/'rRNA_provenance_check.csv')
w=read('locus_flags',None)
assert len(w)==110679 and w.full_window.sum()==37830 and w.main70.sum()==21528
w=w[w.mag_key.isin(x.index)].copy()
w['quartile']=w.mag_key.map(q)
z=w.groupby('quartile').agg(loci=('mag_key','size'),full_window_loci=('full_window','sum')).reset_index()
z['window_percent']=100*z.full_window_loci/z.loci
z=z.merge(b[b.group=='Pooled'][['quartile','n','hits','pct']],on='quartile')
save(z,S/'04_N50_RNA_and_windows.csv')
print('linked windows'); print(z)
save(pd.crosstab(x.result_source,g.loc[x.index,'collection']).reset_index(),S/'01_RNA_coverage.csv')
