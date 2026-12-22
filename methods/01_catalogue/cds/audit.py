"""Descriptive reanalysis of predicted CDSs. No raw gene calls or species assignments are made."""
from pathlib import Path
import pandas as pd
import numpy as np
import hashlib, json
root = Path(__file__).resolve().parent
p = root / 'input'
out = root / 'tables'
out.mkdir(exist_ok=True)

def tab(name):
    return pd.read_csv(p/name,sep='\t',low_memory=False)
def save(df,name):
    df.to_csv(out/name,index=False,encoding='utf-8-sig',float_format='%.6f')
def digest(name):
    return hashlib.sha256((p/name).read_bytes()).hexdigest()

q=tab('CDS_environment.tsv.gz')
b=tab('catalogue.tsv.gz')
for t in (q,b):
    for k in ['mag_key','genome_id']:
        assert not t[k].isna().any() and t[k].is_unique
d=b.merge(q,on=['mag_key','genome_id'],validate='one_to_one',how='inner')
d=d.rename(columns={'total_predicted_proteins':'cds'})
assert len(d)==len(q)==len(b)==216744
assert d.old_scope.eq('include').all() and d.cds.gt(0).all() and d.cds.sum()==634368760
assert d.mapped.equals(d.grid_id.notna())
assert d.quality_70_5.equals((d.completeness>=70)&(d.contamination<=5))
assert d.quality_90_5.equals((d.completeness>=90)&(d.contamination<=5))
r70='representative_main70_5'
r90='representative_sensitivity90_5'
assert d.loc[d[r70],'quality_70_5'].all() and d.loc[d[r90],'quality_90_5'].all()
a=pd.read_csv(p/'assemblies.csv.gz',low_memory=False)
a=a[a.old_scope.eq('include')].rename(columns={'total_predicted_proteins':'cds'})
cols=['cds','contigs','completeness','contamination','N50',r70,r90]
for k in (r70,r90):
    assert a[k].isin([True,False]).all()
    a[k]=a[k].astype(bool)
assert np.array_equal(a[cols].sort_values(cols).to_numpy(dtype=float),d[cols].sort_values(cols).to_numpy(dtype=float))
s=json.loads((p/'ORF_input_summary.json').read_text())
assert len(d)==s['environment_MAGs'] and d.cds.sum()==s['environment_ORFs']
print('All 216,744 unique key pairs matched. Joint distribution verified against earlier assembly table.')
cohorts={'Environmental catalogue':d,'70/5 eligible':d[d.quality_70_5],'70/5 representatives':d[d[r70]],'90/5 eligible':d[d.quality_90_5],'90/5 representatives':d[d[r90]]}
def stats(v):
    h=v.cds.quantile([.25,.50,.75])
    return {'assemblies':len(v),'CDSs':v.cds.sum(),'CDSs_per_assembly_Q1':h[.25],'median_CDSs':h[.5],'CDSs_per_assembly_Q3':h[.75],'contigs':v.contigs.sum(),'N50_median_bp':v.N50.median(),'completeness_median':v.completeness.median(),'contamination_median':v.contamination.median(),'mapped':v.mapped.sum(),'cells':v.grid_id.nunique(),'CDS_over_20000':(v.cds>20000).sum()}
res=pd.DataFrame([dict(scope=label,**stats(v)) for label,v in cohorts.items()])
print(res.to_string(index=False));save(res,'01_catalogue.csv')
hab=pd.DataFrame([dict(scope=label,habitat=h,**stats(z)) for label,v in cohorts.items() for h,z in v.groupby('habitat4')])
for k,v in cohorts.items():
    h=hab[hab.scope.eq(k)]
    assert h.CDSs.sum()==v.cds.sum() and h.assemblies.sum()==len(v)
print(hab[['scope','habitat','assemblies','CDSs','median_CDSs','completeness_median','N50_median_bp']].to_string(index=False))
save(hab,'02_habitat.csv')
def compare(s,t):
    a,b=cohorts[s],cohorts[t]
    ga=set(a.grid_id.dropna());gb=set(b.grid_id.dropna())
    selected=a.mag_key.isin(b.mag_key)
    return {'baseline':s,'comparison':t,'common_MAGs':selected.sum(),'baseline_only_MAGs':(~selected).sum(),'comparison_only_MAGs':len(b)-selected.sum(),'common_cells':len(ga&gb),'baseline_only_cells':len(ga-gb),'comparison_only_cells':len(gb-ga),'common_CDSs':a.cds[selected].sum(),'CDS_total_ratio_pct':100*b.cds.sum()/a.cds.sum(),'common_cells_pct_of_baseline':100*len(ga&gb)/len(ga),'MAG_count_ratio_pct':100*len(b)/len(a)}
pairs=pd.DataFrame([compare(i+' eligible',i+' representatives') for i in ['70/5','90/5']]+[compare('70/5 representatives','90/5 representatives')])
save(pairs,'03_overlap.csv');print(pairs.to_string(index=False))
# Descriptive outlier check only. It does not edit any analysis set.
save(d.loc[d.cds>20000,['mag_key','genome_id','habitat4','cds','completeness','contamination','N50','contigs',r70,r90]].sort_values('cds',ascending=False),'04_high_CDS_review.csv')
print('Check without >20k rows',stats(d[d.cds<=20000]), d.loc[d.cds>20000,'cds'].sum()/d.cds.sum()*100)
v=tab('diamond_receipts.tsv')
receipt=json.loads((p/'diamond_acceptance.json').read_text())
assert digest('diamond_receipts.tsv')==receipt['source_shard_receipt_table_sha256']
assert v.source.nunique()==len(v)==receipt['source_shards'] and v.alignment_rows.sum()==receipt['original_DIAMOND_alignment_rows']
f=tab('s5_functional_coverage.tsv')
assert f.iloc[:6].sum(numeric_only=True)['aa']==f.iloc[-1].aa==341705
assert int(f.iloc[-1].pfam)+int(f.iloc[-1].ko)-int(f.iloc[-1].both_pass)+int(f.iloc[-1].neither)==341705
print('Archived original DIAMOND rows',v.alignment_rows.sum(),'in',len(v),'files. No environment-wide hit fraction inferred.')
print('Pfam and KO evidence covers a selected set of',int(f.iloc[-1].aa),'protein sequences.')
# Recheck the scope of lineage counts in the supplementary note.
g=d[d.GTDB_subset]
assert len(g)==97808
assert g.quality_70_5.sum()==86460 and g[r70].sum()==65634
assert g.quality_90_5.sum()==53930 and g[r90].sum()==43181
for mask,n in [(g.quality_70_5,202),(g[r70],200)]:
    assert g.loc[mask,['R226_domain','R226_phylum']].drop_duplicates().shape[0]==n
print('GTDB subset',g.groupby('R226_domain').R226_phylum.agg(['size','nunique']))
for label in ['Environmental catalogue','70/5 representatives','90/5 representatives']:
    e=hab.loc[(hab.scope==label)&(hab.habitat!='Unclassified')]
    assert e.sort_values('median_CDSs',ascending=False).habitat.tolist()==['Soil','Engineered','Marine','Inland water']
