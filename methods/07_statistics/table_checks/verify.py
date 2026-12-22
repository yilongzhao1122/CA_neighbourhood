"""Run from the extracted source-data folder with Python 3, NumPy and pandas."""
import hashlib
from pathlib import Path
import pandas as pd
import numpy as np
home=Path(__file__).resolve().parent
folder=home/'tables'
def load(tag):
    return pd.read_csv(next(folder.glob(tag+'_*.tsv')),sep='\t',low_memory=False,float_precision='round_trip')
def by(logp):
    p=np.array(logp, dtype=float)
    order=np.argsort(p)
    n=len(p)
    ranks=np.arange(1,n+1,dtype=float)
    values=p[order]+np.log(n/ranks)+np.log((1/ranks).sum())
    result=np.empty(n)
    result[order]=np.exp(np.minimum(0,np.minimum.accumulate(values[::-1])[::-1]))
    return result
for line in (home/'SHA256SUMS.txt').read_text().splitlines():
    digest,path=line.split('  ',1)
    assert hashlib.sha256((home/path).read_bytes()).hexdigest()==digest,path
print('Checksums passed.')
a=load('01b')
b=load('01d')
assert len(a)==a.mag_key.nunique()==111381 and len(b)==62053
assert (a.candidate_loci>0).sum()==b.mag_key.nunique()==46205
assert b.full_window.sum()==24887 and b.paired70.sum()==23826
d=load('02b')
assert set(d.target)==set(b.loc[b.main70,'query_id'])
assert len(d)==21528 and d.MAG.nunique()==19223 and not d.duplicated(['code','MAG']).any()
cc=d.retained_controls.str.split(',')
assert (cc.str.len()==d.retained_m).all() and cc.explode().nunique()==95150 and d.retained_m.sum()==95208
t=load('02c')
assert len(t)==544136 and not t.duplicated(['screen','arrangement_id']).any()
q=by(np.log(t.MAG_p))
assert np.allclose(q,t.MAG_BY_q,atol=0,rtol=3e-6)
assert np.array_equal(t.MAG_BY_q<=.05,q<=.05)
m=load('03a')
keys=['screen','arrangement_id']
j=m.merge(t[q<=.05],on=keys,validate='one_to_one')
assert len(j)==len(m)==(q<=.05).sum()==27999
assert (j.anchors_with_pattern==j.anchor_hits).all() and (j.controls_with_pattern==j.control_hits).all()
assert ((m.named_genera>=2)&(m.studies>=2)).sum()==11490
del t,q,j
families=load('03e')
assert len(families)==3599 and families.all_unannotated.sum()==262 and families.priority.sum()==74
pr=load('03c')
assert len(pr)==690
iv=pr[pr.example==4]
assert [iv.mag_key.nunique(),iv.genus.count(),iv.genus.nunique(),iv.study_id.nunique()]==[210,196,52,109]
pp=pr[pr.example==6]
assert len(pp)==15 and pp.study_id.nunique()==5 and (pp.genus=='Erythrobacter').sum()==14
assert iv.study_id.count()==197 and pp.study_id.count()==14
assert load("03b").assigned_study_loci_in_example.tolist()==pr.groupby("example").study_id.count().tolist()
a=load('03f')
assert (a.accepted_ko=='K00906').sum()==209 and (a.accepted_ko=='K00253').sum()==210
print('Tables 1–3 passed, including the MAG BY decision for each of the 544,136 fixed tests.')
s=load('04b')
assert s.groupby('set_id').paired70.sum().to_dict()==dict(discovery=15053,holdout=6665,project_missing=2108)
s=load('05a')
s=s[(s.assignment=='sym_validation')&(s.restriction=='clean')]
assert s[s.group!='All'].iloc[:,3:].sum().tolist()==s[s.group=='All'].iloc[0,3:].tolist()==[295048,66214,59242,28672,3101,1430]
t=load('05b')
assert t.groupby('Fig4_example').replicated_BH.sum().to_dict()=={1:0,4:2,6:1}
assert (t.replicated_BY_sensitivity==((t.discovery_BH_q<=.05)&(t.held_BY_q<=.05))).all()
tt=load('05c')
assert tt.groupby(['screen','discovery_id']).size().eq(2).all()
g=load('06b')
assert len(g)==662
for i in ['1','2']:
    gap=g[['cds_from','from_bp_'+i]].max(axis=1)-g[['cds_to','to_bp_'+i]].min(axis=1)-1
    assert (gap==g['gap_bp_'+i]).all()
assert g.loc[g.example==4,['gap_bp_1','gap_bp_2']].median().tolist()==[38.5,14]
assert (g.loc[g.example==6,['gap_bp_1','gap_bp_2']].min(axis=1)>6000).sum()==15
print('Tables 4–6 passed, including all 1,324 boundary distances.')
p=load('07b')
assert len(p.merge(m,on=keys,validate='one_to_one'))==len(p)==27999
u=load('07f')
assert len(u)==239327
recalculated=by(u.ln_p.fillna(0))
valid=u.ln_p.notna()
assert np.allclose(recalculated[valid],u.isolate_BY_q[valid],rtol=1e-9,atol=0)
assert (p.kid.map(dict(zip(u.kid,recalculated))).le(.05)==p.enriched).all()
assert (p.recurred.sum(),p.informative.sum(),(p.recurred&p.informative).sum(),p.enriched.sum())==(9076,7882,7850,1567)
h=load('07d')
assert (p.kid.map(h.groupby('kid').size()).fillna(0)==p.hits).all()
h=h[h.enriched]
assert [len(h),h.oid.nunique(),h.accession.nunique(),h.groupby('kid').oid.agg(frozenset).nunique()]==[38061,2091,1704,631]
a=load('08b')
assert len(a)==1129 and a.accession.nunique()==941 and len(load('08c'))==15
assert a.local.sum()==355 and a.near_2.sum()==344
assert (a.window.map(load('08d').groupby('window').size()).fillna(0)==a.n_local).all()
c=a[a.marker=='CynS']
assert len(c)==746 and c.local.sum()==214 and c.genus.nunique()==158
assert c.state.isin(['same_replicon_distal','other_replicon_only']).sum()==483
assert round(c.groupby('genus').local.mean().mean()*100,1)==11.0
for name,total,hits in [('Pseudomonas',104,95),('Bradyrhizobium',179,0)]:
    x=c[c.genus==name]
    assert (len(x),x.pf_local.sum(),(x.pf_replicon>0).all())==(total,hits,True)
r=load('08f')
r=r[r.callable&~r.ambiguous]
assert len(r)==51 and r.families.eq('CsoSCA').sum()==44
p=load('09c')
assert p.seq.nunique()==18 and p.groupby('marker').local.agg(['size','sum']).values.tolist()==[[19,19],[20,1]]
assert p.loc[(p.marker=='CynS')&p.local,'family'].tolist()==['α-CA']
car=load('10a')
assert len(car)==40 and car.accession.nunique()==34
assert car.local_offsets.eq(1).sum()==34 and car.local_offsets.isna().sum()==5
m=load('10b')
s=m.loc[m.local_windows==1,'strain']
assert len(m)==6 and len(s)==4
f=load('10c')
f=f[f.strain.isin(s)]
rub=f[f.rel.isin([-2,-1])].groupby(['strain','rel']).aa_sha256.agg(['count','nunique'])
assert len(rub)==8 and rub['count'].eq(2).all() and rub['nunique'].eq(1).all()
assert set(f[(f.rel==1)&f.pseudo.eq(1)].strain)=={'QBS1','QBS3'}
print('Tables 7–10 passed, including the isolate BY correction, location counts and paired Rubisco checksums.')
