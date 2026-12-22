"""Flanking genes at the original MAG loci and validation denominators.
All inputs in MAG_windows are MAG-only snapshots, retrieved with the downstream review, checked by locus and molecular identifiers.
"""
from pathlib import Path
import pandas as pd, numpy as np, duckdb,itertools,hashlib
root=Path(__file__).resolve().parents[1]
d=root/'source_data';i=root/'inputs';r=i/'Reader'
def read(name):return pd.read_table(d/(name+'.tsv'))
def save(x,name):x.to_csv(d/(name+'.tsv'),sep='\t',index=False,na_rep='NA')
def pq(p):return duckdb.read_parquet(str(p)).df()
M=pq(i/'MAG_windows/old_focus_members.parquet')
F=pq(i/'MAG_windows/family_map.parquet')[['fid','family_id']]
assert F.fid.is_unique and F.family_id.is_unique
W=M.merge(F,on='fid',how='left',validate='m:1')
by=read('TableS21_enriched_arrangements')
assert len(M)==39580 and len(M)==len(W)
assert W.groupby(['stratum','pid','target']).relative_ORF.nunique().eq(20).all()
l=pd.read_table(r/'s6/guide/all_loci.tsv.gz')
l=l[l.main70].set_index('query_id')
M0=W[['target','stratum','mag_key','wid']].drop_duplicates().merge(l.reset_index(),left_on='target',right_on='query_id',validate='1:1')
assert M0.target.nunique()==W.target.nunique()
assert M0.mag_key_x.eq(M0.mag_key_y).all() and M0.stratum.eq(M0.CA_class).all() and M0.wid_x.eq(M0.wid_y).all()
# Distinct positive windows for each named case must account exactly for all original occurrences.
signed=read('TableS31_partner_positions')
def verify_windows(w):
    u=w[['stratum','pid','target']].drop_duplicates().groupby(['stratum','pid']).size()
    exp=by.set_index(['group','id']).anchors_with_pattern.reindex(u.index)
    np.testing.assert_array_equal(u.values,exp.values)
    v=w.merge(signed,left_on=['stratum','pid','relative_ORF'],right_on=['group','id','offset'],suffixes=('','_sig'),validate='m:1')
    assert len(v)==sum(u.values*by.set_index(['group','id']).partners.reindex(u.index).values)
    assert (v.family_id==v.family).all() and v.same_strand.eq(v.same_strand_sig).all()
    return v
focus=__CA_PATTERN_005__
region=W[W.pid==focus].copy()
core=verify_windows(region)
old=read('TableS24_member_evidence').query('pid==__CA_PATTERN_005__ and t==1')
assert len(core)==len(old)==516
cols=['target','mag_key','relative_ORF','neighbor_id','same_strand','family_id','aa_sha256','center_gap_bp']
assert len(old[cols].merge(core[cols],on=cols,validate='1:1'))==516
C=read('TableS23_CsoSCA_loci')
C=C[C.main70 & C.resolved_pair.eq(1)].set_index('query_id')
assert set(C.index)==set(region.target) and C.mag_key.nunique()==258
assert region.same_strand.astype(bool).eq(region.strand.eq(region.target.map(l.strand))).all()
assert (region.relative_ORF.gt(0)==(region.cds_from.gt(region.target.map(l.cds_from))==region.target.map(l.strand).eq('+'))).all()
# Family membership for additional copies is distinct from an individual protein annotation.
shell=old.loc[old.relative_ORF==3,'family_id'].unique().item()
rbc=old.loc[old.relative_ORF==-3,'family_id'].unique().item()
shells=region[region.family_id.eq(shell)&region.same_strand.eq(1)]
assert shells.target.nunique()==258
print('Opposite-strand matches among 258 windows',int((region.family_id.eq(shell)&region.same_strand.eq(0)).sum()))
for j in range(-10,11):
    if j: C['shell_%+d'%j]=C.index.isin(shells.loc[shells.relative_ORF.eq(j),'target'])
C['ranks']=shells.groupby('target').relative_ORF.apply(lambda arr:','.join('%+d'%k for k in sorted(arr)))
C['n_shell']=shells.groupby('target').size()
C['upstream']=C[['shell_%+d'%j for j in range(-10,0)]].any(axis=1)
C['adjacent']=C['shell_+4']
C['outside']=C['shell_-4']
C['triple']=C[['shell_+4','shell_+5']].all(axis=1)
C['strict']=C.jk_flips.eq(0)
assert C['shell_+3'].all() and not (C.upstream & C.adjacent).any()
C['extra']=np.select([C.upstream,C.adjacent],['upstream','plus_four'],default='no_other')
assert C.loc[C.extra=='no_other','n_shell'].eq(1).all()
keys='mag_key phylum genus study_id broad GUNC_status completeness jk_flips ranks n_shell upstream adjacent outside triple extra'.split()
save(C[keys].reset_index(),'TableS34_shell_positions')
save(shells[['target','relative_ORF','neighbor_id','cds_from','cds_to','strand','aa_sha256','family_id','center_gap_bp']].sort_values(['target','relative_ORF']),'shell_ORFs')
ctab=C.groupby(['phylum','ranks']).agg(n=('mag_key','size'),genera=('genus','nunique'),studies=('study_id','nunique'),blocks=('broad','nunique')).reset_index()
save(ctab,'shell_patterns')
print(ctab.to_string(index=False))
# Exact intersections of the five individually significant pairs with the focal pair.
matches=[]
for v in read('alternative_positions').itertuples():
    f=set(C.index)
    for part in v.signed_positions_family_SHA256_orientation.split(','):
        j,k=part.split(':')
        f=f&set(region.loc[region.relative_ORF.eq(int(j)) & region.same_strand.eq(int(k[-1]=='→')) & region.family_id.eq(k[:-1]),'target'])
    assert len(f)<=v.anchors_with_pattern
    matches.append([v.id,v.leftmost,v.rightmost,v.anchors_with_pattern,len(f),v.anchors_with_pattern-len(f)])
save(pd.DataFrame(matches,columns='id leftmost rightmost total joint_with_minus3_plus3 outside_minus3_plus3'.split()),'shell_intersections')
print('Overlaps',matches)
# Remove one whole observed group per draw; records without the group label are not included in that analysis.
rows=[]
for ph in ['Cyanobacteriota','Pseudomonadota']:
    q=C[C.phylum==ph]
    for k,a in [('Primary',q),('No placement reversal',q[q.strict]),('Not flagged by GUNC',q[q.GUNC_status=='tested_not_flagged']),('At least 90% complete',q[q.completeness>=90])]:
        for col in ['upstream','outside','adjacent','triple']:
            rows.append([ph,k,col,len(a),a[col].sum(),a[col].mean(),a.genus.nunique(),a.study_id.nunique(),a.broad.nunique(),None,None,None])
    for unit in ['study_id','genus','broad']:
        a=q.dropna(subset=[unit])
        for col in ['upstream','outside','adjacent','triple']:
            cnt=a.groupby(unit)[col].agg(['sum','size'])
            ps=(a[col].sum()-cnt['sum'])/(len(a)-cnt['size'])
            assert len(cnt)>1
            rows.append([ph,'Leave one out',col,len(a),a[col].sum(),a[col].mean(),a.genus.nunique(),a.study_id.nunique(),a.broad.nunique(),unit,ps.min(),ps.max()])
rob=pd.DataFrame(rows,columns='phylum subset event n occurrences fraction genera studies blocks leave_out_unit minimum maximum'.split())
save(rob,'TableS35_shell_sensitivity')
print(rob[((rob.phylum=='Pseudomonadota')&(rob.event=='adjacent'))|((rob.phylum=='Cyanobacteriota')&(rob.event=='upstream'))].to_string(index=False))
# Cross-group hits shared by alpha-CA and delta-like anchors. Verify both the expected and the absent family-position pairs.
shared=read('shared_fixed_arrangements')
z=shared[shared.group.isin(['alpha','delta'])]
select=W[W.pid.isin(z.id)&W.stratum.isin(z.group)]
verify_windows(select)
five=signed[signed.id.isin(z.id)&signed.group.isin(z.group)][['offset','family','same_strand','uniform_annotation']].drop_duplicates().sort_values('offset')
assert len(five)==5 and five.same_strand.all()
assert set(itertools.combinations(five.offset,2))==set(zip(z.leftmost,z.rightmost))
records=[]
for key,sub in select.groupby('target'):
    q=sub.drop_duplicates(['relative_ORF','fid','same_strand']).set_index('relative_ORF')
    assert len(q)==20
    keep=[x.offset for x in five.itertuples() if q.loc[x.offset].same_strand==1 and q.loc[x.offset].family_id==x.family]
    col=key
    y=z[(z.leftmost.isin(keep))&(z.rightmost.isin(keep))&(z.group==l.loc[key].CA_class)]
    assert set(y.id)==set(sub.pid)
    records.append([key,l.loc[key].mag_key,l.loc[key].CA_class,l.loc[key].genus,l.loc[key].study_id,l.loc[key].CA_subgroup,len(keep),len(y),*map(int,five.offset.isin(keep))])
Q=pd.DataFrame(records,columns=['query_id','MAG','group','genus','study','subgroup','n_positions','n_pairs']+['position_%+d'%j for j in five.offset])
assert Q.MAG.is_unique
Q=Q.sort_values(['group','n_positions','genus','query_id'],ascending=[True,False,True,True])
save(Q,'TableS36_shared_loci');save(five,'shared_five_families')
print(Q.groupby(['group','genus','n_positions'],dropna=False).size())
print('positions, studies, genera, total',Q.n_positions.value_counts().to_dict(),Q.study.nunique(),Q.genus.nunique(),len(Q))
# Window length in bp is measured only for arrangements with complete archived coordinates.
ids=[__CA_PATTERN_005__,__CA_PATTERN_006__,__CA_PATTERN_008__,__CA_PATTERN_007__,__CA_PATTERN_001__]
Z=verify_windows(W[(W.pid.isin(ids))&(W.stratum.isin(['beta','iota_MICAH']))&((W.pid!=__CA_PATTERN_001__)|(W.stratum=='iota_MICAH'))])
Z['from_original']=np.maximum(Z.cds_from,Z.target.map(l.cds_from))-np.minimum(Z.cds_to,Z.target.map(l.cds_to))-1
assert Z.from_original.eq(Z.center_gap_bp).all()
G=Z.pivot(index=['stratum','pid','target'],columns='relative_ORF',values='center_gap_bp')
gaps=[]
for (gp,pid,t),a in G.iterrows():
    v=a.dropna();assert len(v)==2
    gaps.append([gp,pid,t,*v.index,*v.values,v.max(),int(v.max()<100),int(v.max()>5000)])
D=pd.DataFrame(gaps,columns='group id query_id offset_1 offset_2 gap_1_bp gap_2_bp larger_gap_bp both_under_100bp either_over_5000bp'.split())
old=read('TableS30_physical_distances')
assert len(D.merge(old,validate='1:1'))==len(old)==483
save(D,'TableS37_selected_distances')
s=D.groupby(['group','id','offset_1','offset_2']).agg(n=('query_id','size'),first_median=('gap_1_bp','median'),second_median=('gap_2_bp','median'),under_100=('both_under_100bp','sum'),over_5000=('either_over_5000bp','sum')).reset_index()
save(s,'selected_distance_stats')
print(s.to_string(index=False))
# Prevent overlap between original group tests and repeated tests from being mistaken for a retention denominator.
A=[]
for model in ['validation','sym_validation']:
    for rule in ['clean','center_block']:
        u=pd.read_table(r/'s3'/model/rule/'summary.tsv')
        u=u[u.fam=='fixed']
        for k,b in [('All',u),*list(u.groupby('stratum'))]:
            j=b[b.result=='tested']
            A.append([model,rule,k,b.hypotheses.sum(),b.selected.sum(),j.hypotheses.sum(),j.selected.sum(),j.both05.sum(),j.confirmed_by.sum()])
h=pd.DataFrame(A,columns='assignment restriction group hypotheses discovery_BH informative_all informative_discovery_BH both_BH discovery_BH_holdout_BY'.split())
base=read('TableS29_holdout')
assert len(h[h.group=='All'].merge(base,left_on=['assignment','restriction','hypotheses','discovery_BH','informative_all','both_BH','discovery_BH_holdout_BY'],right_on=['assignment','restriction','hypotheses','selected','tested','both_BH','discovery_BH_holdout_BY']))==4
save(h,'TableS38_holdout_by_group')
print(h[h.group=='All'].to_string(index=False))
trace=pd.read_table(r/'s3/trace/symmetric/summary.tsv')
assert trace.n.sum()==544136 and trace.main_by_unique_strict.sum()==210
save(trace,'holdout_crosswalk')
print('ok')

