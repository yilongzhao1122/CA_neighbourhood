"""Recompute all case comparisons from locus calls, split membership and the original omission runs."""
from pathlib import Path
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
out = root / 'tables'
out.mkdir(exist_ok=True)
data = root / 'data'
def tsv(s):
    return pd.read_table(data / s)
def export(x,name):
    x.to_csv(out / (name+'.csv'),index=False,encoding='utf-8-sig')

trees = tsv("S6_trees.tsv").set_index('tree')
groups = tsv("S7_groups.tsv").set_index('column')
all_loci = pd.read_csv(data/'beta_gamma_loci.csv.gz',low_memory=False)
all_loci.group_number=all_loci.group_number.astype('Int64')
assert all_loci.query_id.is_unique and len(all_loci)==85016
assigned=all_loci[all_loci.group_number.notna()].copy()
assigned.group_number=assigned.group_number.astype(int)
assert len(assigned)==15094 and assigned.group_number.nunique()==50
assert (assigned.recurrent==assigned.group_number.map(groups.recurrent)).all()
assert (groups.recurrent==(groups.recovered==4)).all()
assert int(trees.assigned.sum())==18839 and int(trees.loci.sum())==110679
assert int(trees.domains.sum())==79338 and int(trees.references.sum())==118
occ=groups[groups.loci>0]
nonref=occ[occ.reference_names.isna()]
assert (len(occ),len(nonref),nonref.loci.sum())==(136,125,7446)
noref=assigned[assigned.reference_names.isna()]
assert (noref.group_number.nunique(),len(noref))==(43,3744)
for i,d in assigned.groupby('group_number'):
    assert len(d)==groups.loc[i,'loci']
    assert d.distinct_protein.nunique()==groups.loc[i,'proteins']
    assert d.mag_key.nunique()==groups.loc[i,'genomes']
    assert d.loc[d.phylum.notna(),'mag_key'].nunique()==groups.loc[i,'GTDB_genomes']
labels={'alpha_HHQ':'α-CA and η-like CA','beta':'β-CA (PF00484)','CsoSCA':'β-CA (CsoSCA)',
        'gamma':'γ-CA','delta':'δ-like CA','zeta':'ζ-like CA','theta':'θ-like CA',
        'iota_MICAH':'ι-like CA (PF27546)','iota_LCIP':'ι-like CA (LCIP63)'}
export(trees.loc[list(labels)].rename(index=labels).reset_index(),'Fig3_Extended1_domain_trees')
g=occ.reset_index().copy()
g.tree=g.tree.map(labels)
export(g[['column','tree','loci','proteins','genomes','reference_names','SH_aLRT','UFBoot','recovered','GTDB_genomes','GTDB_phyla','top_phylum','top_count']],'Fig3_Extended1_terminal_groups')
ref=tsv("source_blocked.tsv")
pairtests=ref[(ref.lane=='beta') & ref.id.isin(['CAref_CcaA','CynT'])].copy()
assert pairtests.support.all() and len(pairtests)==2
assert set(zip(pairtests.id,pairtests.best_positive))=={('CynT','CAref_CcaA'),('CAref_CcaA','CynT')}
export(pairtests,'Note2_reciprocal_withheld_proteins')
counts=all_loci.groupby(['domain_tree','best_match']).size().rename('all_loci').reset_index()
a=assigned.groupby('best_match').agg(assigned=('query_id','size'),groups=('group_number','nunique'))
a['recurrent_groups']=assigned[assigned.recurrent.eq(True)].groupby('best_match').group_number.nunique()
counts=counts.join(a,on='best_match').fillna(0).astype({c:int for c in a.columns})
assert (counts.groups>0).sum()==19 and (counts.groups>1).sum()==15
export(counts,'FigS8_all_reference_matches')
def pair_overlap(d):
    sets=[set(d.loc[d.best_match==m,'group_number']) for m in ['CynT','CcaA']]
    return sets[0],sets[1],sets[0]|sets[1],sets[0]&sets[1]
cyn,cca,union,shared=pair_overlap(assigned)
assert list(map(len,(cyn,cca,union,shared)))==[11,11,13,9]
B=assigned[assigned.group_number.isin(union)].copy()
C=assigned[assigned.best_match=='Cam'].copy()
C['all_in_group']=C.group_number.map(groups.loci)
beta=[]
for i,z in B.groupby('group_number'):
    gg=groups.loc[i]
    p=z[['mag_key','phylum']].dropna().drop_duplicates().phylum.value_counts()
    n=z.best_match.value_counts()
    beta.append(dict(group_number=i,loci=len(z),CynT=n.get('CynT',0),CcaA=n.get('CcaA',0),other=len(z)-n.get('CynT',0)-n.get('CcaA',0),
                     alternative_trees=gg.recovered,reference=gg.reference_names,GTDB_MAGs=p.sum(),leading_phylum=p.index[0],leading_MAGs=p.iloc[0]))
beta=pd.DataFrame(beta).sort_values('loci',ascending=False).set_index('group_number')
assert list(beta.loc[23,['loci','CynT','CcaA','other']])==[1220,660,559,1]
assert nonref.loci.idxmax()==23 and beta.loci.is_unique
export(beta.reset_index(),'Fig3d_S8f_all_13_groups')
export(B.groupby(['group_number','best_match']).agg(loci=('query_id','size'),proteins=('distinct_protein','nunique'),MAGs=('mag_key','nunique'),min_identity=('identity_pos','min'),max_identity=('identity_pos','max')).reset_index(),'FigS8f_all_matches')
def subsets(z,beta=False):
    yield 'All loci',z
    assert z.groupby('distinct_protein').group_number.nunique().max()==1
    assert z.groupby('distinct_protein').best_match.nunique().max()==1
    yield 'Distinct proteins',z.drop_duplicates('distinct_protein')
    yield 'High completeness',z[z.quality_90_5.eq(True)]
    yield 'Species representatives',z[z.representative_main70_5.eq(True)]
    yield 'Placement weight ≥0.95',z[z.min_group_weight>=.95]
    yield 'GTDB subset',z[z.phylum.notna()]
    if beta:
        yield 'All four trees',z[z.recurrent.eq(True)]
        yield 'Combined restrictions',z[z.recurrent.eq(True)&(z.min_group_weight>=.95)&z.ref_test.eq(True)]
blist=[]
for label,s in subsets(B,True):
    x,y,u,t=pair_overlap(s)
    b1=s[s.group_number==23]
    blist.append(dict(subset=label,CynT_groups=len(x),CcaA_groups=len(y),either=len(u),shared=len(t),
                      focal_group_total=len(b1),CynT=b1.best_match.eq('CynT').sum(),CcaA=b1.best_match.eq('CcaA').sum(),
                      other=(~b1.best_match.isin(['CynT','CcaA'])).sum()))
bt=pd.DataFrame(blist)
export(bt,'FigS8g_h_overlap_sensitivity')
test=tsv('Gamma_per_locus.tsv.gz')
assert not test.duplicated(['query_id','removed']).any()
assert test.groupby('query_id').size().eq(8).all() and len(test)==3436*8
assert test.joint.eq(test.geometry&test.margin_ok).all()
blocks=ref[ref.lane=='gamma'][['held_block','removed','removed_templates']].drop_duplicates()
assert len(blocks)==8
export(blocks,'FigS7g_reference_sets')
cdata=C.merge(test,on='query_id',validate='1:m')
assert len(cdata)==8*271
summ=cdata.groupby(['group_number','removed']).agg(n=('query_id','size'),residue=('geometry','sum'),alignment=('margin_ok','sum'),both=('joint','sum')).reset_index()
summ['total_group_loci']=summ.group_number.map(groups.loci)
summ['alternative_trees']=summ.group_number.map(groups.recovered)
export(summ,'FigS7g_all_eight_omissions')
cam=cdata[cdata.removed=='CamH'].copy()
c_order=cam.groupby('group_number').size().sort_values(ascending=False).index.tolist()
focus=cam[cam.recurrent.eq(True)].groupby('group_number').size().nlargest(2).index.tolist()
assert focus==[62,61]
focus=focus[::-1]  # Same order as the two full terminal group sizes in Fig. 3.
assert set(cam.loc[cam.group_number.isin(focus)&cam.joint,'retained_parents'])=={'BP-1'}
clist=[]
for i in c_order:
    z=cam[cam.group_number==i]
    assert z.groupby('distinct_protein')[['geometry','margin_ok','joint']].nunique().max().max()==1
    for label,s in subsets(z):
        clist.append(dict(group_number=i,total_loci_in_group=groups.loc[i,'loci'],subset=label,n=len(s),residue=int(s.geometry.sum()),alignment=int(s.margin_ok.sum()),both=int(s.joint.sum()),MAGs=s.mag_key.nunique() if label!='Distinct proteins' else None))
ct=pd.DataFrame(clist)
export(ct,'Fig3e_S7h_i_withheld_Cam_CamH')
export(cam[['group_number','query_id','mag_key','distinct_protein','identity_pos','coverage_pos','phylum','order_name','geometry','margin_ok','joint','retained_parents']],'FigS7_Cam_loci')
assert list(ct[ct.subset=='All loci'].set_index('group_number').loc[focus,'both'])==[36,5]
assert [int(cam.loc[cam.group_number==i,'geometry'].sum()) for i in focus]==[36,128]
if __name__=='__main__':
    print(bt.to_string(index=False))
    print(summ.pivot(index='group_number',columns='removed',values='both').to_string())
    print(cam[cam.group_number.isin(focus)].groupby(['group_number','phylum']).mag_key.nunique())
    print('All assertions passed.')

# Record all detected archaeal MAGs before and after removing the Cam/CamH block.
arc=all_loci[all_loci.domain_tree.eq('γ-CA')&all_loci.domain.eq('Archaea')].merge(
    test[test.removed=='CamH'],on='query_id',validate='1:1')
arc['in_focal']=arc.group_number.eq(62).fillna(False).astype(bool)
arc['kept_focal']=arc.in_focal&arc.joint
arc['kept_other']=(~arc.in_focal)&arc.joint
arc_mag=arc.groupby('mag_key').agg(focal=('in_focal','any'),focal_pass=('kept_focal','any'),
                                  other_pass=('kept_other','any'),any_pass=('joint','any'))
arc_mag['status']=np.select([arc_mag.focal_pass,arc_mag.other_pass],['Focal group','Other locus only'],default='None')
assert len(arc_mag)==256 and arc_mag.any_pass.sum()==101
assert arc_mag.focal.sum()==37 and arc_mag.loc[arc_mag.focal,'status'].value_counts().to_dict()=={'None':32,'Focal group':4,'Other locus only':1}
export(arc_mag.reset_index(),'FigS7j_archaeal_MAGs')
export(arc[['query_id','mag_key','group_number','best_match','in_focal','geometry','margin_ok','joint']],'FigS7j_archaeal_loci')
abeta=[]
for i,row in occ[occ.tree=='beta'].iterrows():
    m=assigned[assigned.group_number==i]
    cy,cc=[m.best_match.eq(r).sum() for r in ('CynT','CcaA')]
    abeta.append(dict(group_number=i,loci=len(m),CynT=cy,CcaA=cc,other=len(m)-cy-cc,
        alternative_trees=row.recovered,reference=row.reference_names,GTDB_MAGs=row.GTDB_genomes,
        leading_phylum=row.top_phylum,leading_MAGs=row.top_count))
allbeta=pd.DataFrame(abeta).set_index('group_number')
assert ((allbeta.CynT>0)&(allbeta.CcaA>0)).sum()==9
export(allbeta.reset_index(),'FigS8f_full_PF00484')

# Descriptive threshold sweep on the very same 124 proteins, no generalisation claim.
prot=cam.loc[cam.group_number.isin(focus)].drop_duplicates('distinct_protein').copy()
cuts=[]
for v in ['identity_pos','coverage_pos']:
    xx=prot[v].to_numpy()
    for end,flag in [('211-locus group',prot.group_number.eq(61)),('retained',prot.joint)]:
        for u in sorted(set([0.,1.]+list(xx))):
            for op in ('>=','<'):
                pos=xx>=u if op=='>=' else xx<u
                cuts.append([v,end,op,u,int((flag!=pos).sum()),int((flag&~pos).sum()),int((~flag&pos).sum())])
cuts=pd.DataFrame(cuts,columns=['variable','target','rule','threshold','errors','false_negative','false_positive'])
export(cuts,'Single_cutoff_descriptive')
export(prot[['query_id','group_number','identity_pos','coverage_pos','joint']],'S7h_unique_proteins')
export(arc_mag.groupby('focal').status.value_counts().rename('MAGs').reset_index(),'S7j_count_check')
if __name__=='__main__':
    print(cuts.loc[cuts.groupby(['variable','target']).errors.idxmin()])
# Direct plot data, including full denominators for the two classes.
ar_beta=all_loci[(all_loci.domain=='Archaea')&all_loci.domain_tree.str.startswith('β-CA')].mag_key.nunique()
assert ar_beta==213
export(pd.DataFrame([['β-CA',ar_beta,ar_beta],['γ-CA',len(arc_mag),arc_mag.any_pass.sum()]],columns=['class','full_panel_MAGs','after_Cam_CamH_1QRM_omission_MAGs']),'FigS7j_prevalence')
tabc=occ.groupby('tree').agg(occupied=('loci','size'),without_reference=('reference_names',lambda x:x.isna().sum()),loci_assigned=('loci','sum'))
tabc['loci_without_reference_tip']=nonref.groupby('tree').loci.sum()
tabc['fraction_groups_without_reference']=tabc.without_reference/tabc.occupied
export(tabc.loc[list(labels)].rename(index=labels).reset_index(),'Fig3c_reference_coverage')
assert cam.groupby('group_number').domain.nunique().eq(1).all()
tabe=ct.loc[ct.subset=='All loci',['group_number','total_loci_in_group','n','both']].rename(columns={'n':'Cam_matches','both':'retained'}).set_index('group_number')
tabe['GTDB_domain']=cam.groupby('group_number').domain.first()
tabe['GTDB_MAGs']=cam[cam.domain.notna()].groupby('group_number').mag_key.nunique()
export(tabe.sort_values('total_loci_in_group',ascending=False).reset_index(),'Fig3e_retention')
assert beta[['CynT','CcaA','other','loci']].sum().tolist()==[1338,1089,286,2713]
assert cuts.groupby(['variable','target']).errors.min().to_dict()=={('identity_pos','211-locus group'):12,('identity_pos','retained'):14,('coverage_pos','211-locus group'):4,('coverage_pos','retained'):8}
