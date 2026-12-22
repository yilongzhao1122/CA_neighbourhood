from pathlib import Path
import os, numpy as np,pandas as pd
os.chdir(Path(__file__).resolve().parent)
p=Path('data');o=Path('result')
T=lambda n:pd.read_table(p/(n+'.tsv'))
X=T('Examples').set_index('example').loc[1:6]
M=pd.read_table(p/'members.tsv.gz')
Q=M.merge(X.reset_index(),left_on=['pid','stratum'],right_on=['id','group'])
V=T('Supplementary_Table_6_selected_distances')
R=[]
for i in [1,2,3,4,6]:
 a=Q[Q.example==i]
 d=a.pivot(index='target',columns='relative_ORF',values='center_gap_bp')
 j,k=int(X.at[i,'leftmost']),int(X.at[i,'rightmost'])
 if i==6:k=-7
 assert len(d)==X.at[i,'anchors_with_pattern']
 assert len(set(a.target)^set(T('selection').query('example==@i').query_id))==0
 c=d[[j,k]].copy();c.columns=['gap_1_bp','gap_2_bp'];c.index.name='query_id'
 if i!=3:
  w=V[V.id==X.at[i,'id']].set_index('query_id').loc[c.index]
  assert np.allclose(w[['gap_1_bp','gap_2_bp']],c)
 c['example']=i;c['group']=X.at[i,'group'];c['id']=X.at[i,'id']
 c['offset_1']=j;c['offset_2']=k;c['larger_gap_bp']=c[['gap_1_bp','gap_2_bp']].max(axis=1);c['both_under_100bp']=c.larger_gap_bp.lt(100).astype(int);c['either_over_5000bp']=c[['gap_1_bp','gap_2_bp']].max(axis=1).gt(5000).astype(int)
 R.append(c.reset_index())
V2=pd.concat(R);V2[['example']+list(V.columns)].to_csv(o/'Supplementary_Table_6_distances.tsv',sep='\t',index=False)
print(V2.groupby('example')[['gap_1_bp','gap_2_bp']].median())
# Original CsoSCA copy positions independently reproduced
F=Q[(Q.example==1)&(Q.fid==__CA_FAMILY_004__)].merge(T('S7b_shell_positions')[['query_id','phylum','ranks']],left_on='target',right_on='query_id')
assert (F.groupby('target').relative_ORF.apply(lambda x:','.join('%+d'%a for a in sorted(x)))==F.groupby('target').ranks.first()).all()
F['cds_length_bp']=F.cds_to-F.cds_from+1
F[['target','phylum','neighbor_id','relative_ORF','fid','same_strand','cds_length_bp']].to_csv(o/'S7_shell_copies.tsv',sep='\t',index=False)
assert F.same_strand.eq(1).all()
H=Q[(Q.example==4)&(Q.relative_ORF==2)&Q.fid.isin([118393,1370890])]
assert sorted(H.fid.value_counts())==[53,101]
# Clean the figure annotation for the removed seventh example, retaining its data
s=T('Supplementary_Table_3_enriched_arrangements')
s.loc[s.Fig4_example==7,'Fig4_example']=np.nan
s['Fig4_example']=s.Fig4_example.astype('Int64')
s.to_csv(o/'Supplementary_Table_3_enriched_arrangements.tsv.gz',sep='\t',index=False)
assert V2.query('example==4').both_under_100bp.sum()==177
assert V2.query('example==6')[['gap_1_bp','gap_2_bp']].min().min()>6000
assert (T('S10d_minimum_radius').query('radius>5').iloc[:,1:].sum().sum()==6809)
v=T('S10f_control_resampling').query('arm=="same_only" & k==5').iloc[0]
assert v.by_positive_all==27128 and v.p0_target_min==10095
assert 10952==T('S10e_BY').query('group=="All" & radius==5').intersection.item()
c=T('Supplementary_Table_5_holdout_by_group').query('assignment=="sym_validation" & restriction=="clean" & group=="All"').iloc[0]
assert (c.discovery_BH,c.informative_discovery_BH,c.both_BH)==(66214,28672,3101)
for i,j in T('selection').groupby('example'):
 assert j[j.selected].query_id.item()==j[j.keep].sort_values(['distance','query_id']).iloc[0].query_id
 assert np.allclose(j.distance,(j.span-j.span.median()).abs())
z=T('S6b_shared_loci');assert z.MAG.nunique()==17 and sum(z.genus=='g__Gallionella')==14 and list(z.iloc[:,-5:].sum())==[17,17,15,17,12]
rt=T('per_member').query('pid==__CA_PATTERN_006__ & stratum=="beta"');assert set(rt.rel)=={-1,1} and rt.orientation.eq(1).all()
assert rt[rt.rel==-1].expected.nunique()==1 and rt[rt.rel==1].expected.nunique()==2
assert (T('S7b_shell_positions').query('phylum=="Cyanobacteriota"').ranks.value_counts().to_dict()=={'-4,+3':28,'-5,+3':1})
N=pd.read_table(o/'Fig4a_anchors.tsv')
D=T('Supplementary_Table_2_group_counts').merge(N[['stratum','covered','percentage','status']],on='stratum',validate='1:1')
D.rename(columns={'enriched_percent':'arrangements_enriched_percent','covered':'loci_with_enriched_arrangement_or_lower_bound','percentage':'locus_share_percent_or_lower_bound','status':'locus_share_status'}).to_csv(o/'Supplementary_Table_2_group_counts.tsv',sep='\t',index=False)
