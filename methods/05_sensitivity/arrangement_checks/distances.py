"""Calculate edge-to-edge gaps, not gene lengths or distances between midpoints."""
from pathlib import Path
import pandas as pd

p=Path(__file__).resolve().parents[1]/'source_data'
df=pd.read_table(p/'TableS24_member_evidence.tsv')
c=pd.read_table(p/'TableS23_CsoSCA_loci.tsv')
u=[];rows=[]
for pid,group,n in ((__CA_PATTERN_005__,'beta',258),(__CA_PATTERN_006__,'beta',210),(__CA_PATTERN_001__,'iota_MICAH',15)):
    g=df.loc[(df.t==1)&(df.stratum==group)&(df.pid==pid)]
    v=g.pivot(index='target',columns='relative_ORF',values='center_gap_bp')
    assert len(v)==n and v.notna().all().all()
    l,r=v.columns
    for q,(a,b) in v.iterrows():
        rows.append([q,group,pid,l,r,a,b,max(a,b)])
    for bp in [500,1000,2000,3000,4000,5000,8000,10000,12000]:
        u.append([group,pid,bp,len(v),int(v.max(axis=1).le(bp).sum())])
        if bp==10000 and pid==__CA_PATTERN_001__:assert u[-1][-1]==1
v=pd.DataFrame(rows,columns=['query_id','group','id','offset_1','offset_2','gap_1_bp','gap_2_bp','larger_gap_bp'])
a=v.loc[v.id==__CA_PATTERN_005__].merge(c[['query_id','phylum']],on='query_id',validate='1:1')
assert len(a)==258 and a.gap_1_bp.median()==2842 and a.gap_2_bp.median()==597
assert (a.gap_1_bp>a.gap_2_bp).all()
v.to_csv(p/'TableS30_physical_distances.tsv',index=False,sep='\t')
pd.DataFrame(u,columns=['group','id','max_gap_bp','matched_anchors_with_pair','both_within_gap']).to_csv(p/'distance_thresholds.tsv',sep='\t',index=False)
print('Number of loci and median gaps between coding sequences in bp')
print(v.groupby(['group','id'])[['gap_1_bp','gap_2_bp']].agg(['size','median']))
