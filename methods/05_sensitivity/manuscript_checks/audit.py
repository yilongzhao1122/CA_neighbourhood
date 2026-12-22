from pathlib import Path
import pandas as pd,numpy as np,duckdb,itertools,json,hashlib,gzip,sys,os
os.chdir(Path(__file__).resolve().parent)
p=Path("data");o=Path('result');o.mkdir(exist_ok=True)
def t(name):return pd.read_table(p/(name+'.tsv'),low_memory=False)
def save(d,n):d.to_csv(o/(n+'.tsv'),sep='\t',index=False)
assert json.load(open(p/'reader_check.json'))['release_manifest']==json.load(open(p/'BASELINE.json'))['v4_hash']
N=t('Supplementary_Table_2_group_counts').set_index('stratum')
S=t('Supplementary_Table_3_enriched_arrangements')
X=t('Examples').set_index('example').loc[1:6]
assert len(S)==27999 and S.anchors_with_pattern.sum()==281149 and S.BY.max()<=.05 and not S.duplicated(['group','id']).any()
D=pd.read_table(p/'design70.tsv.gz').query('one_per_class_MAG==1')
L=pd.read_table(p/'all_loci.tsv.gz',low_memory=False).query('main70 == True')
assert L.query_id.is_unique and len(D)==len(L)==21528 and D.retained_m.sum()==95208 and set(zip(D.target,D.code))==set(zip(L.query_id,L.CA_class))
seen=set();multi=set()
for g,n in N.iterrows():
 with gzip.open(p/(g+'.jsonl.gz'),'rt') as fh:
  A=[json.loads(x) for x in fh]
  A.pop()
 zids={z[0] for z in A}
 multi |= seen & zids;seen |= zids
 assert len(A)==n.tests and sum(z[1] for z in A)==t('raw_counts').set_index('stratum').at[g,'target_rows']
 assert set((z[0],z[1]) for z in A if z[8]<=.05)==set(S[S.group==g][['id','anchors_with_pattern']].itertuples(index=False,name=None))
 del A
print('Shared pids',len(multi), 'enriched',sum(S.groupby('id').size()>1))
assert len(multi)==1594 and sum(S.groupby('id').size()>1)==11
assert (N.n_t==L.CA_class.value_counts()[N.index]).all()
assert 11490==S.multiple_genera_and_studies.sum()==sum((S.genera>=2)&(S.projects>=2))
print('Genus',S.genera.describe(),S.BY.max(),(S.genera>=2).sum())
Q=pd.DataFrame({'g':np.arange(1,130)});Q['n_ge_g']=[sum(S.genera>=v) for v in Q.g];Q['pct']=Q.n_ge_g*100/len(S);save(Q,'Fig4b_curve')
# Checks on pairs and on the optional release membership file
labels='signed_positions_family_SHA256_orientation'
Z=S.query('group=="zeta"')
zz=[set(z.split(',')) for z in Z[labels]]
assert len(Z)==4 and all(Z.anchors_with_pattern==7) and len(max(zz,key=len))==3 and all(s<=max(zz,key=len) for s in zz)
def exact(path):
 assert hashlib.sha256(path.read_bytes()).hexdigest()=='__CA_SHA256_004__','File differs from the matched release. Check before use.'
 A=duckdb.read_parquet(str(path)).project('pid,stratum,target,wid,mag_key').df()
 assert len(A)==1145343 and not A.duplicated(['pid','stratum','wid']).any()
 A=A.merge(S[['id','group','anchors_with_pattern']],left_on=['pid','stratum'],right_on=['id','group'],validate='m:1')
 assert len(A)==281149 and not A.duplicated(['pid','stratum','target']).any()
 assert (A.groupby(['stratum','pid']).size()==S.set_index(['group','id']).sort_index().anchors_with_pattern.rename_axis(['stratum','pid'])).all()
 assert len(A.merge(L[['query_id','CA_class','wid','mag_key']],left_on=['target','stratum','wid','mag_key'],right_on=['query_id','CA_class','wid','mag_key'],validate='m:1'))==len(A)
 a=A.groupby(['stratum','target']).size().reset_index(name='n_enriched')
 assert a.target.is_unique
 save(a,'anchor_hits');return a.stratum.value_counts().reindex(N.index,fill_value=0)
F=Path(sys.argv[1]) if len(sys.argv)>1 else p/'positive.parquet'
if len(sys.argv)>1 and not F.exists():raise FileNotFoundError(F)
if F.exists():
 N['covered']=exact(F);N['status']='exact'
else:
 # Lower-bound certificate: every pair of included rules disagrees on a shared ORF rank.
 # Use all 2-gene subsets of the tested signatures, keeping the largest support per projection.
 # At one rank select, for each mutually exclusive token, whichever second rank gives the greatest disjoint total.
 R=[]
 for row in S.itertuples():
  for a,b in itertools.permutations(getattr(row,labels).split(','),2):
   R.append((row.group,row.id,row.anchors_with_pattern,int(a.split(':')[0]),a,int(b.split(':')[0]),b))
 a=pd.DataFrame(R,columns='group id n i token j other'.split()).sort_values(['n','id'],ascending=False).drop_duplicates(['group','token','other'])
 w=a.groupby(['group','i','token','j']).n.sum().reset_index().sort_values('n',ascending=False).drop_duplicates(['group','i','token'])
 u=w.groupby(['group','i']).n.sum().reset_index().sort_values('n',ascending=False).drop_duplicates('group')
 z=a.merge(w.drop(columns='n')).merge(u.drop(columns='n'))
 assert not z.duplicated(['group','id']).any() and not z.duplicated(['group','token','other']).any() and z.groupby(['group','token']).j.nunique().max()==1
 save(z,'disjoint_certificates')
 N['covered']=z.groupby('group').n.sum().reindex(N.index,fill_value=0)
 N['status']=np.where((N.by05==0)|(N.index=='zeta'),'exact','lower bound')
assert (N.covered<=N.n_t).all()
N.loc['All',['covered','n_t','n_b','tests','by05']]=N[['covered','n_t','n_b','tests','by05']].sum()
N.loc['All','status']='exact' if F.exists() else 'lower bound'
N[['covered','n_t','by05','tests']]=N[['covered','n_t','by05','tests']].astype(int)
N['percentage']=N.covered*100/N.n_t
save(N[['n_t','covered','percentage','status','by05','tests']].reset_index(),'Fig4a_anchors')
print(N[['n_t','covered','percentage','status']])
Sel=t('selection');G=t('mat_loci');B=duckdb.read_parquet(str(p/'beta_loci.parquet')).df();Y=duckdb.read_parquet(str(p/'gamma_geometry_loci.parquet')).df()
B=B[B.strict_context & B.member_call.ne('direct_veto')];Y=Y[Y.strict_context]
L=L.merge(B[['query_id','diagnostic_support','jk_flips']],how='left').merge(Y[['query_id','robust','stable_geo','stable_margin']],how='left')
H=[]
for i,r in X.iterrows():
 ids=G.query_id if i==5 else Sel[Sel.example==i].query_id
 V=L[L.query_id.isin(ids)]
 assert len(V)==r.anchors_with_pattern and V.CA_class.eq(r.group).all() and V.genus.nunique()==r.genera and V.study_id.nunique()==r.projects
 assert V.tree.nunique()==1
 if i==6: continue
 key='jk_flips' if i==1 else 'robust' if i==5 else 'diagnostic_support'
 C=L[L.tree==V.tree.iloc[0]];test=lambda x:x[key].eq(0 if i==1 else True).sum()
 H.append([i,key,len(C),len(V),test(C),test(V)])
 if i==5:print('gamma',V.groupby(['stable_margin','stable_geo']).size())
h=pd.DataFrame(H,columns='example criterion initial_anchors initial_matches retained_anchors retained_matches'.split());print(h);save(h,'S9a_checks')
P=t('Fig4f_partner_positions');Fam=t('families_across_groups')
assert len(Fam)==3599 and Fam.all_unannotated.sum()==262
A=P.merge(Fam[Fam.all_unannotated][['family']]).merge(S[['group','id','genera','projects','BY','multiple_genera_and_studies']])
U=A[A.multiple_genera_and_studies==1].copy()
print('Unassigned',len(U),U.family.nunique(),U[['group','id']].drop_duplicates().shape,len(A),U.groupby('family').offset.nunique().value_counts())
assert set(U.family)==set(t("Unassigned_74").family)
# unique ORF positions at each family–arrangement combination
U['side']=np.where(U.offset<0,'upstream','downstream')
J=U.groupby('family').agg(median=('offset','median'),lo=('offset','min'),hi=('offset','max'),genera=('genera','max'),studies=('projects','max'),number=('id','nunique')).reset_index().sort_values(['median','genera','studies','family'],ascending=[True,False,False,True])
save(U,'family_positions')
print(J[['genera','studies','median','number']].describe())
I=S[S.duplicated(labels,keep=False)]
print('shared genes',P.merge(I[I.group=='alpha'][['group','id']])[['offset','same_strand','uniform_annotation']].drop_duplicates())
a=t('Supplementary_Table_6_selected_distances').query('id==__CA_PATTERN_006__')
print(a[['gap_1_bp','gap_2_bp','larger_gap_bp']].describe())
print('family check');print(t('per_member').query('pid==__CA_PATTERN_006__ & stratum=="beta"').groupby(['vp','rel','orientation']).expected.first().str[:8])
print('genera',S.genera.value_counts().head())
