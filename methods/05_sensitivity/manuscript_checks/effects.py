"""Match linked MAGs to eligible family-arrangement pairs. Missing links are unknown."""
import pandas as pd, numpy as np, duckdb, json, gzip, hashlib, re, ast
from pathlib import Path
import os,sys
os.chdir(Path(__file__).resolve().parent)
p=Path('data');o=Path('result')
def save(df,s):df.to_csv(o/(s+'.tsv'),index=False,sep='\t')
S=pd.read_table(p/'Supplementary_Table_3_enriched_arrangements.tsv',float_precision='round_trip')
T=pd.read_table(o/'family_positions.tsv',float_precision='round_trip')
U=T.merge(S[['group','id','difference_pp','OR','controls_with_pattern','anchors_with_pattern','signed_positions_family_SHA256_orientation']],on=['group','id'],validate='many_to_one').drop_duplicates(['family','group','id'])
assert (U.groupby('family').group.nunique()==1).all() and (U.groupby('family').side.nunique()==1).all()
Z=U.drop_duplicates(['group','id']); assert len(Z)==684 and len(U)==703 and len(T)==704
a=Z.set_index(['group','id'])
assert ((Z.projects>=2)&(Z.genera>=2)&(Z.BY<=.05)).all()
assert (Z.controls_with_pattern==0).sum()==(Z.OR=='∞').sum()==680
print('Number of hits (before locus deduplication)',Z.anchors_with_pattern.sum())
for group,z in Z.groupby('group'):
 ids=set(z.id)
 with gzip.open(p/(group+'.jsonl.gz'),'rt') as h:
  for l in h:
   pid=l.split(',',1)[0][1:]
   if not pid.isdigit() or int(pid) not in ids:continue
   x=json.loads(l);r=a.loc[group,x[0]]
   assert np.allclose([r.anchors_with_pattern,r.controls_with_pattern,r.difference_pp,r.BY],[x[1],x[2],x[4],x[8]],rtol=1e-11,atol=0)
   ids.remove(x[0])
 assert not ids
J=U.groupby('family').agg(median_pp=('difference_pp','median'),lo=('difference_pp','min'),hi=('difference_pp','max'),side=('side','first'),group=('group','first'),n=('id','size'),median_q=('BY','median')).reset_index().sort_values(['median_pp','hi','lo','family']);J['row']=np.arange(1,len(J)+1)
assert J.group.value_counts().to_dict()=={'beta':69,'alpha':2,'gamma':2,'iota_MICAH':1}
L=pd.read_table(p/'all_loci.tsv.gz',low_memory=False).query('main70==True')[['query_id','CA_class','mag_key','wid','phylum']].rename(columns={'query_id':'target','CA_class':'group'})
assert len(L)==21528 and L.target.is_unique
F=Path(sys.argv[1]) if len(sys.argv)>1 else p/'positive.parquet'
if F.exists():
 assert hashlib.sha256(F.read_bytes()).hexdigest()=='__CA_SHA256_004__'
 M=duckdb.read_parquet(str(F)).project('pid as id,stratum as "group",target,wid,mag_key').df().merge(Z[['id','group']])
 M['source']='complete v4';assert (M.groupby(['group','id']).size().sort_index()==a.anchors_with_pattern.sort_index()).all()
 H=M.merge(L);assert len(H)==7081
else:
 # Specific positive records from two different v4 exports.
 M=pd.read_table(p/'partial_matches_2044.tsv').rename(columns={'stratum':'group','pid':'id'}).merge(Z[['id','group']])
 M=M.merge(L,validate='m:1');assert len(M)==87
 src=[M[['id','group','target','source']]]
 # Only primary targets can be traced from terminal-group examples. Each pid specifies the full signed layout.
 B=pd.read_table(p/'branch_compact.tsv').dropna(subset=['example_t'])
 B['group']=B.stratum.str.split('/').str[0]
 B=B.rename(columns={'example_t':'target','pid':'id'}).merge(L,on=['target','group'])
 V=B.merge(Z[['id','group']]);V['source']='branch example, exact pid'
 src.append(V[['id','group','target','source']])
 # Independent check of rank, orientation and family from all available neighbourhood fragments
 lookup=duckdb.read_parquet(str(p/'family_map.parquet')).project('fid,family_id').df()
 mapping=lookup.set_index('family_id').fid.to_dict()
 from collections import defaultdict
 sigs=defaultdict(dict)
 for z in Z.itertuples():
  sig=set()
  for token in z.signed_positions_family_SHA256_orientation.split(','):
   rank,sha=token.split(':');sig.add((int(rank),mapping[sha[:-1]]*(1 if sha[-1]=='→' else -1)))
  sigs[z.group][z.id]=sig
 def add(positions,source):
  out=[]
  for (g,t),v in positions.items():
   for pid,sig in sigs[g].items():
    if sig<=v:out.append([pid,g,t,source])
  if out:src.append(pd.DataFrame(out,columns=['id','group','target','source']))
 for fname in ['mag_positions.tsv.gz','nar_members.tsv']:
  raw=pd.read_table(p/fname,low_memory=False).rename(columns={'query_id':'target'})
  raw=raw.merge(L[['target','group','wid','mag_key']])
  poss=defaultdict(set)
  for z in raw.itertuples():
   if pd.notna(z.fid):poss[z.group,z.target].add((z.relative_ORF,int(z.fid)*(1 if z.same_strand else -1)))
  add(poss,fname)
 poss=defaultdict(set)
 for z in B.itertuples():
  if z.group not in sigs:continue
  offs=[int(r) for r in re.findall(r'(?:^| /  )([+-][0-9]+) ',z.display)]
  fids=ast.literal_eval(z.signed_fid)
  assert len(offs)==len(fids)
  poss[z.group,z.target].update(zip(offs,fids))
 assert all(len({r for r,fid in v})==len(v) for v in poss.values())
 assert all(sigs[z.group][z.id]<=poss[z.group,z.target] for z in V.itertuples())
 add(poss,'branch examples, verified signed layout')
 H=pd.concat(src).groupby(['id','group','target'],as_index=False).agg(source=('source',lambda z:' | '.join(sorted(set(z))))).merge(L)
assert not H.duplicated(['id','group','target']).any()
assert (H.groupby(['group','id']).size()<=a.anchors_with_pattern.loc[H.groupby(['group','id']).size().index]).all()
H.phylum=H.phylum.str.replace('p__','',regex=False)
H=H.merge(U[['id','group','family']]).merge(J[['row','family']]).sort_values(['row','target','id'])
save(H,'Fig4e_traced_matches')
Y=H.drop_duplicates(['family','target'])
J['linked_MAGs']=J.family.map(Y.groupby('family').mag_key.nunique()).fillna(0).astype(int)
J['classified_MAGs']=J.family.map(Y.dropna(subset=['phylum']).groupby('family').mag_key.nunique()).fillna(0).astype(int)
J['confirmed_phyla']=J.family.map(Y.groupby('family').phylum.agg(lambda z:'|'.join(sorted(set(z.dropna()))))).fillna('')
J['linkage']='complete' if F.exists() else 'partial'
save(J,'Fig4e_rows');save(U.merge(J[['family','row']]).sort_values(['row','difference_pp','id']),'Fig4e_arrangements')
print(J.confirmed_phyla.value_counts(),Y.target.nunique(),H[['group','id','target']].drop_duplicates().shape)
print(Y.groupby('phylum',dropna=False).agg({'family':'nunique','target':'nunique'}))
