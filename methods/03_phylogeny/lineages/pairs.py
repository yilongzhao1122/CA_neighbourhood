"""Recover same-genome pairs and compare γ-CA domains with the two reference domains."""
from core import *
from Bio import SeqIO,Align
from Bio.Align import substitution_matrices
from hashlib import sha256
import sys,zipfile,io
from itertools import combinations
if len(sys.argv)>1:
 fp=Path(sys.argv[1])
 assert sha256(fp.read_bytes()).hexdigest()==protein('input_files').iloc[0].sha256
 with zipfile.ZipFile(fp) as z:
  for f in ['domains','references']:
   data=z.read(next(u for u in z.namelist() if u.endswith('s4/gamma/'+f+'.faa')))
   (root/'protein'/'alignments'/('gamma_'+f+'.faa')).write_bytes(data)
s={r.id:r.seq for f in ['domains','references'] for r in SeqIO.parse(root/'protein'/'alignments'/('gamma_'+f+'.faa'),'fasta')}
g=rd('S6_loci')
a=rd('S7_groups').set_index('branch')
x=rd('genomes').set_index('mag_key')
v=g[g.assigned].copy();v['i']=v.branch.map(a.column)
rows=[]
for (t,genome),grp in v[v.duplicated(['tree','mag_key'],False)].groupby(['tree','mag_key']):
 for u,w in combinations(grp.sort_values(['i','query_id']).itertuples(),2):
  if u.i!=w.i:rows.append([t,genome,u.query_id,w.query_id,u.i,w.i,u.recurrent and w.recurrent,u.contig==w.contig])
dups=pd.DataFrame(rows,columns='tree mag_key first second group1 group2 both_recurrent same_contig'.split())
save(dups,'S6_distinct_pairs.tsv')
b=dups[dups.tree=='gamma']
assert len(b)==b.mag_key.nunique()==18 and (b.group1==65).all() and (b.group2==68).all()
align=Align.PairwiseAligner(mode='global',substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-11,extend_gap_score=-1)
def identity(p,q):
 a=align.align(s[p],s[q])[0]
 return (100*a.counts().identities/a.shape[1])
def stats(q):
 return [identity(q,'R_UNP_P40881'),identity(q,'R_CamH')]
d=protein('Table_S10_')
d=d[d.tree=='gamma'].set_index('query_id');assert d.index.is_unique
for leaf in ['R_UNP_P40881','R_CamH']:
 assert sha256(str(s[leaf]).encode()).hexdigest()==protein('References').set_index('leaf').loc[leaf,'sha']
rows=[]
for row in b.itertuples():
 p=d.loc[row.first];q=d.loc[row.second]
 for r in [p,q]:assert sha256(str(s[r.leaf]).encode()).hexdigest()==r.domain_sha
 j=x.loc[row.mag_key]
 rows.append([row.mag_key,j.source,j.genus if j.source=='gtdb_legacy' else None,row.first,row.second,p.leaf,q.leaf,*stats(p.leaf),*stats(q.leaf),identity(p.leaf,q.leaf),row.same_contig,p.max_inside,q.max_inside,p.kind,q.kind])
res=pd.DataFrame(rows,columns='mag_key source GTDB_genus query_Cam query_CamH leaf_Cam leaf_CamH first_to_Cam first_to_CamH second_to_Cam second_to_CamH paired_identity same_contig weight1 weight2 kind1 kind2'.split())
print(res.describe().loc[['min','50%','max']].to_string())
print('Cam-preferring',sum(res.first_to_Cam>res.first_to_CamH),'CamH-preferring',sum(res.second_to_CamH>res.second_to_Cam),'same contig',sum(res.same_contig))
print(res[['leaf_Cam','leaf_CamH']].drop_duplicates().shape,res.GTDB_genus.value_counts(),res.source.value_counts())
print('weights both at .95',((res.weight1.fillna(1)>=.95)&(res.weight2.fillna(1)>=.95)).sum())
save(res,'S12_Cam_pairs.tsv')
