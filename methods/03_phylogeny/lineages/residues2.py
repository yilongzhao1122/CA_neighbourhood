from core import *
import gzip,hashlib
from collections import Counter
from Bio import SeqIO
D=root/'inputs'
def seqs(file):return {r.id:str(r.seq) for r in SeqIO.parse(file,'fasta')}
def window(s,j):return ''.join(s[i] if 0<=i<len(s) else '-' for i in range(j-4,j+5))
o=rd('S6_occurr');p=rd('mapped','inputs')
u=o.merge(p,on='query_id',suffixes=('','_mapped'))
assert (u.full_sha==u.aa_sha256).all()
l=[]
for name in ['alpha_HHQ','beta','gamma','CsoSCA']:
 with gzip.open(D/(name+'.faa.gz'),'rt') as f:s=seqs(f)
 q=u[u.tree==name].copy()
 print(name,len(s),len(q),q.leaf.nunique(),q.mapped_residues.isna().sum())
 assert all(hashlib.sha256(s[i].encode()).hexdigest()==h for i,h in q[['leaf','domain_sha']].drop_duplicates().values)
 if name=='CsoSCA':continue
 out=[];seen=set()
 for v in q.itertuples():
  st=s[v.leaf]
  pos=tuple(int(z)-int(v.start_aa) for z in v.mapped_residues.split(','))
  tri=''.join(st[j] if 0<=j<len(st) else '-' for j in pos)
  out.append(tri)
  if tri!=v.supported_triad:continue
  if (v.leaf,pos) in seen:continue
  seen.add((v.leaf,pos))
  l.append([v.CA_class,v.leaf,*[j+1 for j in pos],*[window(st,j) for j in pos]])
 print(Counter(out).most_common(4),len(seen))
# identify three deleted columns directly by comparing matched alignments
a=seqs(D/'local.afa');b=seqs(D/'localmasked.afa')
cc=lambda m:list(zip(*(m[k] for k in sorted(m))))
c=cc(a);r=cc(b);j=0;cols=[]
for i,m in enumerate(c):
 if sum(v not in "-?X" for v in m) < .5*len(m):continue
 if j<len(r) and m==r[j]:j+=1
 else:cols.append(i)
print('local',cols,len(r),j)
assert j==len(r) and len(cols)==3
audit=rd('tree_column','inputs')
q=audit[audit.in_HHQ==1]
print(q.observed_at_tree_template_columns.value_counts().to_dict())
for leaf in q.leaf:
 st=a[leaf].replace('-','')
 pos=[len(a[leaf][:i].replace('-','')) for i in cols]
 assert ''.join(a[leaf][i] for i in cols)=='HHQ'
 l.append(['HHQ',leaf,*[j+1 for j in pos],*[window(st,j) for j in pos]])
z=pd.DataFrame(l,columns='group leaf pos1 pos2 pos3 seq1 seq2 seq3'.split())
print('duplicate',z.duplicated('leaf',keep=False).sum(),z.groupby('group').size().to_dict())
assert not z.duplicated('leaf').any()
save(z,'S19_windows.tsv.gz')
freq=[]
for g,t in z.groupby('group'):
 for k in range(1,4):
  for ix,col in enumerate(zip(*t['seq'+str(k)])):
   for aa,n in sorted(Counter(col).items()):freq.append([g,k,ix-4,aa,n,len(col),n/len(col)])
save(pd.DataFrame(freq,columns='group site offset amino_acid n denominator fraction'.split()),'S19_logo.tsv')
