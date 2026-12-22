from base import *
from Bio import Align
from Bio.Align import substitution_matrices
import multiprocessing
ag=Align.PairwiseAligner()
ag.mode='local';ag.substitution_matrix=substitution_matrices.load('BLOSUM62');ag.open_gap_score=-11;ag.extend_gap_score=-1
refs=dict(fasta(P/'reference_tests.faa'))
pos={'alpha':{'PDB_3B1B':(163,165,182),'PDB_4X5S':(96,98,115),'PDB_4G7A':(112,114,131),'PDB_4XIX':(89,91,108)},'gamma':{'UNP_P40881':(115,151,156),'PDB_3KWC':(95,122,127),'PDB_9JYW':(66,83,88)}}
def clean(s):return re.sub('[^ACDEFGHIKLMNPQRSTVWYX]','X',s)
def mapping(s,ref,idx,off):
 x=ag.align(clean(ref),clean(s))
 try:a=x[0]
 except IndexError:return '-',0,0,0
 t,q=a.aligned; pair={};same=0;span=0
 for (i,j),(l,h) in zip(t,q):
  span+=j-i;same+=sum(u==v for u,v in zip(ref[i:j],s[l:h]))
  for b in idx:
   if i<b<=j:pair[b]=int(l+b-i)
 match='-'
 if len(pair)==3:
  m=tuple(pair[b] for b in idx)
  if ''.join(s[j-1] for j in m)=='HHH':match=','.join(str(j+off) for j in m)
 return match,int(a.score),int(span),round(float(same/span),4)
def score(tup):
 lane,k,s,off,m1,m2=tup
 votes=collections.Counter();detail={};expected=','.join(map(str,(m1+8,m2,m2+5))) if lane=='gamma' else ''
 for key,idx in pos[lane].items():
  ref=refs[key];assert ''.join(ref[b-1]for b in idx)=='HHH'
  m,score,span,ident=mapping(s,ref,idx,off);good=span>=100 and score>=60 and m!='-'
  if good and (not expected or m==expected):votes[m]+=1
  detail[key]=(m,score,span,ident)
 top,n=votes.most_common(1)[0] if votes else ('-',0)
 return dict(aa_sha256=k,lane=lane,aa_start=off+1,aa_end=off+len(s),m1=m1,m2=m2,triad=top,n_concordant=n,n_alternative=len(votes)-bool(votes),evidence=json.dumps(detail,separators=(',',':')))
if __name__=='__main__':
 c=db(3)
 a=c.execute(f"select distinct aa_sha256,env_from,env_to from '{S}/s1_anchor_layers.parquet' where model='PF00194' and partial='00'").fetchall()

 needed={x[0] for x in a}
 seq={k:s for k,s in fasta(S/'coverage_pass_AA.faa')if k in needed}
 group=c.execute("select distinct aa_sha256,m1::int,m2::int from "+tsv(P/'gamma_loci.tsv')+" where partial='00' and COG0663 is not null and cd00710 is not null").fetchall()
 print(len(a),len(group),flush=True);assert len(seq)==len(a)==13111 and len(set(x[0] for x in group))==91685
 need={x[0] for x in group}
 if not Path('gamma_selected.faa').exists():
  with open('tmp/gg.faa','w') as out:
   for k,s in fasta(S/'broad_environment_unique.faa'):
    if k in need:
     assert sha(s)==k;out.write('>'+k+'\n'+s+'\n')
  os.replace('tmp/gg.faa','gamma_selected.faa')
 seq.update(dict(fasta('gamma_selected.faa')))
 jobs=[('alpha',k,seq[k][l-1:h],l-1,0,0)for k,l,h in a]
 for k,i,j in group:
  s=seq[k];assert s[i+7]==s[j-1]==s[j+4]=='H'
  start=max(0,i-95);jobs.append(('gamma',k,s[start:j+151],start,i,j))
 print('loaded',len(jobs),flush=True);c.close()
 with multiprocessing.get_context('fork').Pool(12) as pool:
  tab('tmp/struct.tsv',pool.imap_unordered(score,jobs,chunksize=128))
 os.replace('tmp/struct.tsv','structure_map.tsv')
 c=db();dump(c,"select * from read_csv_auto('structure_map.tsv',delim='\t',header=true,quote='')",'structure_map.parquet')
 print(c.execute("select lane,n_concordant,count(*) from 'structure_map.parquet' group by all order by all").fetchall())

