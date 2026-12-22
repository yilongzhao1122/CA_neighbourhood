from core import *
import multiprocessing as mp,itertools,math
from Bio import Align
from Bio.Align import substitution_matrices
from Bio.SeqIO.FastaIO import SimpleFastaParser
M=V.parent;A=M/'anchor_v3'
def fasta(p):
 with open(p)as f:
  return {h.split()[0]:s.upper().rstrip('*')for h,s in SimpleFastaParser(f)}
def writefaa(p,pairs):atomic(p,''.join('>'+str(k)+'\n'+v+'\n' for k,v in pairs))
def digest(s):return hashlib.sha256(s.encode()).hexdigest()
def clean(s):return re.sub('[^ACDEFGHIKLMNPQRSTVWYX]','X',s)
def colnames(data):return ','.join(map(str,data))
al=Align.PairwiseAligner(mode='local',substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-11,extend_gap_score=-1)
def pair(q,s,idx=(),min_n=70,min_score=50):
 if min(len(q),len(s))<min_n:return None
 t=clean(s);u=clean(q)
 if al.score(t,u)<min_score:return None
 a=al.align(t,u)[0];mpx={int(j):int(l) for (b,e),(c,d) in zip(*a.aligned) for j,l in zip(range(b,e),range(c,d))}
 if len(mpx)<min_n:return None
 co=tuple(mpx.get(j-1,-1)+1 for j in idx)
 return (int(a.score),len(mpx),round(len(mpx)/len(s),5),round(sum(s[j]==q[l]for j,l in mpx.items())/a.length,5),co,''.join(q[h-1]if h else '-'for h in co))
models={r['model']:r for r in read('models/search.tsv')}
sites={'PF00194':(86,88,111),'PF00484':(6,62,65,8,10),'PF20686':(19,87,98,21,23)}
template={'alpha':{'3B1B':(163,165,182),'4X5S':(96,98,115),'4G7A':(112,114,131),'4XIX':(89,91,108)},'gamma':{'3KWC':(95,122,127),'9JYW':(66,83,88),'6SC4':(73,98,103),'1QRM':(81,117,122),'9QEV':(64,82,87),'3VNP':(65,82,87)},'beta':{'1G5C':(32,87,90),'1EKJ':(52,112,115),'4O1J':(56,112,115),'5SWC':(58,117,120),'3TEN':(35,88,91),'3VQJ':(44,97,100)},'theta_LCIB':{'5B5Y':(61,117,141),'5B5X':(83,143,167),'5K5W':(71,131,155),'6KFS':(57,113,137)},'zeta':{'3BOE':(41,93,103),'3UK8':(62,114,124)}}
pdb=fasta(A/'sources/entities.faa');refs={};other={}
for nm,sets in template.items():
 for k,t in sets.items():
  if k not in pdb:
   z='theta' if nm=='theta_LCIB'else nm
   k2='P'+k if z=='theta'else 'Z1' if k=='3BOE'else'Z2'
   pdb[k]=fasta(V/'classify'/z/'panel.faa')[k2]
  assert ''.join(pdb[k][j-1]for j in t)==('HHH' if nm in('alpha','gamma')else 'CHC'),(k,t)
for nm,sf in [('beta',''),('gamma','_WT')]:
 pp=A/nm;rf=fasta(pp/f'reference{sf}.faa')
 refs[nm]={}
 for r in read(pp/f'roles{sf}.tsv'):
  k=r['id'];seq=rf[k];assert digest(seq)==r['hash'],(nm,k)
  refs[nm][k]=r['role'],seq
refs['gamma']['YrdA']=('nd',{**fasta(A/'controls/all.faa'),**fasta(A/'controls/supplement.faa')}['YrdA'])
for nm in ('cup','iota','eta','theta'):
 pp=V/'classify'/nm;rf=fasta(pp/'panel.faa');other[nm]={}
 for r in read(pp/'references.tsv'):
  k=r['leaf'];seq=rf[k]
  idx=[int(j)-int(r['offset'])-int(r['domain_start'])+1 for j in r['indices'].split(',')if j]
  assert ''.join(seq[j-1]for j in idx)==r['letters'],k
  other[nm][k]=(r['clade'],seq,idx)
def geometry(lane,seq):
 votes={};expected='HHH'if lane in ('alpha','gamma')else 'CHC'
 if lane=='gamma'and seq.count('H')<3:return {},[],()
 for k,idx in template.get(lane,{}).items():
  v=pair(seq,pdb[k],idx,100,60)
  if v and all(v[-2]):votes[k]=v
 geom=collections.defaultdict(list)
 for k,v in votes.items():
  if v[-1]==expected:geom[v[-2]].append(k)
 aux={'beta':{'3TEN','3VQJ'},'gamma':{'9QEV'}}.get(lane,set())
 ranked=sorted([(len(g),len(set(g)-aux),x)for x,g in geom.items()],reverse=True)
 return votes,ranked,ranked[0]if ranked else (0,0,())
def compare(lane,seq):
 pos=[];neg=[];hits={}
 for k,(role,s)in refs[lane].items():
  v=pair(seq,s)
  if not v:continue
  hits[k]=v[:4]
  if role=='pos'and v[3]>=(.35 if lane=='beta'else .4)and v[2]>=(.7 if lane=='beta'else .8):pos.append((v[0],k))
  if role in ('nd','rival','other'):neg.append((v[0],k))
 a,b=max(pos,default=(0,''));x,y=max(neg,default=(0,''))
 return hits,b,a,y,x,bool(a and 10*a>=11*x)
def compete(lane,q):
 hits={};votes={};same=[]
 for k,(g,s,idx)in other[lane].items():
  v=pair(q,s,idx)
  if not v:continue
  if idx:votes[k]=v
  if g=='template':continue
  if s==q:same.append(k);continue
  hits[k]=v[:4]
 def choose(label):
  aa=[(v[0],v[2],k)for k,v in hits.items() if other[lane][k][0]==label and v[2]>=.7];bb=[(v[0],v[2],k)for k,v in hits.items() if other[lane][k][0]!=label]
  ps,_,pk=max(aa,default=(0,0,''));ns,_,nk=max(bb,default=(0,0,''))
  return pk,ps,nk,ns,bool(ps and 10*ps>=11*ns)
 def pocket(a,b):
  if a not in votes or b not in votes:return '----'
  u,v=votes[a],votes[b];return ''.join(u[-1][i]if u[-2][i]and u[-2][i]==v[-2][i] else '-'for i in range(4))
 a,b={'cup':('CupA','CupB'),'iota':('LCIP','MICAH'),'eta':('eta','alpha'),'theta':('positive','negative')}[lane]
 return hits,votes,choose(a),choose(b),pocket('Pt1','Pt2'),pocket('All','Bn3'),same
def map_model(out,k,regions):
 if not regions:return {}
 p=out/(k+'.fa');writefaa(p,regions.items());of=out/(k+'.sto')
 cmd=['hmmalign','--outformat','Pfam','-o',of,models[k]['path'],p]
 subprocess.run(cmd,check=True)
 lines=of.read_text().splitlines();rf=next(r.split()[-1]for r in lines if r.startswith('#=GC RF'))
 cols=[i for i,x in enumerate(rf) if x not in '-. '];assert len(cols)==int(models[k]['length'])
 res={}
 for l in lines:
  if not l or l.startswith(('#','/')):continue
  key,s=l.split()
  assert re.sub('[-.]','',s).upper()==regions[key].upper(),(k,key)
  co=[];aa=[]
  for p1 in sites[k]:
   v=cols[p1-1];aa.append(s[v].upper())
   co.append(sum(x.isalpha()for x in s[:v+1])if s[v].isalpha()else 0)
  res[key]=(''.join(aa),tuple(co))
 assert res.keys()==regions.keys()
 return res
