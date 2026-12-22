from core import *
import gzip
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
from tmtools import tm_align
D=root/'inputs'
def atoms(tag):
 with gzip.open(D/(tag+'.pdb.gz'),'rt') as f:
  chain=PDBParser(QUIET=True).get_structure(tag,f)[0]['A']
 residues=[r for r in chain if r.id[0]==' ' and r.has_id('CA')]
 xyz=np.array([r['CA'].coord for r in residues],dtype=float)
 seq=''.join(seq1(r.resname) for r in residues)
 zn=next(a for a in chain.get_atoms() if a.element=='ZN')
 donors=sorted([(a.parent.id[1],a.parent.resname,a.name,a.coord,float(zn-a)) for r in residues for a in r if a.element in ('N','S') and zn-a<2.6])
 assert len(donors)==3
 print(tag,len(seq),[(r,s,a,round(d,3)) for r,s,a,p,d in donors])
 return xyz,seq,zn.coord,donors,chain
x,s,h,d,c=atoms('5SWC');y,t,k,e,f=atoms('3VQJ')
a=tm_align(y,x,t,s)
al=sum(v!='-' and w!='-' for v,w in zip(a.seqxA,a.seqyA))
b=lambda p:p@a.u.T+a.t
print(al,a.rmsd,a.tm_norm_chain1,a.tm_norm_chain2,'Zn',np.linalg.norm(h-b(k)))
rows=[]
for name,tag,model,M,site,met,bb in [('CcaA','5SWC',c,lambda p:p,d,h,x),('COSase','3VQJ',f,b,e,k,y)]:
 for i,p in enumerate(bb):rows.append([tag,'trace',i,'CA',0,*M(p)])
 rows.append([tag,'metal',301,'Zn',0,*M(met)])
 for i,(num,res,atom,pos,dist) in enumerate(site):
  for j in (['CA','CB','SG'] if res=='CYS' else ['CA','CB','CG','ND1','CE1','NE2','CD2']):
   rows.append([tag,res,num,j,dist if j==atom else 0,*M(model[num][j].coord)])
save(pd.DataFrame(rows,columns='pdb feature residue atom d_Zn x y z'.split()),'S19_coordinates.tsv')
save(pd.DataFrame([['5SWC_A','3VQJ_A',len(s),len(t),al,a.rmsd,a.tm_norm_chain2,a.tm_norm_chain1,np.linalg.norm(h-b(k))]],columns='fixed moving fixed_length moving_length aligned_CA rmsd_A TM_fixed TM_moving Zn_distance_A'.split()),'S19_TMalign.tsv')
