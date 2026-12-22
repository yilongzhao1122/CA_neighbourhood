from pathlib import Path
import numpy as np, sys
from scipy.spatial import Voronoi,cKDTree
from scipy.spatial.transform import Rotation as R
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
def atoms(sid):
 rec=Path('files/'+sid+'.pdb').read_text().splitlines()
 atoms=[l for l in rec if l[:6] in ('ATOM  ','HETATM') and l[16] in ' A' and l[76:78].strip()!='H' and (l.startswith('ATOM') or l[17:20].strip()=='ZN')]
 tr=np.array([[float(x) for x in l.split()[4:]] for l in rec if l.startswith('REMARK 350   BIOMT')]).reshape(-1,3,4)
 lines=[]
 for i,m in enumerate(tr if sid in ('3VQJ','1QRM') else tr[:1]):
  for l in atoms:
   if sid=='1G5C' and l[21] not in 'AB':continue
   xyz=m@np.r_[np.fromstring(l[30:54],sep=' '),1.]
   chain=l[21] if i==0 else 'ABCD'[i]
   lines.append(l[:6]+f'{len(lines)+1:5}'+l[11:16]+' '+l[17:21]+chain+l[22:30]+''.join(f'{x:8.3f}' for x in xyz)+l[54:])
 Path(sid+'.pdb').write_text('\n'.join(lines)+'\nEND\n')
 return lines
def model(sid):
 ls=atoms(sid)
 xyz=np.array([np.fromstring(l[30:54],sep=' ')for l in ls])
 tags=np.array([l[21]+str(int(l[22:26]))+'-'+l[17:20].strip()+'-'+l[12:16].strip()for l in ls])
 zn=xyz[[l[17:20].strip()=='ZN' and l[21]=='A' for l in ls]][0]
 xyz-=zn
 print(sid,'nearby',tags[np.linalg.norm(xyz,axis=1)<2.6])
 if sid in ('1QRM','9QEV'):
  for residue in ([62,84,202,75] if sid=='1QRM' else [46,67,159,58]):
   inds=np.where([int(l[22:26])==residue for l in ls])[0]
   j=inds[np.linalg.norm(xyz[inds],axis=1).argmin()];print(tags[j],xyz[j].round(2))
  return
 ids=[i for i,l in enumerate(ls) if l.startswith('ATOM')]
 xyz=xyz[ids];tags=tags[ids]
 radii=np.array([{'C':1.7,'N':1.55,'O':1.52,'S':1.8}[ls[i][76:78].strip()] for i in ids])
 mask=np.linalg.norm(xyz,axis=1)<32
 vor=Voronoi(xyz[mask])
 vt=vor.vertices
 edge=np.array([pair for ridge in vor.ridge_vertices if -1 not in ridge for pair in zip(ridge,ridge[1:]+ridge[:1])])
 edge=np.unique(np.sort(edge,axis=1),axis=0)
 edge=edge[(np.linalg.norm(vt[edge],axis=2)<23).all(axis=1)]
 aa,bb=edge.T
 tr=cKDTree(xyz)
 def clear(pts):
  dd,ii=tr.query(pts,k=12)
  return np.min(dd-radii[ii],axis=1)
 dist=np.linalg.norm(vt[aa]-vt[bb],axis=1)
 cl=np.array([clear(vt[aa]*u+(1-u)*vt[bb]) for u in np.linspace(0,1,7)])
 rad=cl.min(axis=0)
 cv=clear(vt)
 near=np.where((np.linalg.norm(vt,axis=1)<3.55)&(cv>.7))[0]
 rec=Path('files/'+sid+'.pdb').read_text().splitlines()
 water=[np.fromstring(l[30:54],sep=' ')-zn for l in rec if l[17:20]=='HOH' and l[21]=='A' and l.startswith('HETATM') and l[16] in ' A' and np.linalg.norm(np.fromstring(l[30:54],sep=' ')-zn)<2.5][0]
 src=near[np.linalg.norm(vt[near]-water,axis=1).argmin()]
 for power in [1,2,4]:
  ok=rad>0.05
  g=coo_matrix((dist[ok]/np.minimum(rad[ok],3.5)**power,(aa[ok],bb[ok])),shape=(len(vt),)*2).tocsr()
  length,pre=dijkstra(g,directed=False,indices=src,return_predecessors=True)
  exits=np.where((cv>=3.5)&(np.linalg.norm(vt,axis=1)>8))[0]
  end=exits[length[exits].argmin()]
  ids=[end]
  while ids[-1]!=src:ids.append(pre[ids[-1]])
  path=vt[ids[::-1]];print('power',power,'start',path[0].round(2),'water',water.round(2),'end',path[-1].round(1),'distance',round(np.linalg.norm(path[-1]),2),'bottleneck',round(min(clear(path)),2))
  if power!=2:continue
  v=np.r_[0,np.cumsum(np.linalg.norm(np.diff(path,axis=0),axis=1))]
  points=np.array([np.interp(np.linspace(0,v[-1],int(1+v[-1]*10)),v,col) for col in path.T]).T
  c=clear(points);np.savetxt(sid+'.txt',np.c_[points,c],fmt='%.5f')
  print('near constriction',tags[tr.query(points[c.argmin()],k=7)[1]],round(min(c),2))
  print('along',tags[np.unique(tr.query(points,k=3)[1])][:42])
if __name__=='__main__':
 for sid in ['1QRM','9QEV','1G5C','3VQJ']:model(sid)
