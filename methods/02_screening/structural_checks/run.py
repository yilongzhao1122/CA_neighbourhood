import os,sys,subprocess
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parent
os.chdir(root)
def run(s,site='water',rad=0.9,seed=1):
 f=Path('output')/f'{s}_{site}_{rad}_{seed}';d=f/'in'; d.mkdir(parents=True,exist_ok=True)
 pdb=Path(s+'.pdb').read_text().splitlines(); atoms=[l for l in pdb if l.startswith('ATOM')]
 (d/(s+'.pdb')).write_text('\n'.join(atoms)+'\nEND\n')
 zn=np.fromstring(next(l for l in pdb if l[17:20].strip()=='ZN' and l[21]=='A')[30:54],sep=' ')
 waters=[np.fromstring(l[30:54],sep=' ') for l in Path('files/'+s+'.pdb').read_text().splitlines() if l.startswith('HETATM') and l[17:20]=='HOH' and l[21]=='A']
 wat=[w for w in waters if np.linalg.norm(w-zn)<2.5]
 start={'water':wat[0],'zinc':zn,'water2':wat[-1]}[site]
 base=Path('bin/config.txt').read_text().replace('#starting_point_coordinates','starting_point_coordinates '+' '.join(map(str,start))).replace('probe_radius 0.9','probe_radius '+str(rad)).replace('seed 1    #','seed '+str(seed)+'    #')
 (f/'config.txt').write_text(base)
 with (f/'log.txt').open('w') as fh:
  ret=subprocess.run(['java','-Xmx1024m','-jar','bin/caver.jar','-home',str(root/'bin'),'-pdb',str(d.resolve()),'-conf',str((f/'config.txt').resolve()),'-out',str((f/'out').resolve())],stdout=fh,stderr=subprocess.STDOUT)
 print(f,ret.returncode)
if __name__=='__main__':
 for s in ['1G5C','3VQJ']:run(s)
