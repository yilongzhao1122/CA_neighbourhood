from pathlib import Path
import csv
import pandas as pd
import numpy as np
rows=[]
for d in sorted(Path('output').iterdir()):
 cfg={s.split()[0]:s.split()[1] for s in (d/'config.txt').read_text().splitlines() if len(s.split())>1}
 runs=list(csv.DictReader(open(d/'out/analysis/tunnel_characteristics.csv'),skipinitialspace=True))
 r=runs[0]
 assert r['Tunnel cluster']=='1' and float(r['Throughput'])==max(float(c['Throughput']) for c in runs)
 rows.append([d.name,d.name[:4],d.name[5:],len(runs),cfg['probe_radius'],cfg['seed'],cfg['shell_depth'],cfg['starting_point_protection_radius'],'Surface space' in (d/'log.txt').read_text(),float(r['Bottleneck radius']),float(r['Length'])])
df=pd.DataFrame(rows,columns='run pdb settings n_tunnels probe_A seed shell_depth_A protection_A origin_warning bottleneck_radius_A length_A'.split())
df.to_csv('CAVER_runs.csv',index=False)
pairs=df[df.pdb=='1G5C'].merge(df[df.pdb=='3VQJ'],on='settings')
print(pairs[['settings','bottleneck_radius_A_x','bottleneck_radius_A_y','length_A_x','length_A_y']].round(3).to_string(index=False))
assert len(pairs)==10 and (pairs.length_A_x<pairs.length_A_y).all() and (pairs.bottleneck_radius_A_x>pairs.bottleneck_radius_A_y).all()
tests=pd.read_csv('reference_tests.csv')
print('Withheld groups',tests['Withheld group ID'].nunique())
for k,g in tests.groupby(['Screen','Reference group']):
 print(k,len(g),*(sum(g[f]=='Pass') for f in ['Residues','Qualifying CA match','Margin test']))
