from run import *
for s in ['1G5C','3VQJ']:
 for depth in [3,5]:
  base=Path('output')/(s+'_water_0.9_1')
  f=base.with_name(base.name+'_protect'+str(depth))
  f.mkdir(exist_ok=True)
  (f/'config.txt').write_text((base/'config.txt').read_text().replace('starting_point_protection_radius 4','starting_point_protection_radius '+str(depth)))
  with (f/'log.txt').open('w') as h:
   subprocess.run(['java','-Xmx1024m','-jar','bin/caver.jar','-home',str(root/'bin'),'-pdb',str((base/'in').resolve()),'-conf',str((f/'config.txt').resolve()),'-out',str((f/'out').resolve())],stdout=h,stderr=subprocess.STDOUT,check=True)
