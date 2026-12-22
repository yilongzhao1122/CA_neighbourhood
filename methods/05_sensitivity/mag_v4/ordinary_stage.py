from common import *
for k in ['ordinary_review','ordinary_clinker']:
 subprocess.run([sys.executable,'-u','bin/'+k+'.py'],check=True)
