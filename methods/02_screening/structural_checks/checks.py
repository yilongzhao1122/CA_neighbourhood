from run import *
from concurrent.futures import ThreadPoolExecutor
cases=[(s,site,rad,seed) for s in ['1G5C','3VQJ'] for site,rad,seed in [('zinc',0.9,1),('water',0.7,1),('water',1.1,1),('water',0.9,2),('water',0.9,3)]]+[('3VQJ','water2',0.9,1)]
with ThreadPoolExecutor(max_workers=3) as pool:list(pool.map(lambda args:run(*args),cases))
