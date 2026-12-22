from stability import *
import threading
from queue import SimpleQueue
# Read long runs sequentially across NFS. Never compete with the first three ascending readers.
slock=threading.Lock()
chosen=set()
def worker(i):
 while True:
  with slock:
   remain=[s for s in sorted(m['files']) if not (root/(s+'.parquet')).exists() and s not in chosen]
   if len(remain)<=9:return
   s=remain[-1];chosen.add(s)
  one(s)
  put('state/progress_stability_back'+str(i)+'.json',dict(utc=now(),last=s))
with cf.ThreadPoolExecutor(4) as th:list(th.map(worker,range(4)))
