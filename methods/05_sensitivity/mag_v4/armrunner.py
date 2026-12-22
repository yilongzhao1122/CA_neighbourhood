from armread import *
def main():
 b=Path('bin/armcalc.'+digest('bin/armcalc.cpp')[:10])
 if not b.exists():
  subprocess.run(['g++','-O3','-std=c++17','-march=native','-fopenmp','-o',str(b)+'.tmp','bin/armcalc.cpp','-lzstd'],check=True)
  Path(str(b)+'.tmp').replace(b)
 def execute(tags):
  start=time.time();subprocess.run([b,str(min(len(tags),len(os.sched_getaffinity(0)))),'0',*tags],check=True)
  print('done',tags,'elapsed',time.time()-start,flush=True)
 if not (dest/'VERIFY.json').exists():
  execute(['verify'])
  result=test();print(result);put(dest/'VERIFY.json',result)
 if 'test' in sys.argv:return
 assert load(dest/'VERIFY.json')['code']==digest('bin/armcalc.cpp')
 completed={}
 while len(completed)<57:
  files=[x for x in sorted((d/'support').glob('k*.json')) if x.stem not in completed]
  if not files:
   j=load('state/profile_full.json');assert j['status']=='running'
   time.sleep(30);continue
  remaining=[x.stem for x in files if not (dest/(x.stem+'.ok')).exists()]
  if remaining:execute(remaining)
  for f in files:
   n,total,length=map(int,(dest/(f.stem+'.ok')).read_text().split())
   assert n==load(f)['support_sets'] and total==n*10800 and length==(dest/(f.stem+'.zst')).stat().st_size
   with (dest/(f.stem+'.idx.tsv')).open() as x:
    idx=list(blocks(f.stem)); assert sum(i['n'] for i in idx)==n
    read(f.stem,idx[-1])
   completed[f.stem]=[n,total,length]
  put('state/progress_matrices.json',dict(utc=now(),done=len(completed),expected=57,sets=sum(t[0]for t in completed.values()),cells=sum(t[1]for t in completed.values()),bytes=sum(t[2]for t in completed.values())))
 put(dest/'DONE.json',dict(utc=now(),files=completed,code=digest('bin/armcalc.cpp'),QC=load(dest/'VERIFY.json')))
if __name__=='__main__':main()
