from core import *
import fcntl
g=sys.argv[1];d=Path('screen',g);a=Path('align',g)
assert g in load(f'screen/lane{(int(g[1:])-1)%2}.json')['bad']
fd=(d/'LOCK').open('w');fcntl.flock(fd,fcntl.LOCK_EX|fcntl.LOCK_NB)
assert not (d/'DONE.json').exists()
h=sha(a/'all.faa')
assert h==load(a/'INPUT.json')['sha']
models={i['model']:i for i in read('models/search.tsv')};rps=load('models/rps.json');raw={}
for k in [*models,*rps]:
 fn=d/(k+'.txt');j=load(d/(k+'.json'))
 assert j['sha']==sha(fn)
 if k in models:assert b'# [ok]' in fn.read_bytes()[-188:],k
 raw[k]=sum(1 for i in fn.open()if not i.startswith('#') and i.strip())
c=db(2,3);e=c.execute
assert not e(f"select count(*) from '{d}/calls.parquet' anti join '{a}/unique.parquet'using(qid)").fetchone()[0]
counts=dict(e(f"select model,count(distinct qid) from '{d}/calls.parquet' group by 1").fetchall())
n=e(f"select count(*)from '{d}/calls.parquet'").fetchone()[0]
assert n==sum(1 for x in read(d/'calls.tsv'))
zero=[k for k in ['PF00484','PF00194','COG0663','cd00710','PF05982','PF00543','K02036','K02037','K02038']if k not in counts]
assert zero and all(k in models and raw[k]==0 for k in zero),(zero,{k:raw.get(k)for k in zero})
put(d/'ZERO_AUDIT.json',dict(utc=now(),zero=zero,raw=raw,initial=sha('bin/scan.py'),message='All native searches checked. No minimum number of biological positives required.'))
print(g,len(raw),n,zero)
put(d/'DONE.json',dict(utc=now(),g=g,proteins=load(a/'INPUT.json')['unique'],tasks=len(raw),records=n,counts=counts,script=sha(__file__),data=h,model_manifest=sha('models/search.tsv'),result=sha(d/'calls.parquet'),check=sha(d/'ZERO_AUDIT.json')))
