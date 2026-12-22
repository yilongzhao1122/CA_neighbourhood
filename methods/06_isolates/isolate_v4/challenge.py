from core import *
from concurrent.futures import ThreadPoolExecutor
d=Path('prior_exposure');c=db(3,5);e=c.execute
q0={};src=[]
def tag(t):
 if t not in q0:q0[t]=len(q0)+1
 return q0[t]
for i in (7,8):
 for k,j in load(V/f's{i}/isolates/FROZEN.json').items():
  for col,seq in j['query_sequences'].items():
   src.append(dict(r=tag(seq.rstrip('*')),label='S'+str(i),query_key=k,role=col,anchor=j['window_id'],rel='',same='',fid='',sequence_sha=hashlib.sha256(seq.rstrip('*').encode()).hexdigest()))
ww=e("""select distinct center_query_id,neighbor_id,relative_ORF,same_strand,fid,aa_sha256 from 'panel/focus_flanks.parquet'
 where center_query_id in ('__CA_LOCUS_002__','__CA_LOCUS_003__','__CA_LOCUS_004__') order by 1,3""").fetchall()
assert len(ww)==60
targets={x[-1].encode() for x in ww};seqs={}
if not (d/'old_refs.faa').exists():
 with (B/'s2/dictionary/pool.faa').open('rb',buffering=4194304)as f:
  for l in f:
   if l.startswith(b'>'):
    k=l[1:].strip()
    if k in targets:
     a=next(f).strip();assert hashlib.sha256(a).hexdigest().encode()==k
     seqs[k.decode()]=a.decode()
     if len(seqs)==len(targets):break
 for z,u,i,s,f,h in ww:src.append(dict(r=tag(seqs[h]),label='C01',query_key=u,role='flank',anchor=z,rel=i,same=s,fid=f,sequence_sha=h))
 write(d/'query_links.tsv',src);atomic(d/'old_refs.faa',''.join(f'>{n}\n{a}\n'for a,n in q0.items()))
c.close()
tool=os.environ['TA']+'/diamond'
def step(g):
 v=d/g;v.mkdir(exist_ok=True)
 if (v/'DONE.json').exists():return
 df=Path('align',g,'all.faa');tmp=v/'tmp.dmnd'
 cmd=[[tool,'makedb','--in',df,'-d',tmp,'--threads','10'],
 [tool,'blastp','-d',tmp,'--query',d/'old_refs.faa','--out',v/'search.tsv','--threads','10','--sensitive','--evalue','1e-5','--masking','seg','--index-chunks','1','--max-target-seqs','0','--outfmt','6','qseqid','sseqid','pident','length','qlen','slen','qstart','qend','sstart','send','evalue','bitscore']]
 print(now(),g,'start',flush=True)
 with open(v/'native.log','a')as f:
  for arg in cmd:subprocess.run(arg,stdout=f,stderr=f,check=True)
 if tmp.is_file()and tmp.resolve().is_relative_to(I/d/g):tmp.unlink()
 put(v/'DONE.json',dict(utc=now(),commands=cmd,raw=sha(v/'search.tsv'),ref=sha(d/'old_refs.faa'),input=load(df.with_name('INPUT.json'))['sha']))
 print(now(),g,'ok')
step('G000')
with ThreadPoolExecutor(3)as x:list(x.map(step,list(load('align/plan.json'))[1:]))
put(d/'SEARCH.json',dict(utc=now(),script=sha(__file__),groups=len(load('align/plan.json'))))
