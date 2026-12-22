from core import *
tool=os.environ['TA']+'/diamond'
ref=V/'partners/syn.faa'
assert set(x[1:].strip()for x in ref.open() if x.startswith('>'))==set('F3 D3 F4 D4 D1 D2 F1 CupS P73225 P73227'.split())
def step(g):
 d=Path('ndh',g);d.mkdir(parents=True,exist_ok=True)
 p=d/'DONE.json'
 if p.exists():return
 df=Path('align',g,'all.faa')
 m=load(df.with_name('INPUT.json'))
 assert sha(df)==m['sha']
 tmp=d/'translate.dmnd'
 cmd=[[tool,'makedb','--in',df,'-d',tmp,'--threads','12'],
 [tool,'blastp','-d',tmp,'--query',ref,'--out',d/'raw.tsv','--threads','12','--sensitive','--evalue','1e-8','--max-target-seqs','0','--outfmt','6','qseqid','sseqid','pident','length','qlen','slen','qstart','qend','sstart','send','evalue','bitscore']]
 with open(d/'native.log','a')as f:
  for a in cmd:subprocess.run(a,stdout=f,stderr=f,check=True)
 c=db(3,3);e=c.execute
 n=sqlcopy(e,f"""with h as(select r,qid,ident,(qe-qs+1)/ql cov,(se-ss+1)/sl scov,bits,ev from read_csv('{d}/raw.tsv',header=false,delim='\t',columns={{'r':'VARCHAR','qid':'INTEGER','ident':'FLOAT','n':'INTEGER','ql':'INTEGER','sl':'INTEGER','qs':'INTEGER','qe':'INTEGER','ss':'INTEGER','se':'INTEGER','ev':'DOUBLE','bits':'FLOAT'}})
 where ident>=35 and (qe-qs+1)*10>=7*ql),
 b as(select *,lead(bits,1,0)over w other from h window w as (partition by qid order by bits desc,r)qualify row_number()over w=1)
 select *,case when bits>=1.1*other then r else 'ndh_ambiguous'end as tag from b""",d/'ndh.parquet')
 if tmp.is_file() and tmp.resolve().is_relative_to(I/'ndh'/g):tmp.unlink()
 put(p,dict(utc=now(),commands=cmd,source=sha(ref),translated=m['sha'],n=n,output=sha(d/'ndh.parquet')))
start=time.monotonic();bad=[]
while True:
 pending=[g for g in load('align/plan.json')if g not in bad and not Path('ndh',g,'DONE.json').exists()]
 ready=[g for g in pending if Path('align',g,'INPUT.json').exists()]
 put('ndh/lane.json',dict(utc=now(),bad=bad,pending=pending,ready=ready))
 if not pending:break
 if not ready:
  if time.monotonic()-start>15000:break
  time.sleep(25);continue
 g=ready[0]
 print(now(),g,flush=True);step(g)
sys.exit(bool(pending or bad))
