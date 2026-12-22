from common import *
from ca_tree import tsv
from Bio import SeqIO
from concurrent.futures import ThreadPoolExecutor
d=Path('s5/regions');o=d/'clinker';o.mkdir(exist_ok=True)
env=Path('__CA_CLINKER_ENVIRONMENTS__/mag_mining/bin')
book={__CA_PATTERN_001__:'__CA_LOCUS_002__ __CA_LOCUS_003__ __CA_LOCUS_020__ __CA_LOCUS_021__ __CA_LOCUS_022__ __CA_LOCUS_023__',__CA_PATTERN_002__:'__CA_LOCUS_024__ __CA_LOCUS_025__ __CA_LOCUS_026__ __CA_LOCUS_027__ __CA_LOCUS_028__ __CA_LOCUS_029__',__CA_PATTERN_003__:'__CA_LOCUS_030__ __CA_LOCUS_031__ __CA_LOCUS_032__ __CA_LOCUS_033__ __CA_LOCUS_034__ __CA_LOCUS_035__',__CA_PATTERN_004__:'__CA_LOCUS_036__ __CA_LOCUS_037__ __CA_LOCUS_038__ __CA_LOCUS_039__ __CA_LOCUS_040__',__CA_PATTERN_005__:'',__CA_PATTERN_006__:''}
c=db(1,3);e=c.execute
qa=tsv(d/'audit.tsv')
diff=[]
for r in qa:
 if int(r['translation_differences'])==0:continue
 a=r['query_id'];rec=SeqIO.read(d/'gbk'/(a+'.gbk'),'genbank')
 for feat in rec.features:
  k=feat.qualifiers['locus_tag'][0]
  if k not in r['affected_ids'].split(','):continue
  nt=feat.extract(rec.seq);calc=str(nt.translate(table=11)).removesuffix('*');obs=feat.qualifiers['translation'][0]
  assert len(calc)==len(obs)
  for i,(x,y) in enumerate(zip(calc,obs)):
   if x==y:continue
   cod=str(nt[i*3:i*3+3])
   diff.append(dict(anchor=a,gene=k,aa_index=i+1,codon=cod,table11=x,recorded=y,reason='alternate_start'if not i and y=='M'else 'ambiguous_bases' if set(cod)-set('ACGT') else 'unexplained'))
write(d/'translation_differences.tsv',diff)
put(d/'DIFFERENCES.json',dict(utc=now(),n_genes=len({x['gene']for x in diff}),n_pos=len(diff),types=collections.Counter(x['reason'] for x in diff)))
selected=[]
for pid,t in book.items():
 arr=t.split() if t else [x[0]for x in e(f"select query_id from '{d}/requested.parquet' where pid={pid} and role='other_cases' order by query_id").fetchall()]
 arr+= [x[0]for x in e(f"""select distinct query_id from '{d}/requested.parquet' where pid={pid} and role='near_CA' order by query_id limit 2""").fetchall()]
 book[pid]=list(dict.fromkeys(arr))
 for q in book[pid]:
  assert (d/'gbk'/(q+'.gbk')).exists(),q
  selected.append(dict(pid=pid,query_id=q))
write(o/'cases.tsv',selected)
dump(c,f"""select a.pid,a.query_id as window_center,q.query_id,q.rel,q.fid,q.aa_sha256,q.center_strand=q.strand as same_direction,t.rel is not null as member,q.rel=0 as slot
 from read_csv('{o}/cases.tsv',delim='\t',header=true)a join '{d}/contexts.parquet' q on a.query_id=q.anchor left join 's5/fixed/tokens.parquet' t on a.pid=t.pid and t.rel=q.rel and q.fid=t.fid and t.orientation=if(q.center_strand=q.strand,1,-1) order by 1,2,4""",o/'features.tsv')
c.close()
def one(pid):
 folder=o/str(pid);folder.mkdir(exist_ok=True)
 flag=folder/'DONE.json'
 if flag.exists():return load(flag)
 inputs=[str(d/'gbk'/(k+'.gbk'))for k in book[pid]]
 cmd=[str(env/'clinker'),*inputs,'-j','2','-i','0.3','-s',str(folder/'session.json'),'-p',str(folder/'index.html'),'-o',str(folder/'alignments.tsv'),'-dl','\t','-dc','6','-ufo']
 print(now(),pid,cmd,flush=True)
 assert not (folder/'session.json').exists()
 with (folder/'native.log').open('w') as f:
  subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,check=True,env=dict(os.environ,PATH=str(env)+':'+os.environ['PATH'],MPLCONFIGDIR=str(N/'tmp')))
 obj=load(folder/'session.json')
 assert obj and (folder/'index.html').stat().st_size>500
 m=dict(utc=now(),pid=pid,cmd=cmd,inputs={k:digest(k)for k in inputs},sha={k:digest(folder/k) for k in ['session.json','alignments.tsv','index.html']},version='0.0.31')
 put(flag,m);return m
res=[one(__CA_PATTERN_001__)]
with ThreadPoolExecutor(3)as t:res.extend(t.map(one,list(book)[1:]))
put(o/'DONE.json',dict(utc=now(),n=len(res),regions=len(selected),pids=list(book)))
