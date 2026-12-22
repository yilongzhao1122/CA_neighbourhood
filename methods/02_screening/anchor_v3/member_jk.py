from base import *
import fcntl,psutil,math,concurrent.futures as ft
from io import StringIO
from Bio import Phylo
J=B/'independent_checks_20261215'
lock=open(J/'lock','a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
assert not (J/'BETA_DONE.json').exists()
if not (J/'START.json').exists():put(J/'START.json',dict(utc=now(),end=time.time()+21600,design=sha((J/'DESIGN_CN.md').read_text())))
st=json.load(open(J/'START.json'));assert st['design']==sha((J/'DESIGN_CN.md').read_text())
K=B/'beta';blocks=json.load(open(K/'design.json'))['units'];assert len(blocks)==10
c=db(4);e=c.execute
e("create view sites as select * from 'deliverables/beta_members.parquet' where strict_context or extra_support")
domains={a for a, in e("select distinct domain from sites").fetchall()}
old=dict(fasta(T/'extended_aligned.faa'));align={}
for k,s in fasta(T/'extended_query.faa'):
 key=sha(s)
 if key in align:assert align[key]==old[k]
 align[key]=old[k]
for k,s in fasta(K/'memberwise/t14/eligible.afa'):
 assert k not in align
 align[k]=s
al={sha(align[k]):align[k] for k in sorted(domains)}
assert all(len(s)==83 for s in al.values())
tab(J/'domain_to_alignment.tsv',(dict(domain=k,aln=sha(align[k]))for k in sorted(domains)))
print(now(),len(domains),len(al))
def run(block):
 d=K/block;wd=J/block;wd.mkdir(exist_ok=True)
 oldq=dict(fasta(d/'query.afa'));cache={}
 for r in rows(d/'votes.tsv'):
  k=sha(oldq[r['id']])
  if k not in al:continue
  v=(int(r['edge']),float(r['top_LWR']),r['hydro']=='True',float(r['margin']),r['call'])
  if k in cache:assert v==cache[k],(v,cache[k])
  cache[k]=v
 miss=sorted(al.keys()-cache.keys());assert len(miss)>0
 q=wd/'novel.afa';meta=wd/'EPA.json';o=wd/'epa_result.jplace'
 spec=next(l.split(' -m "')[1].split('"')[0]for l in (d/'reference.afa.iqtree').read_text().splitlines()if l.startswith('--alisim ')and ' -m "'in l).replace('+I{','+IU{')
 cmd=list(map(str,[O/'tools/epa-ng-env/bin/epa-ng','--ref-msa',d/'reference.afa','--tree',d/'reference.afa.treefile','--query',q,'--model',spec,'--threads',7,'--outdir',wd,'--no-heur','--no-pre-mask','--filter-min-lwr',0,'--filter-max',100,'--precision',10]))
 if meta.exists():
  r=json.load(open(meta));assert r.get('exit')==0 and r['submitted']==cmd and o.is_file()
  assert dict(fasta(q))=={k:al[k]for k in miss}
 else:
  assert not o.exists()and time.time()<st['end']
  q.write_text(''.join('>'+k+'\n'+al[k]+'\n'for k in miss))
  with open(wd/'epa.log','w')as f:
   h=subprocess.Popen(cmd,stdout=f,stderr=f,cwd=wd)
   p=psutil.Process(h.pid)
   r=dict(utc=now(),pid=h.pid,born=p.create_time(),cmd=p.cmdline(),owner=p.username(),cpu=p.cpu_affinity(),submitted=cmd,n=len(miss),reuse=len(cache))
   put(meta,r)
   try:rc=h.wait(timeout=max(1,st['end']-time.time()))
   except subprocess.TimeoutExpired:
    h.terminate();r.update(ended=now(),exit=h.wait(),timeout=True);put(meta,r);raise
   r.update(ended=now(),exit=rc);put(meta,r);assert rc==0
 print(now(),block,len(cache),len(miss))
 return block,cache
assert 70<=len(os.sched_getaffinity(0))<=80
with ft.ThreadPoolExecutor(max_workers=10)as pool:known=dict(pool.map(run,blocks))
votes={k:[]for k in al}
for tag in blocks:
 wd=J/tag
 z=json.load(open(wd/'epa_result.jplace'))
 tree=Phylo.read(StringIO(re.sub(r'\{([0-9]+)\}',r'[ed=\1]',z['tree'])),'newick')
 nodes={i.name for i in tree.get_terminals()};neg={n for n in nodes if n.startswith(('COS_','CS2_'))};assert len(neg)>=4
 assert nodes=={n for n,s in fasta(K/tag/'reference.afa')}
 hydro={}
 for t in tree.find_clades():
  if t.comment:
   a={i.name for i in t.get_terminals()};hydro[int(t.comment[3:])]=a<=neg or (nodes-a)<=neg
 assert len(hydro)==2*len(nodes)-3
 i,w,l=[z['fields'].index(v)for v in ('edge_num','like_weight_ratio','likelihood')]
 vs=known[tag].copy()
 for g in z['placements']:
  v=g['p'];assert len(v)==len(hydro)and abs(sum(u[w]for u in v)-1)<1e-5 and {u[i] for u in v}==set(hydro)
  b=max(v,key=lambda u:u[l]);h=hydro[b[i]]
  margin=max(u[l]for u in v if not hydro[u[i]])-max(u[l]for u in v if hydro[u[i]])
  for k in g['n']:
   assert k not in vs
   vs[k]=(b[i],b[w],h,round(margin,5),'U'if b[w]<.7 else 'H'if h else 'C')
 assert vs.keys()==al.keys()
 for k,v in vs.items():votes[k].append(v)
 tab(wd/'calls.tsv',(dict(aln=k,edge=v[0],weight=v[1],hydro=v[2],margin=v[3],call=v[4],reused=k in known[tag])for k,v in sorted(vs.items())))
 del vs,z
def summary():
 for k,v in sorted(votes.items()):
  assert len(v)==10
  yield dict(aln=k,jk_flips=sum(x[2]for x in v),jk_high=sum(x[4]=='H'for x in v),jk_alt=sum(x[4]=='C'for x in v),min_delta=min(x[3]for x in v),max_hyd_lwr=max([x[1]for x in v if x[2]],default=0),block_flips='|'.join(n for n,x in zip(blocks,v)if x[2]),block_high='|'.join(n for n,x in zip(blocks,v)if x[4]=='H'))
tab(J/'beta_alignment.tsv',summary())
e(f"create table obs as select * from read_csv('{J}/beta_alignment.tsv',delim='\t',header=true)")
e(f"create view mp as select * from {tsv(J/'domain_to_alignment.tsv')}")
e(f"create view rep as select id,hyd_top::int rep_flips,min_margin::double rep_delta from {tsv(K/'stability.tsv')}")
e("""create table out1 as select s.*,mp.aln,o.*exclude(aln),rep_flips,rep_delta,
 case when model='PF00484' then member_call<>'direct_veto' and jk_flips=0 and (member_call in ('one_nonhydro','two_nonhydro') or min_delta>=ln(100)) end as diagnostic_support
 from sites s join mp using(domain) join obs o using(aln) left join rep on rep.id=s.subgroup_representative_AA""")
a=e("select count(*),count(distinct (shard,query_id)),count(distinct domain),count(distinct aa_sha256),countif(rep_flips is null),countif(aa_sha256=subgroup_representative_AA),countif(aa_sha256=subgroup_representative_AA and (rep_flips<>jk_flips or abs(rep_delta-min_delta)>1e-4)) from out1").fetchone()
print(a);assert a[0]==a[1]==96441 and a[2]==len(domains)
dump(c,'select * from out1',str(J/'beta_members_jk.parquet'))
dump(c,'select shard,query_id,model,strict_context,member_call,rep_flips,jk_flips,jk_high,jk_alt,min_delta,max_hyd_lwr,block_flips,block_high,diagnostic_support from out1 order by shard,query_id',str(J/'beta_loci.parquet'))
dump(c,"""select strict_context,model,member_call,count(*) loci,count(distinct aa_sha256) aa,count(distinct domain) domains,countif(jk_flips>0) flipped,countif(jk_high>0) high,countif(jk_flips>0 and rep_flips=0) new_flip,countif(jk_flips=0 and min_delta>=ln(100)) strong_margin,countif(diagnostic_support) supported,countif(full_window and r70) eligible70,countif(full_window and r70 and jk_high>0) high70,countif(full_window and r90) eligible90,countif(full_window and r90 and jk_high>0) high90 from out1 group by all order by 1 desc,2,3""",str(J/'beta_summary.tsv'))
dump(c,"""select strict_context,model,block_flips,block_high,count(*) loci,count(distinct aa_sha256) aa from out1 where jk_flips>0 group by all order by 1 desc,2,5 desc""",str(J/'beta_combinations.tsv'))
put(J/'BETA_DONE.json',dict(utc=now(),loci=a[0],domains=a[2],aa=a[3],alignment_count=len(al),no_representative=a[4],rep_equal=a[5],rep_difference=a[6],cached={k:len(v) for k,v in known.items()},new_calls=sum(len(al)-len(v)for v in known.values()),eligible='complete window and corresponding MAG representative only',s5_unmodified=True))
print((J/'BETA_DONE.json').read_text())
