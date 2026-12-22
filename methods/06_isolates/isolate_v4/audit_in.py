from core import *
import concurrent.futures as ft
d=Path('coverage');d.mkdir(exist_ok=True)
cs=list(read('census/accepted.tsv'));scope=load('census/SCOPE.json')
for p,k in scope['sha'].items():assert sha(Path('census',p))==k,p
allb={j['batch']for j in cs};plan=load('align/plan.json');bc={q:g for g,bb in plan.items() for q in bb}
assert len(allb)==sum(map(len,plan.values()))==len(bc)==129 and set(bc)==allb
rows=[];fo=[];errors=[];checks=[];rep=[]
rec=collections.defaultdict(list);ver=[]
for j in map(json.loads,open('logs/events.jsonl')):
 if j['event']=='verified':ver.append(j)
 if j['event']=='failure':
  errors.append(dict(phase='transfer',batch=j['batch'],accession='',issue=j['message'][:400].replace('\n',' '),resolution='see subsequent verified receipt',utc=j['utc']))
assert not load('logs/handle.json')['failed']
def validate(b):
 p=Path('genomes',b)
 v=load(p/'DONE.json')
 assert not v['errors'] and not v['unchecked'] and v['processed']==v['accepted']
 for k,z in v['sha'].items():assert sha(p/k)==z,(b,k)
 return b,v
with ft.ThreadPoolExecutor(3)as x:
 for b,v in x.map(validate,sorted(allb)):
  p=Path('genomes',b)
  if (p/'recovered_length.jsonl').exists():
   for j in map(json.loads,open(p/'recovered_length.jsonl')):
    rec[j['accession']].append(j['seq'])
  if (p/'failures.json.attempt1').exists():
   for j in load(p/'failures.json.attempt1')['failures']:
    errors.append(dict(phase='parse',batch=b,accession=j['accession'],issue=j['error'],resolution='checked GFF region and assembly totals '+','.join(rec[j['accession']]),utc=v['utc']))
  uu=[j for j in ver if j['batch']==b]
  if uu:assert uu[-1]['count']==v['processed']
  fo.append(dict(group_id=bc[b],batch=b,**{k:v[k]for k in ['utc','processed','accepted','cds','translated','flags','errors','unchecked','script']},pc_bytes=uu[-1]['bytes']if uu else '',pc_sha=uu[-1]['sha256']if uu else '',receipt=sha(p/'DONE.json')))
  for j in read(p/'checksums.tsv'):
   if j['official'] and j['md5']:assert j['md5']==j['official'],j
   checks.append(dict(batch=b,**j))
  for x in read(p/'coverage.tsv'):rows.append(dict(group_id=bc[b],**x,missing_length_recovered=','.join(rec[x['accession']])))
  rep.extend(read(p/'replicons.tsv'))
assert len(rows)==len(cs)==len({k['accession']for k in rows})and {(j['accession'],j['biosample'],j['aid']) for j in rows}=={(j['accession'],j['biosample'],j['aid'])for j in cs}
for name,tmp in [('assembly_coverage',rows),('batches',fo),('checksums',checks),('failures',errors),('replicons',rep)]:write(d/(name+'.tsv'),tmp)
c=db(6,13);e=c.execute
T=' '.join([])
e("create view ref as select * from read_csv('coverage/assembly_coverage.tsv',delim='\t',all_varchar=true)")
e("create temp table tally as select aid,count(*) n,count(aa_sha256)na,sum(is_full)nv,sum(pseudo)np,sum(partial)pt,countif(nseg>1)parts,sum(cross_origin)cr from 'genomes/*/cds.parquet'group by 1")
err=e('select accession from ref full join tally on ref.aid::int=tally.aid where ref.aid is null or tally.aid is null or n<>cds::int or na<>translated::int or nv<>valid::int or np<>n_pseudo::int or pt<>n_partial::int or parts<>n_multisegment::int or cr<>n_cross::int').fetchall()
assert not err,err[:8]
out=dict(utc=now(),assembly=len(rows),by_annotation=collections.Counter(x['annotation_type']for x in rows),replicons=len(rep),topology=collections.Counter(x['topology']for x in rep),molecule=collections.Counter(x['molecule']for x in rep),no_cds_rep=sum(int(x['cds'])==0 for x in rep),flags=collections.Counter(x['flags']for x in rows),sums={k:sum(int(x[k]or 0)for x in rows)for k in 'expected_rep actual_rep with_coord bases expected_bp cds raw_cds_rows translated nonpseudo_missing valid n_pseudo n_partial n_multisegment n_cross duplicate_faa copy_extra unused_faa'.split()},recovered=sum(bool(x['missing_length_recovered'])for x in rows),events=len(errors),batch_verified=len(fo),sha_rows=len(checks),mismatch=err)
print(out);put(d/'RAW.json',out)
