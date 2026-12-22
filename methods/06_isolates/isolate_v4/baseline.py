from core import *
import math
from Bio.SeqIO.FastaIO import SimpleFastaParser
r=load(B/'s6/FINAL.json');assert r['run_id']=='CA4_20261215_1512Z' and r['release_status']=='complete'
ref={v[66:]:v[:64] for v in Path('inputs/SHA256SUMS.txt').read_text().splitlines()}
inps=sorted(Path('inputs').glob('*.tsv'))
assert len(inps)==7
for x in inps:assert sha(x)==ref['panel/'+x.name]
z=[list(read(x))for x in inps];assert list(map(len,z))==[24,99,1607,26,32,27999,2790]
paths=['bin/'+n for n in ['fixedbook.py','external.py','enumerate.cpp','reader.py']]+['s6/guide/branch_stability.tsv','s5/controls/sbtA_link.tsv','s5/historical/harmonized_summary.tsv','s2/union/patterns.parquet','s2/union/dict.parquet','s2/union/hits.parquet','s2/union/matrix.parquet','s5/fixed/book.parquet','s5/fixed/tokens.parquet']
for sub in ('class','branch'):
 for name in ['single','single_pos','fixed','cooccurrence','order','flexible','membership']:paths.append(f's3/union/primary/{sub}/{name}.parquet')
man={x['path']:x for x in read(B/'s6/audit/release_files.tsv')}
assert len(man)==10924 and sha(B/'s6/audit/release.sha256')==r['manifest']['sha256']
paths+=[x for x in man if x.startswith('s6/next/')]
for p in paths:
 assert p in man,p
 assert (B/p).stat().st_size==int(man[p]['bytes']),p
out=[]
for p in paths:
 h=sha(B/p);assert man[p]['sha256']==h,p;out.append(dict(path=p,bytes=man[p]['bytes'],sha256=h))
write('qc/v4_files.tsv',out)
print(now(),'files',len(out))
for p,j in r['archives'].items():assert sha(B/p)==j['sha256'],p
p=B/'s6/next';seq={hashlib.sha256(s.encode()).hexdigest():len(s)for n,s in SimpleFastaParser((p/'combined/unique.faa').open())}
links=list(read(p/'combined/sequence_links.tsv'));assert all(seq[x['aa_sha256']]==int(x['length']) for x in links)
ids={x['query_id']for x in links}
q=[];fc=set()
for ab,f,n in [('main','',699),('seven','seven',75)]:
 a=list(read(p/f/'external_queue.tsv'));assert len(a)==n
 for i,x in enumerate(a):
  assert {x['center_query_ids'],*x['partner_query_ids'].split(',')}<=ids,x
  q.append(dict(origin=ab,original_row=i+1,**x));fc.add(x['center_query_ids'])
assert (len(seq),len(ids),len(fc))==(1202,1254,274)
write('inputs/v4_queue.tsv',q)
a=[j for j in read(B/'s5/controls/sbtA_link.tsv')if j['scope0']=='primary_70' and j['is_anchor']=='1']
assert len(a)==26 and sum(int(x['marker_windows'])for x in a)==190
sbt=lambda z:sorted((i['new1'],i['new2'],int(i['marker_windows']),i['pid'])for i in z)
assert sbt(a)==sbt(z[3])
b=[i for i in read(B/'s5/historical/harmonized_summary.tsv') if i['source_file']=='v31_28.tsv'or (i['source_file']=='v1_36.csv' and i['old_id'][:8]in ('fedd1b1c','ae957ffe','8bbd773b','ec53a994'))]
assert len(b)==32 and all(i in b for i in z[4])
hist={};prev=[]
for m in [7,8]:
 t=load(V/f's{m}/isolates/DONE.json')
 assert (t['total_sources'],t['pooled_groups'])==((19,0)if m==7 else (12,8))
 for j in load(t['panel'])['sources']:
  k=j['source_id'];hist[k]=j
  prov=j['provenance_review'];prev.append(dict(panel=m,source=k,review=prov['reviewed_utc'],environment=prov['scope_rationale'],culture=prov['cultivation_rationale'],aliases=json.dumps(prov['isolate_aliases']),report=j['assembly_report'],gbff=';'.join(j['source_GBFF_files'])))
write('inputs/prior.tsv',prev);put('inputs/prior.json',hist)
qa=dict(run=r['run_id'],v4_hash=sha(B/'s6/audit/release.sha256'),verified_v4_files=len(out),inputs={i.name:sha(i)for i in inps},queue_rows=len(q),centers=len(fc),orfs=len(ids),seqs=len(seq),sbtA=len(a),history=len(b),prior_unique=len(hist),utc=now())
print(qa);put('qc/BASELINE.json',qa)
