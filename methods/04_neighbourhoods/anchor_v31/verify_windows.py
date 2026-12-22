from base import *
from Bio import SeqIO
import random,math,multiprocessing as mp,fcntl
q=J/'windows/QA';q.mkdir(exist_ok=True)
lk=open(q/'lock','a');fcntl.flock(lk,fcntl.LOCK_EX|fcntl.LOCK_NB)
assert not(q/'CHECKED.json').exists()and (J/'windows/WINDOWS.json').exists()
c=db(7);e=c.execute
e("create view w as from 'windows/centers.parquet'")
e("create view a as from 'windows/anchors.parquet'")
pop=[k for k, in e("select window_id from w where comparison!='retained' order by 1").fetchall()]
p=q/'fixed.tsv'
if not p.exists():
 take=random.Random(20261215031).sample(pop,max(200,math.ceil(len(pop)/100)))
 tab(p,({'window_id':k}for k in sorted(take)))
e(f"create view pick as from {tsv(p)}")
def records(sql):
 r=e(sql);cols=[k[0]for k in r.description];return [dict(zip(cols,z))for z in r.fetchall()]
g=collections.defaultdict(list)
for v in records(f"""select w.*,r.cache_path,t.fna_path from w join pick using(window_id)join '{A}/full_release_ORF_source_registry_v1/MAG_ORF_source_registry.parquet' r using(mag_key)join '{W}/MAG_quality_taxonomy_species.parquet't using(mag_key)where r.old_scope='include'"""):g[v['mag_key']].append(v)
vic=collections.defaultdict(dict)
for w,off,k,h,u,v,d,gap in e("select window_id,relative_ORF,query_id,aa_sha256,neighbor_start,neighbor_end,neighbor_strand,adjacent_gap_bp from 'windows/current_neighbors.parquet' semi join pick using(window_id)").fetchall():vic[w][off]=[k,h,u,v,d,gap]
exclude={r for r, in e("select query_id from 'windows/finish/excluded.parquet'").fetchall()}
def test(m):
 sub=g[m];rec=sub[0];data=collections.defaultdict(list);index={}
 with open(rec['cache_path'])as h:
  for j,r in enumerate(SeqIO.parse(h,'fasta'),1):
   ct=r.id[:r.id.rfind('_')];_,i,k,s,fields=r.description.split(' # ',4);d='-'if int(s)<0 else '+'
   aa=str(r.seq).rstrip('*').upper();data[ct].append((int(i),int(k),f'{m}_{j:06d}',d,len(aa),aa,'partial=00' in fields))
 for ct,v in data.items():
  v.sort()
  for i,t in enumerate(v):index[t[2]]=ct,i
 lengths={}
 if any(r['full_window']and r['todo']=='match' for r in sub):
  with open(rec['fna_path'])as f:lengths={r.id:len(r.seq)for r in SeqIO.parse(f,'fasta')}
 checks=[]
 for r in sub:
  w=r['window_id'];k=r['center_query_id'];ct,i=index[k];seq=data[ct];u,v,_,s,L,aa,complete=seq[i]
  ok=(u,v,s,L,ct,sha(aa),complete)==(r['center_start'],r['center_end'],r['center_strand'],r['center_AA_length'],r['contig'],r['center_hash'],True)
  ordered={}
  for z in range(max(0,i-10),min(len(seq),i+11)):
   if z==i:continue
   x,y,k0,s0,_,a0,_=seq[z]
   gap=seq[z+1][0]-y-1 if z<i else x-seq[z-1][1]-1
   ordered[(z-i)*(1 if s=='+'else -1)]=[k0,sha(a0),x,y,s0,gap]
  matched=True
  if r['full_window']and r['todo']=='match':
   refct,refi=index[r['query_id']];a,b,_,d,n,*_=data[refct][refi];edge=min(a-1,lengths[refct]-b)
   feasible=[]
   for chrom,genes in data.items():
    hits=[j for j,t in enumerate(genes)if t[2]in exclude]
    for j in range(10,len(genes)-10):
     x,y,k2,d2,n2,_,good=genes[j]
     if not good or d!=d2 or not 4*n<=5*n2<=6*n:continue
     if not 4*edge<=5*min(x-1,lengths[chrom]-y)<=6*edge:continue
     if all(abs(j-z)>20 for z in hits):feasible.append(k2)
   matched=len(feasible)==r['feasible']and (len(feasible)>=5)==r['paired']
   if not r['is_anchor']:
    seed=int(hashlib.sha256(('20261212|'+r['matched_anchor_locus_id']).encode()).hexdigest()[:16],16)
    matched=matched and random.Random(seed).sample(sorted(feasible),5)[int(w[-1])-1]==k
  checks.append(dict(window_id=w,center=ok,neighbors=ordered==vic[w],match=matched,observed=len(ordered)))
 return checks
with mp.get_context('fork').Pool(18)as pool:
 out=[t for block in pool.imap_unordered(test,sorted(g))for t in block]
tab(q/'details.tsv',sorted(out,key=lambda r:r['window_id']))
bad=[v for v in out if not all(v[z]for z in ('center','neighbors','match'))]
res=dict(utc=now(),population=len(pop),sample=len(out),changed_and_new_1pct=True,unchanged=str(F/'QA.json'),mismatch=len(bad),first=bad[:2],fixed_sha=sha(p.read_text()))
print(res)
put(q/'CHECKED.json',res)
assert not bad and len(out)==sum(1 for _ in rows(p))

