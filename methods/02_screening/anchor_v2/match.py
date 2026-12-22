from base import *
import random,multiprocessing,math,traceback
from collections import defaultdict
from Bio.SeqIO.FastaIO import SimpleFastaParser
D=B/'tmp/pairs';D.mkdir(exist_ok=True)
def work(job):
 i,group=job;f=D/f'b{i:04}.tsv';h=D/f'n{i:04}.tsv';j=D/f'b{i:04}.json'
 if j.exists():return json.load(open(j))
 cnt=collections.Counter()
 with open(str(f)+'.tmp','w') as out,open(str(h)+'.tmp','w') as nn:
  w=csv.writer(out,delimiter='\t',lineterminator='\n');w.writerow('shard mag_key query_id status feasible old_control_centers old_control_ORF10 old_control_overlap20 old_gamma_center old_any_overlap20 centers'.split())
  u=csv.writer(nn,delimiter='\t',lineterminator='\n');u.writerow('shard anchor_query window_idx center_query center_length center_edge center_strand neighbor_query relative_ORF aa_sha256 same_strand gap_bp'.split())
  for mag,sh,cache,fna,allorfs,todo,old in group:
   by=defaultdict(list);lookup={};ctlen={}
   with open(cache) as fp:
    for t,(head,s) in enumerate(SimpleFastaParser(fp),1):
     a=head.split('#');ct=a[0].strip().rsplit('_',1)[0];s=s.upper().removesuffix('*')
     g=[t,ct,int(a[1]),int(a[2]),a[3].strip(),len(s),'partial=00'in a[4],s]
     by[ct].append(g);lookup[t]=g
   allowed=[];locations=defaultdict(list)
   for ct,genes in by.items():
    genes.sort(key=lambda g:(g[2],g[3],g[0]))
    for idx,g in enumerate(genes):
     g.append(idx)
     if g[0]in allorfs:locations[ct].append((idx,g[0]))
    forbidden=set()
    for idx,t in locations[ct]:forbidden.update(range(max(0,idx-20),min(len(genes),idx+21)))
    for idx in range(10,len(genes)-10):
     if idx not in forbidden and genes[idx][6]:allowed.append(genes[idx])
   for t in allorfs:
    z=lookup[t];assert sha(z[7])==allorfs[t][0],(mag,t,'SHA')
   rematch={}
   for t in todo:
    a=lookup[t];ct=a[1];idx=a[8];n=len(by[ct]);assert 10<=idx<n-10 and a[6],(mag,t,idx,n)
    n0=n10=n20=ng=0;anyover=0
    for ot in old.get(t,[]):
     og=lookup[ot];dist=min((abs(og[8]-j)for j,nt in locations[og[1]]),default=1000)
     n0+=dist==0;n10+=dist<=10;n20+=dist<=20
     ng+=int(ot in allorfs and allorfs[ot][1]);anyover+=int(dist<=20)
    if t in old and n20==0:
     cnt['unchanged_checked']+=1;continue
    rematch[t]=(n0,n10,n20,ng,anyover)
   if not rematch:continue
   with open(fna) as fp:
    for head,s in SimpleFastaParser(fp):ctlen[head.split()[0]]=len(s)
   allowed.sort(key=lambda g:g[0])
   for g in allowed+[lookup[t]for t in rematch]:g.append(min(g[2]-1,ctlen[g[1]]-g[3]))
   q=lambda t:mag+'_'+str(t).zfill(6)
   for t,diag in rematch.items():
    g=lookup[t];li=[m for m in allowed if m[4]==g[4] and .8*g[5]<=m[5]<=1.2*g[5] and .8*g[9]<=m[9]<=1.2*g[9]]
    seed=int.from_bytes(hashlib.sha256(('20261212|MAGdb_v1.0.0:'+q(t)).encode()).digest()[:8],'big')
    ok=len(li)>=5;controls=random.Random(seed).sample(li,5)if ok else [];status=('replace' if t in old else 'new')+('_matched'if ok else '_lost')
    cnt[status]+=1;w.writerow([sh,mag,q(t),status,len(li),*diag,','.join(q(v[0])for v in controls)])
    if not ok:continue
    for no,g in enumerate([g]+controls):
     cc=by[g[1]];idx=g[8]
     for k in range(-10,11):
      if not k:continue
      v=cc[idx+k]
      u.writerow([sh,q(t),no,q(g[0]),g[5],g[9],g[4],q(v[0]),k,sha(v[7]),int(v[4]==g[4]),v[2]-g[3]-1 if k>0 else g[2]-v[3]-1])
 os.replace(str(f)+'.tmp',f);os.replace(str(h)+'.tmp',h);put(j,cnt);return dict(cnt)
if __name__=='__main__':
 c=db(5);e=c.execute
 e("create temp view a as select * from 'pair_input.parquet' where r70 or r90")
 # Include all original S1 loci and all additional complete recognized homologs in the forbidden set, independent of primary class.
 e(f"""create temp view m as select w.*,split_part(matched_anchor_locus_id,':',2) anchor_q from '{W}/matched_center_windows.parquet' w where analysis_layer='strict_CA'""")
 e("""create temp view forbidden as select * from a where v1_class is not null or (partial_ok())""".replace('partial_ok()',"""v2_extended or decision in ('multiple_families','competitor')"""))
 maginfo={m:(sh,fa,fn) for m,sh,fa,fn in e(f"select mag_key,full_scan_shard,cache_path,fna_path from '{W}/MAG_quality_taxonomy_species.parquet' where representative_main70_5 or representative_sensitivity90_5").fetchall()}
 old=defaultdict(lambda:defaultdict(list));allg=defaultdict(dict);amb=defaultdict(set);todo=defaultdict(set)
 for sh,q,m,h,g,ct,v1,ext in e("select shard,query_id,mag_key,aa_sha256,lane='gamma',contig,v1_class is not null,v2_extended from forbidden").fetchall():
  assert maginfo[m][0]==sh;allg[m][int(q.split('_')[1])]=(h,g)
  if not v1:amb[m].add(ct)
 for m,aq,oq,ct in e("select mag_key,anchor_q,center_query_id,contig from m where is_anchor=0").fetchall():
  k=int(aq.split('_')[1]);old[m][k].append(int(oq.split('_')[1]))
  if ct in amb[m]:todo[m].add(k)
 for m,q in e('select mag_key,query_id from a where v2_extended and not v1_strict and full_window').fetchall():todo[m].add(int(q.split('_')[1]))
 for m,sets in old.items():assert all(len(k)==len(set(k))==5 for k in sets.values())
 jobs=[(m,*maginfo[m],allg[m],sorted(todo[m]),dict(old.get(m,{})))for m in sorted(todo)]
 c.close()
 j=[(i,jobs[t:t+120])for i,t in enumerate(range(0,len(jobs),120))]
 put('MATCH_PLAN.json',dict(utc=now(),mags=len(jobs),items=sum(map(len,todo.values())),batches=len(j),hash=sha(repr(jobs))))
 print('mags',len(jobs),'batches',len(j),flush=True)
 tot=collections.Counter()
 with multiprocessing.get_context('fork').Pool(18) as pool:
  for i,x in enumerate(pool.imap_unordered(work,j)):
   tot.update(x)
   if i%50==0:print(now(),i,len(j),tot,flush=True)
 put('MATCH_DONE.json',dict(utc=now(),totals=tot,batches=len(j)))

