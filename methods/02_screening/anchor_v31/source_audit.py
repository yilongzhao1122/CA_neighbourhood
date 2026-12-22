from base import *
import math,random,fcntl,concurrent.futures as cf
from Bio.SeqIO.FastaIO import SimpleFastaParser
c=db(8);e=c.execute
step=int(sys.argv[1]);d=J/f's{step}/qa';d.mkdir(parents=True,exist_ok=True)
lock=open(d/'lock','a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
assert not(d/'SOURCE_DONE.json').exists()
seed={6:20261218,7:20261230,8:20261226}[step]
q="select *from 'results/complete_pairs.parquet'"if step!=8 else "select *from 'order/flags.parquet' where CA_class='beta' and paired and resolved"
e(f'create view m as {q}')
pop=[r[0]for r in e("select window_id from m order by 1").fetchall()]
if not (d/'fixed.tsv').exists():tab(d/'fixed.tsv',(dict(window_id=x)for x in sorted(random.Random(seed).sample(pop,max(200,math.ceil(len(pop)*.01))))))
e(f"create table s as from {tsv(d/'fixed.tsv')}")
e("create table scope as select window_id from s")
if step==7:
 e("insert into scope select distinct window_id from 's7/examples.parquet' anti join scope using(window_id)")
 if Path('s7/promoters/all.parquet').exists():
  e("""insert into scope select distinct window_id from 's7/promoters/all.parquet'anti join scope using(window_id)""")
v=collections.defaultdict(dict)
for w,off,id,hs,st,en,sd,g,sg,og,pt,tag in e("""select window_id,relative_ORF,query_id,aa_sha256,neighbor_start,neighbor_end,neighbor_strand,adjacent_gap_bp,same_strand,center_gap_bp,partial,accessions from 'results/window_neighbors.parquet'semi join scope using(window_id)""").fetchall():
 v[w][off]=(id,hs,st,en,sd,g,sg,og,str(pt),tag)
by=collections.defaultdict(list)
for rec in e(f"""select m.window_id,m.center_query_id,m.center_hash,m.contig,m.center_start,m.center_end,m.center_strand,m.mag_key,fna_path,cache_path from m join scope using(window_id) join '{W}/MAG_quality_taxonomy_species.parquet'using(mag_key)""").fetchall():by[rec[7]].append(rec)
def test(arg):
 mag,group=arg;cts={z[3]for z in group};genes=collections.defaultdict(list);chks=[]
 with open(group[0][9])as h:
  for i,(header,seq) in enumerate(SimpleFastaParser(h),1):
   a=header.split(' # ');ct=a[0].rsplit('_',1)[0]
   if ct not in cts:continue
   genes[ct].append((int(a[1]),int(a[2]),f'{mag}_{i:06d}','+'if int(a[3])==1 else '-',sha(seq.upper().removesuffix('*')),re.search(r'partial=(\d\d)',a[4]).group(1)))
 lens={t:len(s) for t,s in fasta(group[0][8])if t in cts}
 for w,k,hs,t,sta,end,sign,*_ in group:
  a=sorted(genes[t]);i=next(j for j,r in enumerate(a)if r[2]==k);u,b,id,sd,h,pt=a[i]
  center=(u,b,id,sd,h,pt)==(sta,end,k,sign,hs,'00')and b<=lens[t]
  bad=[];pat=[False,False]
  for offset in range(-10,11):
   if not offset:continue
   j=i+offset*(1 if sd=='+'else -1)
   s,z,k2,l,hh,p=a[j];gap=s-a[j-1][1]-1 if j>i else a[j+1][0]-z-1;gg=s-b-1 if j>i else u-z-1
   r=v[w][offset]
   if (k2,hh,s,z,l,gap,int(sd==l),gg,p)!=r[:9] or z>lens[t]:bad.append((offset,(k2,hh,s,z,l,gap,int(sd==l),gg,p),r[:9]))
   if offset in [1,2]:pat[offset-1]=l==sd and ('PF05982' if offset==1 else 'PF00543')in(r[9]or'')
  chks.append(dict(window_id=w,center_ok=center,neighbors_ok=not bad,diff=json.dumps(bad[:1]),sbta=pat[0],triplet=all(pat)))
 return chks
with cf.ProcessPoolExecutor(14)as pool:out=[r for part in pool.map(test,sorted(by.items()),chunksize=3)for r in part]
tab(d/'observations.tsv',out)
gaps=sum(not z['center_ok']or not z['neighbors_ok']for z in out)
if step==8:gaps+=e(f"select count(*)from {tsv(d/'observations.tsv')}join m using(window_id)where sbta::bool<>plus_sbt or triplet::bool<>beta_order").fetchone()[0]
assert len(out)==e("select count(*)from scope").fetchone()[0]
r=dict(utc=now(),population=len(pop),seed=seed,random=e("select count(*)from s").fetchone()[0],incl_supplement=len(out),differences=gaps)
print(r);put(d/'SOURCE_DONE.json',r)

