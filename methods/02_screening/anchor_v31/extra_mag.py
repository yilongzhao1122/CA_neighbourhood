from base import *
import concurrent.futures as cf,fcntl
from Bio.SeqIO.FastaIO import SimpleFastaParser
d=J/'order/whole';d.mkdir(exist_ok=True);old=O/'exploratory_36_20261214/s8_report/genome_background'
lock=open(d/'lock','a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
c=db(12);e=c.execute;e("set memory_limit='32GiB'")
e(f"""create table focus as select distinct mag_key,cache_path from 'order/flags.parquet' join '{W}/MAG_quality_taxonomy_species.parquet'using(mag_key)where CA_class='beta' and paired and resolved and is_anchor=1 and beta_order""")
e(f"create table prior as select *from {tsv(old/'complete_MAG_marker_background.tsv')}")
if not (d/'add.tsv').exists():
 seen={};records=[]
 for m,path in e("from focus anti join prior using(mag_key)order by 1").fetchall():
  with open(path)as h:
   for i,(v,s)in enumerate(SimpleFastaParser(h),1):
    p=v.split('#');ct=p[0].strip().rsplit('_',1)[0];s=s.upper().removesuffix('*');hs=sha(s);seen[hs]=s
    records.append(dict(mag_key=m,contig=ct,query_id=f'{m}_{i:06d}',aa_sha256=hs,start_bp=int(p[1]),end_bp=int(p[2])))
 (d/'add.faa').write_text(''.join(f'>{k}\n{s}\n'for k,s in seen.items()));tab(d/'add.tsv',records)
e(f"create view ad as from read_csv_auto('{d}/add.tsv',delim='\t')")
e(f"""create table known as select aa_sha256 from 'families/sequences.parquet' union select aa_sha256 from '{O}/s3_families/neighbor_unique_AA.parquet' union select aa_sha256 from '{F}/neighbor_unique_AA.parquet'""")
if not(d/'Pfam.faa').exists():
 want={v[0]for v in e("select distinct aa_sha256 from ad anti join known using(aa_sha256)").fetchall()}
 with open(d/'Pfam.faa','w')as pf,open(d/'NCBIfam.faa','w')as nf:
  for key,seq in fasta(J/'partners/carbox.faa'):
   nf.write(f'>{key}\n{seq}\n');want.discard(key)
  for key,seq in fasta(d/'add.faa'):
   if key in want:
    for f in [nf,pf]:f.write(f'>{key}\n{seq}\n')
def scan(k):
 if (d/(k+'.json')).exists():return
 cmd=['__CA_ENVIRONMENTS__/annot-test/bin/hmmsearch','--cpu','20','--cut_ga'if k=='Pfam'else '--cut_tc','--seed','42','--noali','--domtblout',d/(k+'.hits'),'-o',d/(k+'.sum'),old/'native_scans'/k/'selected_models.hmm',d/(k+'.faa')]
 subprocess.run(cmd,check=True);put(d/(k+'.json'),dict(utc=now(),command=cmd))
with cf.ThreadPoolExecutor(2)as pool:list(pool.map(scan,['Pfam','NCBIfam']))
def hits():
 for role in ['Pfam','NCBIfam']:
  for l in (d/(role+'.hits')).open():
   if not l.strip()or l.startswith('#'):continue
   a=l.split();yield dict(aa_sha256=a[0],accession=a[4].split('.')[0])
tab(d/'added.tsv',hits(),['aa_sha256','accession'])
e(f"create table other as select mag_key from {tsv(J/'partners/targets.tsv')}anti join prior using(mag_key) where iota::bool or cso::bool")
e("""create table dna as with u as (select *from ad union all by name select *from 'partners/p*/id.parquet'semi join other using(mag_key) anti join ad using(query_id))
 select mag_key,contig,query_id,aa_sha256,row_number()over(partition by mag_key,contig order by start_bp::int,end_bp::int,query_id) ord from u""")
e(f"""create view h as select aa_sha256,accession from 'families/AA_profile_hits.parquet' union all select aa_sha256,accession from '{F}/AA_profile_hits.parquet' union all select aa_sha256,accession from '{O}/s3_families/AA_profile_hits.parquet' union all select aa_sha256,accession from {tsv(d/'added.tsv')} union all select * from {tsv(J/'partners/added.tsv')} union all select aa_sha256,accession from '{old}/whole_MAG_marker_loci.parquet'""")
dump(c,f"""select *from dna join (select distinct aa_sha256,accession from h where accession in ('PF00016','PF02788','PF00101','NF050159','NF050161','NF053794'))using(aa_sha256)
union all select dna.*,accession from dna join 'families/markers/seven.parquet'using(query_id)where accession in ('PF00936','PF03319','PF12288')
union all select mag_key,contig,query_id,aa_sha256,source_ORF_rank,accession from '{old}/whole_MAG_marker_loci.parquet'""",'order/whole/loci.parquet')
e("create table g as from 'order/whole/loci.parquet'")
dump(c,"""select a.mag_key,a.query_id,a.contig,count(distinct b.query_id) shell,count(distinct z.query_id) scaffold from g a left join g b on a.mag_key=b.mag_key and a.contig=b.contig and a.query_id<>b.query_id and abs(a.ord-b.ord)<=10 and b.accession='PF00936'left join g z on a.mag_key=z.mag_key and a.contig=z.contig and z.query_id not in (a.query_id,b.query_id) and abs(z.ord-a.ord)<=10 and z.accession in ('PF12288','NF050159','NF050161','NF053794')where a.accession='PF00016' group by all""",'order/whole/around.tsv')
dump(c,f"""with targ as (select mag_key from focus union select mag_key from other union select mag_key from prior)
select mag_key,any_value(isolation_source) environment,countif(accession='PF00016') rbcL,countif(accession='PF00101')rbcS,countif(accession='PF00936')BMC,countif(accession='PF03319')vertex,countif(accession in ('NF050159','NF050161','PF12288'))CsoS2,countif(accession='NF053794')CcmM,mag_key in(select mag_key from {tsv(d/'around.tsv')}where scaffold::int>0) compatible from targ join '{W}/MAG_quality_taxonomy_species.parquet'using(mag_key) left join g using(mag_key)group by mag_key""",'order/whole/summary.tsv')
rules=json.load(open(old/'COVERAGE_AND_ENVIRONMENT_METHOD.json'))['environment_rules']
tab(d/'environment.tsv',(dict(mag_key=r['mag_key'],environment=r['environment'],**{k:bool(re.search(v,r['environment'],re.I))for k,v in rules.items()})for r in rows(d/'summary.tsv')))
put(d/'DONE.json',dict(utc=now(),added=e("select count(distinct mag_key)from ad").fetchone()[0]))

