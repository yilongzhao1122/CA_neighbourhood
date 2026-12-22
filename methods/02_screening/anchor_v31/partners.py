from base import *
import multiprocessing as mp,concurrent.futures as cf,fcntl,resource
from Bio.SeqIO.FastaIO import SimpleFastaParser
from pathlib import Path
d=J/'partners';d.mkdir(exist_ok=True)
lk=open(d/'lock','a');fcntl.flock(lk,fcntl.LOCK_EX|fcntl.LOCK_NB)
assert not(d/'DONE.json').exists()
c=db(8);e=c.execute
reg=A/'full_release_ORF_source_registry_v1/MAG_ORF_source_registry.parquet'
dump(c,f"""with g as (select mag_key,bool_or(CA_class='CupAB')as cup,bool_or(CA_class='DabA'and paired and resolved)as dab,bool_or(CA_class in ('iota_LCIP','iota_MICAH')and paired and resolved)as iota,bool_or(CsoSCA_control_stratum=1 and paired and resolved)as cso from 'windows/anchors.parquet' group by 1)
select g.*,cache_path from g join '{reg}'using(mag_key)where old_scope='include'and (cup or dab or iota or cso)order by mag_key""",'partners/targets.tsv')
meta=list(rows(d/'targets.tsv'));assert len(meta)==5177
def batch(j):
 sub=d/f'p{j:05d}';sub.mkdir(exist_ok=True)
 if (sub/'DONE.json').exists():return
 vals={}
 with open(sub/'id.tsv','w')as r:
  r.write('mag_key\tquery_id\tcontig\tstart_bp\tend_bp\tstrand\taa_sha256\n')
  for m in meta[j:j+50]:
   mag=m['mag_key'];n=0
   with open(m['cache_path'])as f:
    for i,(h,s)in enumerate(SimpleFastaParser(f),1):
     n+=1;k=f'{mag}_{i:06d}';a=h.split('#');ct=a[0].strip().rsplit('_',1)[0];s=s.upper().removesuffix('*');hs=sha(s);st='+' if int(a[3])==1 else '-'
     r.write(f'{mag}\t{k}\t{ct}\t{int(a[1])}\t{int(a[2])}\t{st}\t{hs}\n')
     vals[hs]=s
   assert n>0
 c1=db(1)
 dump(c1,f"select *from {tsv(sub/'id.tsv')}",str(sub/'id.parquet'))
 c1.execute("create table seq(aa_sha256 varchar,seq varchar)")
 c1.execute("insert into seq select unnest(?),unnest(?)",[list(vals),list(vals.values())])
 dump(c1,"from seq",str(sub/'aa.parquet'));c1.close()
 put(sub/'DONE.json',dict(batch=j,n=len(vals),utc=now()))
with mp.get_context('fork').Pool(16)as pl:
 for k,_ in enumerate(pl.imap_unordered(batch,range(0,len(meta),50))):
  if not k%20:print(now(),k)
e("create view alle as from 'partners/p*/id.parquet'")
e(f"create view mag as from {tsv(d/'targets.tsv')}")
e("create view seqs as from 'partners/p*/aa.parquet'")
e(f"""create table known as select aa_sha256 from 'families/sequences.parquet' union select aa_sha256 from '{O}/s3_families/neighbor_unique_AA.parquet' union select aa_sha256 from '{F}/neighbor_unique_AA.parquet'""")
e(f"create view prev as from '{O}/exploratory_36_20261214/s8_report/genome_background/whole_MAG_marker_loci.parquet'")
src=json.load(open(O/'exploratory_36_20261214/s8_report/genome_background/INPUT_SUMMARY.json'))
past=[r['mag_key']for a in src['parts']for r in a['MAG_counts']]
e("create temp table prior as select unnest(?)mag_key",[past])
e("""create table need as select aa_sha256,bool_or(cup::bool) as cup,bool_or(cup::bool or dab::bool) as antiporter,bool_or((iota::bool or cso::bool)and prior.mag_key is null) carbox from alle join mag using(mag_key)left join prior using(mag_key)group by 1""")
defs={'antiporter':['PF00361'],'carbox':['PF00016','PF02788','PF00101']}
print(now(),'loaded',e('select count(*),countif(cup),countif(antiporter),countif(carbox)from need').fetchone())
for role in ('cup','antiporter','carbox'):
 path=d/(role+'.faa')
 if path.exists():continue
 e(f"create or replace temp table emit as select aa_sha256 from need {'anti join known using(aa_sha256)'if role!='cup'else ''} where {role}")
 # Partition by hash to keep full AA join bounded.
 with open(path.with_suffix('.part'),'w') as f:
  seen=set()
  for sub in sorted(d.glob('p*/aa.parquet')):
   for h,s in e(f"select aa_sha256,seq from '{sub}'semi join emit using(aa_sha256)").fetchall():
    if h not in seen:f.write(f'>{h}\n{s}\n');seen.add(h)
  assert len(seen)==e('select count(*) from emit').fetchone()[0]
 print(now(),role,len(seen));del seen;path.with_suffix('.part').replace(path)
def native(name,cmd):
 if (d/(name+'.json')).exists():return
 with (d/(name+'.log')).open('a')as h:subprocess.run(cmd,stdout=h,stderr=h,check=True)
 put(d/(name+'.json'),dict(utc=now(),command=cmd))
bin=Path('__CA_ENVIRONMENTS__/annot-test/bin')
def search(role):
 bank=(O/'tools/known_marker_profiles/pfam_GA_not_previously_scanned.hmm').read_text()
 chunks=[s.strip()+'\n//\n'for s in bank.split('\n//')if any(k+'.'in s for k in defs[role])]
 assert len(chunks)==len(defs[role])
 (d/(role+'.hmm')).write_text(''.join(chunks))
 native(role,[bin/'hmmsearch','--cpu','12','--cut_ga','--seed','42','--noali','--domtblout',d/(role+'.hits'),'-o',d/(role+'.summary'),d/(role+'.hmm'),d/(role+'.faa')])
def cup():
 targets={'sll1732':'F3','sll1733':'D3','sll0026':'F4','sll0027':'D4','slr0331':'D1','slr1291':'D2','slr0844':'F1','sll1735':'CupS'}
 refs={k:next(fasta(J/'public_refs'/(s+'.txt')))[1]for s,k in targets.items()}
 refset={r['Entry']:r['Sequence']for r in rows(J/'public_refs/ndhref.txt')}
 assert all(s in refset.values()for k,s in refs.items()if k!='CupS')
 assert refs['CupS']==next(r['Sequence']for r in rows(J/'public_refs/cup.tsv')if r['Entry']=='P73392')
 for k,s in refset.items():
  if s not in refs.values():refs[k]=s
 (d/'syn.faa').write_text(''.join(f'>{k}\n{s}\n'for k,s in refs.items()))
 put(d/'design.json',dict(loci=targets,method='one strain partner similarity proxy only, never Cup subtype. DIAMOND >=35% identity >=70% reference coverage E<=1e-8 and 1.10x nearest other; record ambiguous, no formal orthology. No CupS activity call.',scope='all Cup MAGs, matched registered DabA and iota/Cso representatives'))
 native('cupdb',[bin/'diamond','makedb','--in',d/'cup.faa','-d',d/'cupDB','--threads','18'])
 native('homology',[bin/'diamond','blastp','-d',d/'cupDB','--query',d/'syn.faa','--out',d/'cup.tsv','--threads','18','--sensitive','--evalue','1e-8','--max-target-seqs','0','--outfmt','6','qseqid','sseqid','pident','length','qlen','slen','qstart','qend','sstart','send','evalue','bitscore'])
with cf.ThreadPoolExecutor(3) as pool:
 jobs=[pool.submit(search,v)for v in defs]+[pool.submit(cup)]
 for v in jobs:v.result()
def hits():
 for role in defs:
  for l in (d/(role+'.hits')).open():
   if not l.strip()or l.startswith('#'):continue
   a=l.split();yield dict(aa_sha256=a[0],accession=a[4].split('.')[0])
tab(d/'added.tsv',hits())
e(f"""create view h as select aa_sha256,accession from 'families/AA_profile_hits.parquet' union all select aa_sha256,accession from '{F}/AA_profile_hits.parquet' union all select aa_sha256,accession from '{O}/s3_families/AA_profile_hits.parquet' union all select aa_sha256,accession from {tsv(d/'added.tsv')} union all select aa_sha256,accession from prev""")
e("""create table best as with hits as(select column00 as ref,column01 as aa_sha256,column02 as ident,(column07-column06+1)/column04 as cov,column11 as bits from read_csv('partners/cup.tsv',delim='\t',header=false)where column02>=35 and (column07-column06+1)/column04>=.7)select *,lead(bits,1,0)over(partition by aa_sha256 order by bits desc,ref) as other from hits qualify row_number()over(partition by aa_sha256 order by bits desc,ref)=1""")
dump(c,"""select *from alle join (select distinct aa_sha256,accession from h where accession in ('PF00361','PF00016','PF02788','PF00101'))using(aa_sha256)
 union all by name select m.mag_key,m.query_id,m.contig,m.start_bp,m.end_bp,m.strand,m.aa_sha256,case when bits>=1.1*other then ref else 'ndh_ambiguous'end as accession,ident,cov,bits,other from alle m join best using(aa_sha256)
 union all by name select split_part(query_id,'_',1)mag_key,query_id,aa_sha256,accession from 'families/markers/seven.parquet'where accession in ('PF00936','PF03319','PF12288')and split_part(query_id,'_',1)in (select mag_key from mag)""",'partners/mag_markers.parquet')
put(d/'DONE.json',dict(utc=now(),mag=len(meta),loci=e('select count(*)from alle').fetchone()[0],summary=e("select accession,count(*),count(distinct mag_key) from 'partners/mag_markers.parquet'group by 1").fetchall()))

