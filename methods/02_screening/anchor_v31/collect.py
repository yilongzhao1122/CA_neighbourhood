from base import *
import fcntl,multiprocessing as mp
from Bio.SeqIO.FastaIO import SimpleFastaParser
lk=open(I/'collect.lock','a');fcntl.flock(lk,fcntl.LOCK_EX|fcntl.LOCK_NB);assert not(I/'COLLECTED.json').exists()
c=db(8);e=c.execute
assert (I/'iota/DONE.json').exists() and (I/'hhq/DONE.json').exists()
e(f"create view loc as select *from '{V2}/tmp/ingest/b*.parquet'")
e(f"create view a as select *from '{A3}/anchors_v3.parquet'")
e(f"create view reg as select mag_key,cache_path,full_scan_shard shard,old_scan_shard from '{A}/full_release_ORF_source_registry_v1/MAG_ORF_source_registry.parquet'where old_scope='include'")
if not (I/'domain_pool.parquet').exists():
 e(f"""create temp table raw as select shard,query_id,sig,ali_start,ali_end,hmm_lo,hmm_hi,hmm_len,seq_len,evalue,i_evalue,full_bits,dom_bits,coalesce(env_lo,ali_start)start_aa,coalesce(env_hi,ali_end)end_aa,idx,n_domains,cov,'v2_registry' origin from '{V2}/domains.parquet' where
  sig in ('PF08332','PF27546','PF10563','PF18484','PF18599','PF10070','PF00194','PF00484','PF20686') or (sig in ('COG3338','COG4875','COG4337') and evalue<=.01)
 union all select shard,query_id,accession,alignment_from::int,alignment_to::int,hmm_from::int,hmm_to::int,model_length::int,protein_length::int,NULL,NULL,full_bits::double,domain_bits::double,envelope_from::int,envelope_to::int,NULL,NULL,cov,'module' from '{V2}/module_domains.parquet'where accession='PF10216'
 union all select shard,protein_id,signature,protein_start::int,protein_end::int,model_start::int,model_end::int,model_length::int,sequence_length::int,full_evalue::double,independent_domain_evalue::double,full_bits::double,domain_bits::double,env_start::int,env_end::int,domain_index::int,domain_total::int,(model_end::int-model_start::int+1)/model_length::int,'project1248' from '{I}/iota/all_hits.parquet'""")
 e("""create table gr as select *from (values ('PF08332',22.1),('PF27546',27),('PF10563',26.3),('PF18484',29.2),('PF18599',25),('PF00194',27),('PF00484',25.7),('PF20686',21.5),('PF10070',25),('PF10216',25)) q(sig,ga)""")
 dump(c,"""select raw.*,ga,case when ga is not null then full_bits>=ga and dom_bits>=ga and cov>=.60 when starts_with(sig,'COG')then evalue<=.01 and cov>=.60 else null end passed,
 case when sig='PF08332' then 'PF08332.17'when sig='PF27546'then 'PF27546.2'when sig='PF00194'then 'PF00194.28' when sig='PF18599'then 'PF18599.8' when sig='PF10563'then 'PF10563.16'when sig='PF18484'then 'PF18484.8'when sig='PF10070'then 'PF10070.16'when sig='PF10216'then 'PF10216.16'when sig='PF00484'then 'PF00484.26'when sig='PF20686'then 'PF20686.4'else sig end as model_version from raw left join gr using(sig)""",'inputs/domain_pool.parquet')
e("create view pool as from 'inputs/domain_pool.parquet'")
dump(c,"""select sig,origin,count(*) n_domains,count(distinct query_id) loci,count(distinct query_id)filter(where passed) passed_loci,count(distinct query_id)filter(where cov>=.6) covered_loci from pool group by all order by 1""",'inputs/signal_counts.tsv')
if not(I/'selection.parquet').exists():
 e("""create temp table wanted as select distinct shard,query_id from pool where (sig in ('PF08332','PF27546','COG4875')and passed)or sig in ('COG3338','PF00194')or origin='project1248'
 union select shard,query_id from a where strict_context or hydrolase_control or extra_support or final_layer in ('complex','special')""")
 e("""create table joined as select l.* from loc l semi join wanted using(shard,query_id)""")
 print('wanted',e('select count(*)from wanted').fetchone(),e('select count(*)from joined').fetchone())
 dump(c,"""select *from joined union all select shard,query_id,mag_key,aa_sha256,contig,cds_from,cds_to,strand,partial,aa_len,ord0,n_after from a semi join wanted using(shard,query_id) anti join joined using(shard,query_id)""",'inputs/selection.parquet')
 miss=e("select count(*)from wanted anti join 'inputs/selection.parquet' using(shard,query_id)").fetchone()[0]
 assert not miss,miss
e("create table chosen as from 'inputs/selection.parquet'")
e(f"""create view tax as from '{W}/MAG_quality_taxonomy_species.parquet'""")
dump(c,"""select q.*,q.ord0>=10 and q.n_after>=10 full_window,t.representative_main70_5 r70,t.representative_sensitivity90_5 r90,t.genus,t.phylum,t.study_id,t.species_cluster,t.species_cluster_sensitivity90_5,t.quality_70_5,t.quality_90_5,t.GUNC_evaluable,t.GUNC_sensitivity_flag from chosen q left join tax t using(mag_key)""","inputs/positions.parquet")
counts=e("select count(*),count(distinct query_id),count(distinct aa_sha256)from chosen").fetchone();assert counts[0]==counts[1]
print('positions',counts,flush=True)
needed={k for k, in e('select distinct aa_sha256 from chosen').fetchall()}
def fetch(a):
 mag,src,ns=a;out=[]
 with open(src)as f:
  for i,(h,s)in enumerate(SimpleFastaParser(f),1):
   if i not in ns:continue
   k=ns[i];s=s.upper().removesuffix('*');assert sha(s)==k,(mag,i)
   out.append((k,s))
 assert len(out)==len(ns)
 return out
p=I/'selected.faa'
if not p.exists():
 out=open(p.with_suffix('.part'),'w')
 def send(k,s):
  if k in needed:
   assert sha(s)==k;out.write('>'+k+'\n'+s+'\n');needed.remove(k)
 for fn in [S/'coverage_pass_AA.faa',B/'beta/selected.faa',V2/'gamma_selected.faa',B/'gamma/more.faa',S/'broad_environment_unique.faa']:
  for k,s in fasta(fn):send(k,s)
  print(now(),fn.name,len(needed))
 if needed:
  e("create temp table rem as select unnest(?) aa_sha256",[sorted(needed)])
  r=e("""select mag_key,cache_path,query_id,aa_sha256 from chosen join reg using(mag_key,shard)semi join rem using(aa_sha256) qualify row_number()over(partition by aa_sha256 order by query_id)=1""").fetchall()
  inp=collections.defaultdict(dict)
  for m,src,q,k in r:inp[m,src][int(q.split('_')[-1])]=k
  with mp.get_context('fork').Pool(10)as pl:
   for vals in pl.imap_unordered(fetch,[(m,s,t)for (m,s),t in inp.items()],chunksize=4):
    for k,s in vals:send(k,s)
 assert not needed,len(needed)
 out.close();p.with_suffix('.part').replace(p)
put(I/'COLLECTED.json',dict(utc=now(),loci=counts[0],unique_aa=counts[2],source='admitted environmental shards exact sequence and where necessary source FAA',scope='v3 chosen anchors and special layers, all COG3338 E<=0.01, PF00194, long COG4875 and PF08332, all eight iota project profiles'))
print((I/'COLLECTED.json').read_text())
