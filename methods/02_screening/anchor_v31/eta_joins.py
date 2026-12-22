from base import *
from Bio.SeqIO.FastaIO import SimpleFastaParser
import multiprocessing as mp
c=db(8);e=c.execute
assert not (I/'eta/JOINS.json').exists()
p=A/'full_release_ORF_source_registry_v1/MAG_ORF_source_registry.parquet'
e(f"""create temp table raw as with u as (from 'inputs/eta/all_hits.parquet' union all by name from 'inputs/eta_delta/all_hits.parquet')
select x.query_id,x.aa_sha256 old_hash,x.model,model_length::int model_length,query_length::int qlen,full_e::double full_e,full_bit::double full_bits,i_e::double i_e,domain_bit::double dom_bits,hmm_from::int hmm_lo,hmm_to::int hmm_hi,ali_from::int ali_start,ali_to::int ali_end,env_from::int start_aa,env_to::int end_aa,(hmm_to::int-hmm_from::int+1)/model_length::int cov,r.full_scan_shard shard,r.cache_path,r.mag_key,old_shard from u x join '{p}' r on split_part(x.query_id,'_',1)=r.mag_key where old_scope='include'""")
assert e("select count(*)from raw").fetchone()[0]==206642+35902
e("create view pos as from 'inputs/positions.parquet'")
wanted=e("""select distinct mag_key,cache_path,r.query_id,r.old_hash,r.qlen from raw r anti join pos using(query_id) where r.end_aa-r.start_aa+1>=70 order by 1,3""").fetchall()
print('extra',len(wanted));files=collections.defaultdict(dict)
for m,f,q,h,n in wanted:files[f][int(q.split('_')[-1])]=(q,h,n)
out=I/'eta/missing';out.mkdir(exist_ok=True)
def get(a):
 k,items=a;path=out/f'{k}.faa'
 if path.exists():return
 with path.with_suffix('.part').open('w')as fp:
  for f,by in items:
   with open(f)as s:
    for i,(h,aa) in enumerate(SimpleFastaParser(s),1):
     if i not in by:continue
     aa=aa.upper().rstrip('*');q,h0,n=by[i]
     assert (not h0 or sha(aa)==h0)and len(aa)==n,(q,len(aa),n)
     fp.write(f'>{q}\n{aa}\n')
 path.with_suffix('.part').replace(path)
items=list(files.items())
with mp.get_context('fork').Pool(14)as pool:
 for k,_ in enumerate(pool.imap_unordered(get,[(j,items[j:j+100])for j in range(0,len(files),100)])):
  if k%50==0:print(now(),k)
out_seq={q:s for p in out.glob('*.faa')for q,s in fasta(p)}
assert len(out_seq)==len(wanted)
tab(I/'eta/missing.tsv',({'query_id':q,'seqhash':sha(s)}for q,s in out_seq.items()))
dump(c,f"""select r.*exclude(cache_path),coalesce(p.aa_sha256,m.seqhash,r.old_hash) aa_sha256,case when p.query_id is not null then 'main_pool' when m.query_id is not null then 'added' else 'too_short' end as join_status from raw r left join pos p using(shard,query_id) left join {tsv(I/'eta/missing.tsv')} m using(query_id)""",'inputs/eta/reconciled.parquet')
assert not e("select count(*)from 'inputs/eta/reconciled.parquet'where aa_sha256!=old_hash").fetchone()[0]
dump(c,"select model,old_shard is null new_batch,count(*) n,max(cov) mx,count(*)filter(where cov>=.6) n_cov from 'inputs/eta/reconciled.parquet' group by all",'inputs/eta/by_model.tsv')
put(I/'eta/JOINS.json',dict(utc=now(),rows=242544,extra=len(wanted)))

