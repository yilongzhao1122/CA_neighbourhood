from base import *
import gzip,multiprocessing
D=B/'tmp/ingest';D.mkdir(exist_ok=True)
src=list(rows(S/'ENVIRONMENT_INPUT_SOURCES.tsv'));assert len(set(r['source_shard'] for r in src if r['source_shard'].startswith('include.')))==len(src)==4044
signals=set(x.encode() for x in 'PF00194 PF00484 PF20686 PF20687 PF08936 PF18599 PF10070 PF10563 PF18484 PF27546 PF06426 PF12464 PF08332 PF00132 NF040597 TIGR01172 TIGR02701 PIRSF037250 PIRSF000441 COG0288 COG3338 COG0663 COG4337 COG4875 cd00710 cd00883 cd00884'.split())
# retain generic repeat and gamma RPS only in motif or S1-positive pool, never infer absence outside this scope
gam=collections.defaultdict(set)
for x in rows(P/'gamma_loci.tsv'):gam[x['shard']].add(x['query_id'].encode())
hdr='shard query_id sig ali_start ali_end hmm_lo hmm_hi hmm_len seq_len evalue i_evalue full_bits dom_bits env_lo env_hi idx n_domains'.split()
def work(job):
 i,part=job;out=D/f'd{i:03}.tsv';loc=D/f'b{i:03}.parquet';flag=D/f'ok{i:03}.json'
 if flag.exists():return json.load(open(flag))
 if not out.exists():
  with open(str(out)+'.tmp','wb') as f:
   f.write(('\t'.join(hdr)+'\n').encode())
   for x in part:
    sh=x['source_shard'];prefix=sh.encode()+b'\t'
    for folder in ['public_hmm','rps','rps_probe']:
     with gzip.open(R/'results'/folder/sh/'domains.tsv.gz','rb') as z:
      assert next(z).startswith(b'protein_id\tdatabase\tsignature')
      for l in z:
       a=l.split(b'\t',3);sig=a[2].split(b'|')[1] if b'|' in a[2] else a[2]
       if sig not in signals or (sig in (b'PF00132',b'COG0663',b'cd00710',b'NF040597') and a[0] not in gam[sh]):continue
       v=a[-1].split(b'\t')
       f.write(prefix+b'\t'.join([a[0],sig]+v[:8]+v[9:11]+v[13:17])+b'\n')
  os.replace(str(out)+'.tmp',out)
 c=db()
 if not loc.exists():
  pp=[x['broad_locus_parquet'] for x in part]
  c.read_parquet(pp).create_view('aa')
  c.read_parquet([str(Path(p).with_name('CA_context_window10_anchor.parquet')) for p in pp]).create_view('win')
  dump(c,"""select shard,query_id,a.mag_key,aa_sha256,a.contig,cast(cds_from as int) cds_from,cast(cds_to as int) cds_to,strand,partial,cast(length as int) aa_len,cast(total_left_orfs as int) ord0,cast(total_right_orfs as int) n_after from aa a left join win w on a.locus_id=w.locus_id and a.sequence_id=w.sequence_id and a.mag_key=w.mag_key""",str(loc))
 stat=c.execute(f"select count(*),count(distinct (shard,query_id)),count(ord0),count(distinct shard) from '{loc}'").fetchone();assert stat[0]==stat[1]==stat[2] and stat[3]==len(part),stat
 c.close();put(flag,stat);return stat
if __name__=='__main__':
 jobs=list(enumerate([src[i:i+50]for i in range(0,len(src),50)]))
 with multiprocessing.get_context('fork').Pool(12) as pool:
  res=[]
  for x in pool.imap_unordered(work,jobs):
   res.append(x)
   if len(res)%10==0: print(now(),len(res),len(jobs),flush=True)
 assert sum(v[0] for v in res)==15753123
 c=db(8)
 if not Path('domains.parquet').exists():
  dump(c,"""select shard,query_id,sig,ali_start::int ali_start,ali_end::int ali_end,hmm_lo::int hmm_lo,hmm_hi::int hmm_hi,hmm_len::int hmm_len,seq_len::int seq_len,evalue::double evalue,i_evalue::double i_evalue,full_bits::double full_bits,dom_bits::double dom_bits,env_lo::int env_lo,env_hi::int env_hi,idx::int idx,n_domains::int n_domains,(1+hmm_hi::int-hmm_lo::int)/hmm_len::int cov from """+tsv('tmp/ingest/d*.tsv'),'domains.parquet')
 put('INGEST.json',dict(utc=now(),shards=len(src),loci=sum(v[0] for v in res),domains=c.execute("select sig,count(*) from 'domains.parquet' group by all").fetchall()))

