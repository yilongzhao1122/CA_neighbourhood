from base import *
import multiprocessing
from Bio.SeqIO.FastaIO import SimpleFastaParser
def extract(args):
 sh,mag,cache,ord1,digest=args
 with open(cache) as f:
  ct=[]
  for j,(head,s) in enumerate(SimpleFastaParser(f),1):
   a=head.split('#');c=a[0].strip().rsplit('_',1)[0];ct.append(c)
   if j==ord1:
    seq=s.upper().removesuffix('*');assert sha(seq)==digest
    row=dict(shard=sh,query_id=mag+'_'+str(j).zfill(6),mag_key=mag,aa_sha256=digest,contig=c,cds_from=int(a[1]),cds_to=int(a[2]),strand='+' if int(a[3])==1 else '-',partial=re.search('partial=([01]{2})',a[4]).group(1),aa_len=len(seq))
 row.update(ord0=ct[:ord1-1].count(row['contig']),n_after=ct[ord1:].count(row['contig']))
 return row
if __name__=='__main__':
 c=db(4)
 args=c.execute(f"""select shard,mag_key,cache_path,split_part(query_id,'_',2)::int,aa_sha256 from 'module_domains.parquet' m join '{A}/full_release_ORF_source_registry_v1/MAG_ORF_source_registry.parquet' q on m.shard=q.full_scan_shard and q.mag_key=split_part(query_id,'_',1) where accession='PF10216'""").fetchall()
 assert len(args)==3482;c.close()
 with multiprocessing.get_context('fork').Pool(8) as pool:tab('cup_meta.tsv',pool.imap_unordered(extract,args,chunksize=10))
 print(len(args))

