from common import *
def main():
 d=Path('s5/annotation');d.mkdir(exist_ok=True)
 assert Path('s5/fixed/DONE.json').is_file() and Path('s5/members/DONE.json').is_file()
 c=db(5,15);e=c.execute
 def stage(n,q):
  f=d/(n+'.parquet')
  if not f.exists():dump(c,q,f)
  e(f"create view {n} as from '{f}'");print(now(),n,e(f"select count(*) from {n}").fetchone())
 e("create table x as select * from 's5/members/local.parquet'")
 e("create table y as select stratum,pid,by_q,bh,pos_t,repeated_classes,same_set_order from 's5/fixed/book.parquet'")
 e("create table top_examples as from read_csv('s5/fixed/examples.tsv',header=true,delim='\t')")
 stage('evidence',"""select st.pid,st.stratum,st.wid,st.target,st.mag_key,st.study_id,l.neighbor_id,l.relative_ORF,l.genomic_offset,l.fid,l.same_strand,l.partial,l.aa_sha256,
 l.center_gap_bp,l.adjacent_gap_bp,l.excluded,l.dna_gc,l.aa_len,st.mask,
 if(t.pid is not null or y.repeated_classes>=2 or st.stratum in ('HHQ','iota_LCIP','zeta'),1,if(y.by_q<=.05,2,if(y.bh<=.05,3,4))) as tier
 from 's5/fixed/positive.parquet' st join y using(pid,stratum) join 's5/fixed/tokens.parquet' z using(pid)
 join x l on st.wid=l.wid and l.relative_ORF=z.rel and l.fid=z.fid
 left join top_examples t on t.pid=st.pid and t.stratum=st.stratum""")
 expected=e("select sum(n_core*pos_t) from 's5/fixed/book.parquet'").fetchone()[0]
 assert e('select count(*) from evidence').fetchone()[0]==expected
 stage('core_stats',"""select stratum,pid,count(*) instances,count(distinct aa_sha256) aa,count(distinct fid) families,
 count(distinct wid)filter(where excluded) excluded_w,count(distinct wid)filter(where partial<>'00')partial_w,
 count(distinct wid)filter(where adjacent_gap_bp<0) overlapping_w,median(center_gap_bp)median_center_gap,min(center_gap_bp)min_center_gap,max(center_gap_bp)max_center_gap,median(adjacent_gap_bp)median_adjacent_gap from evidence group by 1,2""")
 stage('requests',"""with ranks as (select aa_sha256,min(tier) tier,count(distinct neighbor_id) n_orf,count(distinct pid) n_pattern from evidence group by 1)
 select ranks.*,a.tags,a.ko_pass,a.profiles,a.pfam_domains from ranks left join 's5/members/annot.parquet' a using(aa_sha256)""")
 dump(c,"select tier,count(*) n_sequences,sum(n_orf) orfs,count(tags) tags,count(ko_pass) ko,count(pfam_domains) pfam from requests group by 1 order by 1",d/'scope.tsv')
 e("create table wanted as select aa_sha256,tier from requests")
 # Read each raw partition once. Only full proteins of the already frozen positions enter the new evidence lookup.
 stage('sequences',"""select aa_sha256,any_value(sequence) protein,any_value(tier) tier from 's1/data/p*/genes.parquet' join wanted using(aa_sha256) group by 1""")
 n,err=e("select count(*),countif(sha256(protein)<>aa_sha256) from sequences").fetchone()
 assert err==0 and n==e('select count(*) from requests').fetchone()[0],(n,err)
 sizes={}
 for t in range(1,5):
  fn=d/f'tier{t}.faa';a=e(f"select aa_sha256,protein from sequences where tier={t} order by 1").fetchall()
  atomic(fn,''.join(f'>{i}\n{v}\n' for i,v in a))
  sizes[t]=[len(a),digest(fn)]
 put(d/'REQUEST.json',dict(utc=now(),n=n,instances=expected,tiers=sizes,order='priority for post hoc evidence only. Tier 1 exact members at displayed examples, in arrangements repeating in multiple classes, or in HHQ/zeta/LCIP groups. Tier 2 remaining BY .05, tier 3 other BH .05, tier 4 remainder. All exact member matches and conflicts retained.'))
 print(now(),sizes)
if __name__=='__main__':main()
