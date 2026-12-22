from common import *
import multiprocessing as mp
base=Path('s2/geometry');base.mkdir(parents=True,exist_ok=True)
def part(p):
 d=base/p.name;d.mkdir(exist_ok=True)
 ok=d/'DONE.json'
 if ok.exists():return load(ok)
 c=db(2,4);e=c.execute
 e(f"create view centers as from '{p}/centers.parquet'")
 e(f"create view genes as from '{p}/genes.parquet'")
 e("create table offsets as select i from range(-10,11) a(i) where i<>0")
 e("create table g as select query_id,mag_key,contig,ord0,cds_from,cds_to,strand from genes")
 # Save normalised relation; join back to genes using query_id for coordinates, partial status, SHA, sequence.
 dump(c,"""with h as (select q.query_id center_id,z.query_id neighbor_id,o.i::tinyint genomic_offset,
  (if(q.strand='+',1,-1)*o.i)::tinyint relative_ORF,(q.strand=z.strand)::tinyint same_strand,
  (if(o.i>0,z.cds_from-q.cds_to-1,q.cds_from-z.cds_to-1))::int center_gap_bp,
  z.cds_from,z.cds_to,q.cds_from qfrom,q.cds_to qto
 from centers c join g q using(query_id) cross join offsets o join g z on z.mag_key=q.mag_key and z.contig=q.contig and z.ord0=q.ord0+o.i)
 select * exclude(cds_from,cds_to,qfrom,qto),case when genomic_offset>0 then cds_from-coalesce(lag(cds_to) over win,qto)-1 else coalesce(lead(cds_from) over win,qfrom)-cds_to-1 end as adjacent_gap_bp
 from h window win as (partition by center_id,genomic_offset>0 order by genomic_offset) order by center_id,relative_ORF""",d/'edges.parquet')
 e(f"create view links as from '{d}/edges.parquet'")
 r=e('select count(*),countif(neighbor_id=center_id),count(distinct center_id),countif(same_strand=0),countif(adjacent_gap_bp<0) from links').fetchone()
 assert (r[0],r[2])==e('select coalesce(sum(visible_left+visible_right),0),countif(visible_left+visible_right>0) from centers').fetchone() and r[1]==0
 e("create table n as select distinct neighbor_id query_id from links")
 dump(c,"""select aa_sha256,any_value(sequence) AS aa_sequence, bool_or(coalesce(set_id='discovery',false)) disc,bool_or(coalesce(set_id='holdout',false)) held
 from genes semi join n using(query_id) left join read_csv('s1/split.tsv',header=true,delim='\t') using(mag_key)
 group by 1""",d/'aa.parquet')
 count=e(f"select count(*) from '{d}/aa.parquet'").fetchone()[0]
 a=dict(part=p.name,edges=r[0],centers_with_neighbor=r[2],opposite=r[3],negative_gap=r[4],unique_aa=count,utc=now(),sha={t.name:digest(t) for t in d.glob('*.parquet')});put(ok,a);c.close();return a
if __name__=='__main__':
 pts=sorted(p.parent for p in Path('s1/data').glob('*/DONE.json'))
 tot=collections.Counter()
 with mp.get_context('fork').Pool(min(4,len(os.sched_getaffinity(0))//3)) as pool:
  for i,r in enumerate(pool.imap_unordered(part,pts),1):
   tot.update({k:r[k] for k in ['edges','centers_with_neighbor','opposite','negative_gap']})
   put('state/progress_geometry.json',dict(utc=now(),parts=i,total=tot));print(now(),i,r['part'],tot,flush=True)
 if sys.argv[1]=='full':
  assert Path('state/convert.OK').exists() and len(pts)==load('state/raw_QA.json')['parts']
  put(base/'DONE.json',dict(utc=now(),parts=len(pts),counts=tot))
