from common import *
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature,SimpleLocation
from concurrent.futures import ThreadPoolExecutor
root=Path('s5/regions');root.mkdir(exist_ok=True);gbk=root/'gbk';gbk.mkdir(exist_ok=True)
focus=(__CA_PATTERN_001__,__CA_PATTERN_002__,__CA_PATTERN_003__,__CA_PATTERN_004__)
def table(c,n,q):
 f=root/(n+'.parquet')
 if not f.exists():dump(c,q,f)
 c.execute(f"create view {n} as from '{f}'")
 print(now(),n,c.execute(f'select count(*) from {n}').fetchone(),flush=True)
def prepare():
 c=db(5,15);e=c.execute
 e(f"create table focus as select * from 's5/slots/full_orfs.parquet' where pid in {focus}")
 table(c,'other',f"""with z as (select x.pid,x.centre as carrier,y.centre as comparator,y.slot_status,
 count(*) visible,countif(x.fid=y.fid and x.ori=y.ori) n_shared,countif(abs(x.rel)=1 and x.fid=y.fid and x.ori=y.ori) touching,
 countif(x.rel<0 and x.fid=y.fid and x.ori=y.ori) same_l,countif(x.rel>0 and x.fid=y.fid and x.ori=y.ori)same_r,
 string_agg(y.rel||'='||y.ca_at_position,',' order by y.rel)filter(where y.ca_at_position is not null) shifted_CA
 from focus x join focus y using(pid,rel) where x.rel<>0 and x.slot_status='CA' and y.slot_status like 'other%' and x.mag_key<>y.mag_key group by 1,2,3,4)
 select z.*,a.genus g1,b.genus g2,a.genus=b.genus same_genus,a.phylum=b.phylum same_phylum,a.study_id=b.study_id same_project,
 row_number()over(partition by pid,carrier,slot_status order by touching desc,n_shared desc,visible desc,coalesce(a.genus=b.genus,false) desc,comparator) counter_rank
 from z join '{W}/MAG_quality_taxonomy_species.parquet' a on a.mag_key=split_part(carrier,'_',1) join '{W}/MAG_quality_taxonomy_species.parquet' b on b.mag_key=split_part(comparator,'_',1)""")
 dump(c,"from other where counter_rank=1 order by pid,carrier,slot_status",root/'closest_other.tsv')
 near=[]
 for fn in sorted(Path('s4/local_cases').glob('*/nearest.tsv')):
  h=[z for z in csv.DictReader((fn.parent/'leaves.tsv').open(),delimiter='\t')]
  for r in csv.DictReader(fn.open(),delimiter='\t'):
   if r['rank']!='1':continue
   for t in h:
    if t['pid']==r['pid'] and t['leaf']==r['other'] and t['y']=='0' and t['full_window']=='True':
     near.append(dict(pid=r['pid'],positive_leaf=r['leaf'],negative_leaf=r['other'],query_id=t['query_id'],identity=r['identity']))
     break
 assert near
 write(root/'near_CA.tsv',near)
 table(c,'requested',f"""select distinct pid,query_id,role from (
 select pid,centre as query_id,slot_status as role from 's5/slots/mapped.parquet' where pid in {focus} and slot_status like 'CA%'
 union all select pid,comparator,slot_status from other where counter_rank=1
 union all select pid,query_id,'near_CA' from read_csv('{root}/near_CA.tsv',header=true,delim='\t')
 union all (select pid,query_id,'other_cases' from 's4/local_cases/positive.parquet' where pid not in {focus} and in_primary and study_id is not null qualify row_number()over(partition by pid order by query_id)<=5))""")
 table(c,'contexts',"""with z as (select distinct g.mag_key,g.query_id as anchor,g.contig,g.ord0 as center_ord,g.strand as center_strand
 from 's5/members/orf_map.parquet' g semi join requested using(query_id))
 select z.anchor,z.center_ord,z.center_strand,g.*,near.fid,if(center_strand='+',1,-1)*(g.ord0-center_ord) as rel
 from z join 's1/data/p*/genes.parquet' g on g.mag_key=z.mag_key and g.contig=z.contig and abs(g.ord0-z.center_ord)<=10
 left join 's5/members/orf_map.parquet' near on g.query_id=near.query_id""".replace('near.','ma.').replace("parquet' near on","parquet' ma on"))
 grouped=collections.defaultdict(list)
 for a in dicts(e('from contexts order by anchor,ord0')):grouped[a['anchor']].append(a)
 rows={a['mag_key']:a for a in dicts(e(f"""select z.* replace(coalesce(z.fna_path,'__CA_CATALOGUE__/'||r.fasta_path) as fna_path)
 from 's1/registry.parquet' z semi join contexts using(mag_key) join '{REG}' r using(mag_key,genome_id,sha256)
 where r.fasta_path like 'genomes/%.fna' and not contains(r.fasta_path,'..')"""))}
 assert len(grouped)==e('select count(distinct query_id) from requested').fetchone()[0]
 c.close()
 return grouped,rows
def one(a,gs,md):
 f=gbk/(a+'.gbk');audit=f.with_suffix('.json')
 if audit.exists():
  r=load(audit);assert digest(f)==r['gbk_sha'];return r
 raw=Path(md['fna_path']).read_bytes();assert len(raw)==md['nbytes'] and H(raw)==md['sha256']
 contig=gs[0]['contig'];matches=[t for t in raw.split(b'>')[1:] if t.split(b'\n',1)[0].split()[0].decode()==contig];assert len(matches)==1
 h,s=matches[0].split(b'\n',1);seq=Seq(b''.join(s.split()).upper())
 cov=re.search(rb'(?:cov(?:erage)?[=:_ ]+)(\d+\.?\d*)',h)
 lo=min(g['cds_from'] for g in gs)-1;hi=max(g['cds_to'] for g in gs)
 assert 0<=lo<hi<=len(seq)
 rec=SeqRecord(seq[lo:hi],id=a,name=a,description=contig+' '+str(lo+1)+'..'+str(hi));rec.annotations.update(molecule_type='DNA',topology='linear',data_file_division='BCT')
 mismatches=[];starts=0;other=[];m=0
 for g in gs:
  i,j=g['cds_from']-1-lo,g['cds_to']-lo
  label='CA_site' if g['query_id']==a else ('F'+str(g['fid']) if g['fid'] is not None else 'unassigned')
  if g['query_id']==a:label='center'
  assert H(g['sequence'])==g['aa_sha256']
  feature=SeqFeature(SimpleLocation(i,j,strand=1 if g['strand']=='+' else -1),type='CDS',qualifiers={'locus_tag':[g['query_id']],'gene':[label],'product':[label],'translation':[g['sequence']],'transl_table':['11']})
  prot=str(feature.extract(rec.seq).translate(table=11)).removesuffix('*')
  if prot!=g['sequence']:
   if prot[1:]==g['sequence'][1:] and g['sequence'][0]=='M':starts+=1
   else:mismatches.append(g['query_id']);other.append([prot[:16],g['sequence'][:16],len(prot),len(g['sequence'])])
  rec.features.append(feature);m+=int(g['query_id']==a)
 assert m==1
 tmp=f.with_suffix('.tmp')
 SeqIO.write([rec],tmp,'genbank');rr=SeqIO.read(tmp,'genbank');assert len(rr.features)==len(gs) and rr.seq==rec.seq
 assert all(r.qualifiers['translation'][0]==g['sequence'] for r,g in zip(rr.features,gs))
 tmp.replace(f)
 z=dict(query_id=a,mag_key=md['mag_key'],contig=contig,source_sha=md['sha256'],left_nt=lo+1,right_nt=hi,contig_length=len(seq),edge_bp=min(lo,len(seq)-hi),n_genes=len(gs),truncated=sum(g['partial']!='00' for g in gs),unknown_bases=len(seq[lo:hi])-sum(seq[lo:hi].count(b)for b in 'ACGT'),local_gc=(rec.seq.count('G')+rec.seq.count('C'))/len(rec.seq),coverage_header=cov[1].decode()if cov else 'NA',read_spans='NA',alt_starts=starts,translation_differences=len(mismatches),affected_ids=','.join(mismatches),details=str(other),gbk_sha=digest(f))
 put(audit,z);return z
if __name__=='__main__':
 grouped,rows=prepare();todo=sorted(grouped)
 def work(q):return one(q,grouped[q],rows[q.split('_')[0]])
 res=[work(todo[0])]
 with ThreadPoolExecutor(4)as t:
  for r in t.map(work,todo[1:]):
   res.append(r)
   if len(res)%30==0:print(now(),len(res),len(todo),flush=True)
 write(root/'audit.tsv',res)
 put(root/'DONE.json',dict(utc=now(),reviewed=len(res),translation_mismatch=sum(a['translation_differences']for a in res),alternatives=sum(a['alt_starts']for a in res),from_header=sum(a['coverage_header']!='NA' for a in res),read_spans='not supplied in MAG registry',nN=sum(a['unknown_bases'] for a in res),exact_source_sha=len(res)))
