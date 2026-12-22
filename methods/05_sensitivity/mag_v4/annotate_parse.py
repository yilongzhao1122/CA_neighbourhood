from common import *
from post import waitstage
root=Path('s5/annotation')
def parse(group,tier):
 x=root/group;d=x/('t'+str(tier))
 stage='pfam' if group=='Pfam' else 'kofam'
 if (d/'PARSED.json').exists():return
 waitstage(stage,d/'DONE.json')
 m=load(d/'DONE.json')
 assert m['version_sha']==digest(x/'models.tsv')
 lib={q['model']:q for q in csv.DictReader((x/'models.tsv').open(),delimiter='\t')}
 def stream():
  for part in sorted(d.glob('0*.json')):
   j=load(part);f=Path(j['filename']);assert digest(f)==j['output']
   for line in f.open():
    if line.startswith('#'):continue
    r=line.split()
    if not r:continue
    aa=r[0];assert len(aa)==64
    if group=='Pfam':
     k=r[4];h=lib[k];assert r[3]==h['label'] and int(r[5])==int(h['length'])
     row=dict(aa_sha256=aa,accession=k,pfam=k.split('.')[0],domain_name=r[3],protein_length=int(r[2]),model_length=int(r[5]),full_e=float(r[6]),seq_bits=float(r[7]),domain_no=int(r[9]),domain_total=int(r[10]),i_e=float(r[12]),dom_bits=float(r[13]),hmm_from=int(r[15]),hmm_to=int(r[16]),ali_from=int(r[17]),ali_to=int(r[18]),env_from=int(r[19]),env_to=int(r[20]),accuracy=float(r[21]),threshold=h['threshold'],description=h['description'],tier=tier)
     a,b=[float(x)for x in h['threshold'].strip(';').split()]
     assert row['seq_bits']>=a-.11 and row['dom_bits']>=b-.11 and row['env_from']<=row['ali_from']<=row['ali_to']<=row['env_to']<=row['protein_length']
    else:
     k=r[2];h=lib[k];typ=h['score_type']
     val=float(r[5]) if typ=='full' else float(r[8]) if typ=='domain' else None
     cutoff=float(h['threshold'])if h['threshold'] not in ('-','','NA')else None
     row=dict(aa_sha256=aa,KO=k,threshold=cutoff,score_type=typ,score=val,E=float(r[4]),full_bits=float(r[5]),domain_bits=float(r[8]),native_pass=int(val>=cutoff) if val is not None and cutoff is not None else None,definition=h['description'],tier=tier)
    yield row
 if not (d/'records.tsv').exists():write(d/'records.tsv',stream())
 c=db(3,6);e=c.execute
 q=f"select * from read_csv('{d}/records.tsv',delim='\t',header=true,sample_size=-1,types={{'aa_sha256':'VARCHAR'}})"
 if not (d/'records.parquet').exists():dump(c,q,d/'records.parquet')
 e(f"create view z as from '{d}/records.parquet'")
 if group=='Pfam':
  dump(c,"""with a as (select *,lag(ali_to)over(partition by aa_sha256 order by ali_from,ali_to,pfam) prev_end from z)
 select aa_sha256,count(*) n_domains,count(distinct pfam) n_profiles,max(protein_length) seq_length,
 string_agg(pfam,'>' order by ali_from,ali_to,pfam) architecture,string_agg(domain_name,'>' order by ali_from,ali_to,pfam) labels,
 string_agg(pfam||'['||ali_from||'-'||ali_to||']','>' order by ali_from,ali_to,pfam) positions_aa,
 countif(ali_from<=prev_end) AS overlapping_domains,min((hmm_to-hmm_from+1)/model_length) min_hmm_cov from a group by 1""",d/'by_member.parquet')
 else:
  dump(c,"""select aa_sha256,count(*) n_ko,string_agg(KO,'|' order by KO) accepted_ko,string_agg(definition,'|' order by KO) accepted_defs from z where native_pass=1 group by 1""",d/'by_member.parquet')
 n=e(f"select count(*),count(distinct aa_sha256) from '{d}/by_member.parquet'").fetchone()
 qa=e(f"""select count(*) from (select distinct aa_sha256 from z) anti join (from '{root}/requests.parquet' where tier={tier}) using(aa_sha256)""").fetchone()[0]
 assert not qa and n[0]==n[1] and n[0]<=m['sequence_count']
 put(d/'PARSED.json',dict(utc=now(),matched=n[0],queries=m['sequence_count'],records=e("select count(*) from z").fetchone()[0],extra=qa,sha=digest(d/'records.parquet')))
 print(now(),group,tier,n,m['sequence_count'],flush=True)
if __name__=='__main__':
 for tag,t in [('Pfam',1),('KOfam',1),('Pfam',2),('Pfam',3),('Pfam',4)]:
  parse(tag,t)
