from common import *
def main():
 d=Path('s5/members');d.mkdir(parents=True,exist_ok=True)
 fr=load('s2/union/FREEZE.json');assert fr['annotation_invariance']
 c=db(5,19);e=c.execute
 inputs={}
 def table(n,q):
  f=d/(n+'.parquet')
  if not f.exists():dump(c,q,f)
  e(f"create view {n} as from '{f}'")
  print(now(),n,e(f"select count(*) from {n}").fetchone(),flush=True)
 def src(tag,p,tsv=False):
  assert p.is_file()
  inputs[str(p)]=digest(p)
  orig=f"read_csv('{p}',delim='\t',header=true,all_varchar=true,quote='',nullstr='')" if tsv else f"'{p}'"
  return f"select *, '{tag}' as source_version from {orig}"
 src0=O/'exploratory_36_20261214/member_annotation_20261215'
 for n,name in [('tag_calls','AA_family_tags'),('profile_calls','AA_profile_hits')]:
  table(n,src('v1',O/('s3_families/'+name+'.parquet'))+' union all by name '+src('v3.1',V/('families/'+name+'.parquet')))
 for n,name in [('ko_calls','ko'),('ipr_calls','ipr')]:
  table(n,src('v1',src0/(name+'_full.tsv'),1)+' union all by name '+src('v3.1',V/'annotation'/(name+'_combined.tsv'),1))
 table('mgerecords',src('v3.1',V/'s6/mobile/loci.tsv',1))
 table('annot',"""
 with t as(select aa_sha256,string_agg(distinct family_tag,'|' order by family_tag) tags,bool_or(role='negative_control') house,bool_or(role like 'known%') known from tag_calls group by 1),
 p as(select aa_sha256,string_agg(distinct accession,'|' order by accession) profiles from profile_calls group by 1),
 k as(select sha aa_sha256,string_agg(distinct KO,'|' order by KO) filter(where native_threshold_pass::boolean) ko_pass,
 string_agg(distinct KO_definition,'|' order by KO_definition) filter(where native_threshold_pass::boolean) ko_def,count(distinct KO)filter(where native_threshold_pass::boolean)>1 ko_conflict,count(*) ko_records from ko_calls group by 1),
 i as(select sha aa_sha256, string_agg(library||':'||signature_accession||'['||"start"||'-'||"end"||']',';' order by "start"::int,"end"::int,library,signature_accession) architecture,
 string_agg(signature_accession,'>' order by "start"::int,"end"::int,signature_accession) filter(where lower(library)='pfam') pfam_domains
 from (select distinct sha,library,signature_accession,"start","end" from ipr_calls) group by 1)
 select * from t full join p using(aa_sha256) full join k using(aa_sha256) full join i using(aa_sha256)""")
 assert e("select count(*) from annot where length(aa_sha256)<>64 or aa_sha256 is null").fetchone()[0]==0
 e("create view members as select aa_sha256,fid from 's2/dictionary/union/members.parquet' join 's2/union/dict.parquet' using(family_id)")
 # Sparse calls are accessed only by exact sequence. Full negative/unavailable denominator retained as member index.
 table('ledger',"""select m.aa_sha256,m.fid,profiles,tags,house,known,ko_pass,ko_conflict,ko_records,pfam_domains,
 architecture is not null as has_architecture,coalesce(ko_def,tags,profiles,pfam_domains) member_label,
 case when ko_pass is not null then 'KO_threshold' when tags is not null then 'curated_marker' when profiles is not null then 'profile' when pfam_domains is not null then 'domain' else 'unassigned' end as evidence from members m left join annot a using(aa_sha256)""")
 table('families',"""with f as (select fid,count(*) n_member,count(member_label)n_assigned,countif(known) n_known,countif(house)n_house,
 countif(has_architecture)n_arch,countif(ko_conflict)n_multi_ko,count(ko_pass)n_ko,count(distinct member_label)labels,count(distinct pfam_domains)archs,count(distinct profiles)profile_sets,min(member_label) only_label
 from ledger group by 1) select f.* exclude(only_label),family_id,if(labels=1 and n_assigned=n_member,only_label,null) as unanimous,
 case when n_assigned=0 then 'no_retrieved_annotation' when labels>1 then 'mixed_labels' when n_member>n_assigned then 'incomplete' else 'all_agree' end as evidence from f join 's2/union/dict.parquet' using(fid)""")
 stats=dicts(e("""select evidence,count(*) families,sum(n_member) n,sum(n_assigned) n_assigned,sum(n_arch) n_arch,sum(n_ko)n_ko,sum(n_multi_ko)n_multi,sum(n_known)n_known,sum(n_house)n_house from families group by 1 order by 1"""))
 assert sum(r['n'] for r in stats)==18359750 and sum(r['families'] for r in stats)==6187149
 write(d/'coverage.tsv',stats)
 table('orf_map',"""select query_id,mag_key,contig,ord0,cds_from,cds_to,strand,partial,aa_len,excluded,dna_gc,g.aa_sha256,fid from 's1/data/p*/genes.parquet' g left join ledger using(aa_sha256)""")
 table('local',"""select w.wid,w.center_query_id,x.* exclude(center_id),m.* exclude(query_id) from 's2/union/key.parquet' w join 's2/geometry/p*/edges.parquet' x on x.center_id=w.center_query_id join orf_map m on m.query_id=x.neighbor_id""")
 ck=e("""select count(*),count(fid),count(distinct (wid,relative_ORF)),countif(if(same_strand=1,fid,-fid)<>token) from local full join 's2/union/tokens.parquet' using(wid,relative_ORF)""").fetchone()
 assert ck[0]==ck[1]==ck[2] and not ck[3],ck
 put(d/'DONE.json',dict(utc=now(),frozen=fr['completed'],input_sha=inputs,results=stats,local_check=ck,annotation='Only exact sequence SHA and original evidence. Separate sequence and locus keys. No negative inference from missing annotation.',code=digest('bin/annotate.py')))
 print(now(),stats,ck)
if __name__=='__main__':main()
