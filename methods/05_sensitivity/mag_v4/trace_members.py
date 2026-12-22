from common import *
c=db(3,6);e=c.execute
d=Path('s3/trace')
for a,b,z in [('train','projection','validation'),('symmetric','symprojection','sym_validation')]:
 o=d/a
 e(f"""create or replace table cases as select l.pid,l.stratum,l.vp,w.rep,w.required from '{o}/links.parquet' l join 's3/{z}/crosswalk.parquet'w on l.vp=w.pid where l.pid in(__CA_PATTERN_001__,__CA_PATTERN_002__,__CA_PATTERN_003__,__CA_PATTERN_004__,__CA_PATTERN_005__,__CA_PATTERN_006__)""")
 e(f"""create or replace table tokens as select x.*,k.center_query_id,k.set_id,abs(x.token) fid,di.family_id from 's2/{b}/tokens.parquet'x join 's2/{b}/key.parquet' k using(wid) left join 's2/{b}/dict.parquet'di on abs(x.token)=di.fid where x.relative_ORF in (-9,-7,-6,-5,-3,-1,1,2,3)""")
 e("""create or replace table core as select cs.*,x.relative_ORF rel,x.family_id expected,x.center_query_id discovery_example,x.aa_sha256 discovery_sha,sign(x.token) orientation
 from cases cs join tokens x on cs.rep=x.wid where (required & (1<<if(x.relative_ORF<0,x.relative_ORF+10,x.relative_ORF+9)))<>0""")
 assert not e("select * from core where expected is null").fetchall()
 dump(c,"from core order by 1,2,3,6",o/'key.tsv')
 e(f"""create or replace table held as select v.*,h.wid,w.target,w.center_query_id,w.t,w.study_id,w.mag_key,w.missing,w.repeats,w.ties,w.center_leak,w.subgroup_leak from 's3/{z}/hits.parquet'h join cases v on v.vp=h.pid join 's3/{z}/windows.parquet'w on h.wid=w.wid and v.stratum=w.stratum""")
 dump(c,f"""with m as(select w.wid,w.target,w.t,v.vp,v.stratum from 's3/{z}/windows.parquet'w join cases v using(stratum) where (w.missing & v.required)=0 and not center_leak and ((repeats|ties)&v.required)=0),
 f as(select * from m qualify max(t)over(partition by target,vp,stratum)=1 and sum(1-t)over(partition by target,vp,stratum)>0)
 select h.*, (f.wid is not null) included_clean from held h left join f using(wid,vp,stratum,target,t) order by 1,2,3""",o/'held.tsv')
 dump(c,f"""select x.pid,x.stratum,x.vp,t.wid,t.center_query_id,t.set_id,x.rel,x.discovery_example,x.discovery_sha,x.expected,x.orientation,t.neighbor_locus_id,t.aa_sha256,t.family_id,t.unmapped,sign(t.token) observed_dir,
 x.expected=t.family_id and x.orientation=sign(t.token) as matches from core x join tokens t on x.rel=t.relative_ORF join 's5/fixed/positive.parquet' p on x.pid=p.pid and x.stratum=p.stratum and p.target=t.center_query_id order by 1,2,3,5,7""",o/'per_member.tsv')
a=e("""with x as (select * from read_csv('s3/trace/symmetric/per_member.tsv',delim='\t',header=true,nullstr='NA') where stratum='iota_MICAH' and pid=__CA_PATTERN_001__),
 y as (select * from read_csv('s3/trace/train/per_member.tsv',delim='\t',header=true,nullstr='NA') where stratum='iota_MICAH' and pid=__CA_PATTERN_001__)
 select x.set_id,x.rel,x.expected,y.expected,count(*),countif(x.matches),countif(y.matches) from x join y using(rel,center_query_id) group by 1,2,3,4""").fetchall()
print(a);put(d/'MEMBERS.json',dict(utc=now(),phosphate=a,meaning='Side-by-side assigned keys and actual members with distinct SHA and ambiguity indicators. Absent rows reflect no discovery bridge or outside split; do not impute zeros.'))
