from base import *
import fcntl
N=J/'families';N.mkdir(exist_ok=True);win=J/'windows'
assert all((win/d/'DONE.json').exists()for d in ['pre','finish'])
lk=open(N/'lock','a');fcntl.flock(lk,fcntl.LOCK_EX|fcntl.LOCK_NB)
assert not(N/'LINCLUST_DONE.json').exists()
c=db(10);e=c.execute
e("create view z as from 'windows/finish/inputs.parquet'")
e("create table fresh as from 'windows/*/centers.parquet'")
e("create view mq as from 'windows/*/match.parquet'")
e(f"""create table wid as select window_id from 'history/retained.parquet' h semi join (select locus_id from z where todo='reuse')z on h.matched_anchor_locus_id=z.locus_id union all select f.window_id from fresh f join mq m on split_part(matched_anchor_locus_id,':',2)=anchor_query where matched='1'""")
assert e("select count(*)=count(distinct window_id)and count(*)%6=0 from wid").fetchone()[0]
e(f"""create view raw as select *from '{F}/neighbor_window_relations.parquet'semi join wid using(window_id) union all by name select *from 'windows/*/neighbors.parquet'""")
if not (win/'raw.parquet').exists():dump(c,"from raw",'windows/raw.parquet')
e("create table want as select aa_sha256,bool_or(w.window_id is not null)clustered from 'windows/raw.parquet' r left join wid w using(window_id) group by 1")
e(f"""create view orig as select aa_sha256,aa_length,sequence from '{F}/neighbor_unique_AA.parquet'""")
if not (N/'sequences.parquet').exists():
 dump(c,"""with plus as (select aa_sha256,first(aa_length::int)aa_length,first(sequence) as sequence from 'windows/*/aa.parquet'group by 1),
 allseq as (select *from orig union all select *from plus anti join orig using(aa_sha256))
 select *from allseq join want using(aa_sha256)""",'families/sequences.parquet')
e("create view aa as from 'families/sequences.parquet'")
n,ns,cs,err=e('select count(*),count(distinct aa_sha256),countif(clustered),countif(sha256(sequence)!=aa_sha256 or length(sequence)!=aa_length)from aa').fetchone()
assert n==ns==e('select count(*)from want').fetchone()[0] and not err,(n,ns,err)
e(f"""create view missing as select *from aa anti join orig using(aa_sha256)anti join '{O}/s3_families/neighbor_unique_AA.parquet' using(aa_sha256)""")
for k,src in [('neighbors','from aa where clustered'),('unseen','from missing')]:
 path=N/(k+'.faa')
 if not path.exists():
  e(f"""copy(select '>'||aa_sha256||chr(10)||sequence {src} order by aa_sha256)to '{path}.pending'(format csv, header false,quote '',delimiter '\t')""")
  os.replace(str(path)+'.pending',path)
data=dict(utc=now(),n=n,clustered=cs,new_to_both=e('select count(*)from missing').fetchone()[0],sharedWithV3=e('select count(*)from aa semi join orig using(aa_sha256)').fetchone()[0],matched_windows=e('select count(*)from wid').fetchone()[0],note='No validated out-of-sample assignment for prior easy-linclust default. Unified membership for complete paired sets only. Reuse exact marker labels from both versions. Short/unmatched descriptive, crosswalk by SHA.')
print(data);put(N/'READY.json',data)
cmd0=json.load(open(F/'LINCLUST_DONE.json'))['command'];cmd=[cmd0[0],'easy-linclust',N/'neighbors.faa',N/'cluster',J/'tmp/linclust']+cmd0[5:];cmd[cmd.index('--threads')+1]=str(min(60,len(os.sched_getaffinity(0))));print(cmd)
with (N/'linclust.log').open('a')as f:subprocess.run(cmd,stdout=f,stderr=f,check=True)
assert (N/'cluster_cluster.tsv').exists();put(N/'LINCLUST_DONE.json',dict(utc=now(),command=cmd))

