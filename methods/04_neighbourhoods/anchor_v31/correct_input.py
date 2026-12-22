from base import *
import fcntl
win=J/'windows';N=J/'families';U=N/'verified';U.mkdir(exist_ok=True)
lk=open(U/'lock','a');fcntl.flock(lk,fcntl.LOCK_EX|fcntl.LOCK_NB)
assert not(U/'LINCLUST_DONE.json').exists()
c=db(10);e=c.execute
e("create view w as from 'windows/paired.parquet'")
if not(win/'current_raw.parquet').exists():
 dump(c,f"""select *from '{F}/neighbor_window_relations.parquet' semi join (select window_id from w where comparison='retained') using(window_id)
 union all by name select *from 'windows/*/neighbors.parquet'""","windows/current_raw.parquet")
e("create view nr as from 'windows/current_raw.parquet'")
e("create table ids as select distinct aa_sha256 from nr semi join w using(window_id)")
n=e("select count(*)from ids").fetchone()[0];assert n==3441949,n
assert not e("select count(*) from (select w.window_id from w left join nr using(window_id)group by w.window_id having count(nr.query_id)!=20 or count(distinct nr.relative_ORF)!=20)").fetchone()[0]
dump(c,"select aa_sha256 from 'families/sequences.parquet'anti join ids using(aa_sha256)where clustered","families/verified/removed.tsv")
if not(U/'sequences.parquet').exists():
 dump(c,"select aa_sha256,aa_length,sequence,i.aa_sha256 is not null as clustered from 'families/sequences.parquet' a left join ids i using(aa_sha256)semi join nr using(aa_sha256)","families/verified/sequences.parquet")
print(now(),n,flush=True)
if not (U/'neighbors.faa').exists():
 e(f"""copy(select '>'||aa_sha256||chr(10)||sequence from 'families/verified/sequences.parquet' where clustered order by aa_sha256)to '{U}/neighbors.faa.pending'(format csv, header false,quote '',delimiter '\t')""")
 (U/'neighbors.faa.pending').replace(U/'neighbors.faa')
cmd0=json.load(open(F/'LINCLUST_DONE.json'))['command'];cmd=[cmd0[0],'easy-linclust',U/'neighbors.faa',U/'cluster',J/'tmp/verified_linclust']+cmd0[5:];cmd[cmd.index('--threads')+1]=str(min(64,len(os.sched_getaffinity(0))));print(cmd)
with (U/'linclust.log').open('a')as f:subprocess.run(cmd,stdout=f,stderr=f,check=True)
assert (U/'cluster_cluster.tsv').exists()
put(U/'LINCLUST_DONE.json',dict(utc=now(),command=cmd,n=n,issue='Initial v3.1 raw union selected 60 duplicated window ids from 10 revised groups, 30 stale sequences. Discarded original cluster result. Keep marker hits by AA sha; input only from verified current mapping.'))

