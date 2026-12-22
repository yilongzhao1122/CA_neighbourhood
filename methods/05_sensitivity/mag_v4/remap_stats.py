from project import *
def stats_only():
 d=dbroot/'sym';c=db(4,6);e=c.execute
 assert (d/'members.parquet').is_file() and (d/'remap.tsv').is_file() and not (d/'DONE.json').exists()
 assert e(f"select count(*)=count(distinct aa_sha256) and count(family_id)=count(*) from '{d}/members.parquet'").fetchone()[0]
 assert not e(f"select * from '{d}/original.parquet' a anti join '{d}/members.parquet' b on a.aa_sha256=b.aa_sha256 and a.family_id=b.original_id limit 1").fetchall()
 stats=dicts(e(f"select selfrep,count(*) n,countif(family_id=original_id) agrees,countif(singleton_repair) no_hit,countif(n_hits>1) multiple,countif(n_tie>1) as n_ties from '{d}/members.parquet' group by 1"))
 assert e(f"select count(*) from '{d}/original.parquet'").fetchone()[0]==sum(r['n'] for r in stats)
 put(d/'DONE.json',dict(utc=now(),summary=stats,sha=digest(d/'members.parquet')))
stats_only()
