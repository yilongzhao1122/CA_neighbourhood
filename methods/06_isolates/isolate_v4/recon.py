from core import *
d=Path('qc')
c=db(12,33);e=c.execute
files=[g for g in load('align/plan.json')]
assert all(Path('align',g,'DONE.json').exists()for g in files)
z=load('coverage/RAW.json');out={}
e("create view fam as from 'align/G*/family.parquet'")
def save(q,n):out[n]=sqlcopy(e,q,d/(n+'.parquet'))
checks=e("select count(*),count(distinct qid),sum(copies)from fam").fetchone();print(checks,flush=True)
assert checks[0]==checks[1]and checks[2]==z['sums']['translated']
out['homolog']=checks
save("""select aa_sha256,min(qid) rep,count(*) groups0,sum(copies)::int cds,any_value(fid) fid,any_value(tier)tier,
 count(distinct (tier,fid))n_conflict from fam group by 1""",'unique_proteins')
save("""select * from fam semi join (from 'qc/unique_proteins.parquet' where n_conflict>1) using(aa_sha256)order by aa_sha256,qid""",'aa_disagreement')
a=e("""select tier,count(*),sum(cds) from 'qc/unique_proteins.parquet' group by 1 order by tier""").fetchall()
print(a,flush=True);out['family_tiers']=a
e("create temp table dd as select uid,qid::int qid,aa_sha256,code,subtype,reason,tree,accepted,model from read_csv('place/R*/decisions.tsv',all_varchar=true,delim='\t')")
save("""with u as(select qid,aa_sha256,string_agg(distinct code,','order by code) filter(where accepted='1')cl,
string_agg(distinct tree,','order by tree) filter(where accepted='1')branch from dd group by 1,2),
z as(select aa_sha256 from u group by 1 having count(distinct (cl,branch))>1)select *from dd semi join z using(aa_sha256)order by aa_sha256""",'domain_disagreement')
out['domains']=e("select code,subtype,count(*)from dd where accepted='1'group by 1,2 order by 1").fetchall()
save("""select qid,aa_sha256 from fam semi join (select distinct aa_sha256 from dd where accepted='1')using(aa_sha256)anti join (select distinct qid from dd where accepted='1')using(qid)""",'missing_call')
save("""select *from dd where code='HHQ'or subtype like '%Cup%'""",'specials')
recs=[]
for g in files:
 r=load('screen/'+g+'/DONE.json');a=load('align/'+g+'/DONE.json')
 assert r['tasks']==98 and r['result']==sha(Path('screen',g,'calls.parquet'))
 assert all(sha(Path('align',g,x))==h for x,h in a['files'].items())
 recs.append(dict(g=g,assemblies=sum(load('genomes/'+j+'/DONE.json')['accepted']for j in a['batches']),translated=sum(j[2] for j in a['counts']),queries=r['proteins'],tasks=r['tasks'],profile_hits=r['records'],homology_raw=a['raw'],family=a['files']['family.parquet'],domains=r['result']))
write(d/'search.tsv',recs);print(out)
put(d/'reconcile.json',out|dict(utc=now()))
