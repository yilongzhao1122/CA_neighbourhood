from core import *
import itertools,random
from itertools import combinations as comb
def link(g):
 c=db(6,16);e=c.execute
 d=Path('derived',g);d.mkdir(parents=True,exist_ok=True)
 if (d/'DONE.json').exists():return
 b=Path('calls',g)
 j=next(p for p in sorted(Path('place').glob('R*/DONE.json')) if g in load(p)['groups']);a=load(j)
 q=j.parent/'decisions.tsv';assert sha(q)==a['decisions']
 def save(s,f):return sqlcopy(e,s,d/(f+'.parquet'))
 refs={}
 for p,f,labels in [(B/'s4/references.tsv',['sha'],['tree','parent','role']),(V/'delivery/references.tsv',['domain_sha','full_sha'],['panel','parent','training_exact_models']),(V.parent/'anchor_v2/deliverables/reference_evidence.tsv',['sha256'],['panel','record','parent'])]:
  for r in read(p):
   for t in f:
    if r[t]and len(r[t])==64:refs.setdefault(r[t],set()).add(p.name+':'+':'.join(r[k]for k in labels))
 e("create table refs(aa varchar,ref_id varchar)");c.executemany('insert into refs values(?,?)',[(k,','.join(sorted(v)))for k,v in refs.items()])
 e(f"""create view ledger as select * from '{b}/ledger.parquet' join '{b}/visibility.parquet'using(oid)""")
 e(f"""create table dd as select u.*exclude(qid,accepted),u.qid::int qid,u.accepted='1' accepted,
 z.domain_sha,z.site_pos,z.votes,z.model_sites,z.strong_sites,z.self_ref,
 coalesce(x.ref_id,y.ref_id) as prior_ref,
 case when u.accepted='1'then 'recognized'
 when u.reason in ('insufficient_shared_sites','scaffold_or_other_family','LCIP_not_eligible','hydro_veto','gamma_veto') then 'rejected'
 else 'uncertain_domain'end eval
 from read_csv('{q}',all_varchar=true,delim='\t') u
 join read_csv('ca/{g}/pre.tsv',all_varchar=true,delim='\t')z using(uid,qid,aa_sha256)
 left join refs x on u.aa_sha256=x.aa left join refs y on z.domain_sha=y.aa""")
 assert e("select count(*) from dd").fetchone()[0]==sum(1 for x in read(f'ca/{g}/pre.tsv'))
 save('from dd','domains')
 e("""create temp table unique_class as with ok as (select qid,code,count(*) n_domains,string_agg(distinct subtype,','order by subtype) subtype,
 if(count(distinct tree)=1,max(tree),'multiple')tree,string_agg(distinct evidence,',' order by evidence) evidence,
 string_agg(distinct prior_ref,',') prior_ref,max(inside::double) branch_mass
 from dd where accepted group by qid,code)
 select *,count(*)over(partition by qid)n_codes from ok""")
 e("""create temp table masks as select qid,string_agg(distinct code,',' order by code)filter(where accepted)as call,
 bool_or(eval='uncertain_domain') uncertain_ca,bool_or(accepted or eval='uncertain_domain' or reason in ('hydro_veto','gamma_veto')) forbidden,
 string_agg(distinct prior_ref,',') reference_hit from dd group by 1""")
 e("""create temp table aa as select l.*,
 case when l.pseudo=1 then 'pseudogene' when l.is_full<>1 or missing or l.strand=0 then 'unknown'
 when call is not null then call when uncertain_ca then 'uncertain' else 'ordinary' end central,
 coalesce(forbidden,false) blocked,(is_full=1 and not missing and strand!=0 and complete and uncertainty=0 and pseudo=0) callable,
 reference_hit is not null prior_ref_hit
 from ledger l left join masks using(qid)""")
 e("""create temp table unsafe as select distinct a.oid from aa a join (select distinct rid,ord0 j from aa where blocked)x using(rid)
 where abs(ord0-j)<=20 or (circ and total-abs(ord0-j)<=20)""")
 e("""create temp table census0 as select a.*,u.oid is null and central='ordinary' and callable as eligible
 from aa a left join unsafe u using(oid)""")
 save('select oid,central,blocked,eligible,callable,prior_ref_hit from census0 order by oid','flags')
 save("""select a.oid,a.qid,a.aid,a.rid,a.ord0,a.strand,a.aa_len,a.edge_bp,a.circ,a.iloc,a.callable,a.complete,a.uncertainty,a.wrap,
 x.* exclude(qid) from census0 a join unique_class x using(qid) where a.is_full=1 and not a.missing and a.pseudo=0 order by oid,code""",'centers')
 e(f"""create view centers as from '{d}/centers.parquet'""")
 # Complete circular molecules have no edge. Only use the same edge class.
 e("""create temp table potential as select a.oid as target,a.aid,a.code,a.tree,a.n_codes,a.prior_ref is not null training,a.rid rid0,a.ord0 i0,
 b.oid,b.rid,b.ord0,b.circ,b.total from centers a left join (from census0 where eligible)b
 on b.aid=a.aid and b.strand=a.strand and b.circ=a.circ and 5*b.aa_len between 4*a.aa_len and 6*a.aa_len and
 (a.circ or 5*b.edge_bp between 4*a.edge_bp and 6*a.edge_bp) where a.callable""")
 e("""create temp view byquery as select target,aid,code,tree,n_codes,training,rid0,i0,
 list((oid,rid,ord0,circ,total)order by oid)filter(where oid is not null) pool from potential group by all""")
 sample=[];rows=[];names={int(x['aid']):x['accession']for x in read('census/accepted.tsv')}
 def rank(label,*v):return hashlib.sha256(('CAv4.1|'+label+'|'+'|'.join(map(str,v))).encode()).hexdigest()
 def conflicts(x,y):return x[1]==y[1]and(abs(x[2]-y[2])<=20 or (x[3]and x[4]-abs(x[2]-y[2])<=20))
 for t,aid,code,tree,nc,training,r,i,pool in e("select * from byquery order by target,code").fetchall():
  pool=pool or [];l='NCBI:'+names[aid]+':CDS'+str(t%100000).zfill(5)
  seed=int.from_bytes(hashlib.sha256(('20261212|'+l).encode()).digest()[:8],'big')
  ids=[];ret=[];best=[]
  if len(pool)>=5:
   orig=random.Random(seed).sample(pool,5);ids=[x[0]for x in orig]
   for n in range(5,0,-1):
    zz=[u for u in comb(sorted(orig),n)if not any(conflicts(x,y)for x,y in comb(u,2))]
    if zz:break
   best=min(zz,key=lambda s:rank('subset',*sorted([t]+[x[0]for x in s])));ret=sorted(x[0]for x in best)
   assert all(not conflicts(x,(t,r,i,x[3],x[4]))for x in best)
  rows.append((t,aid,code,tree,nc,training,l,rank('group',l),len(pool),ids,ret,len(ret)))
 e("""create temp table design(target int,aid int,code varchar,tree varchar,n_codes int,training boolean,locus varchar,priority varchar,feasible int,drawn int[],retained int[],m int)""")
 if rows:c.executemany('insert into design values(?,?,?,?,?,?,?,?,?,?,?,?)',rows)
 save("select *,m>0 and row_number()over(partition by aid,code order by (m>0) desc,priority)=1 as class_rep from design order by aid,code,target",'design')
 counts=e('select central,count(*),countif(callable),countif(eligible)from census0 group by 1').fetchall()
 print(now(),g,counts)
 put(d/'DONE.json',dict(utc=now(),g=g,counts=counts,designs=len(rows),placement=j,anchor_reference_sha=sha(q),script=sha(__file__),sha={p.name:sha(p)for p in d.glob('*.parquet')}))
if __name__=='__main__':link(sys.argv[1])
