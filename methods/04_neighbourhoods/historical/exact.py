from pathlib import Path as P
import os,sys,json,subprocess,hashlib,csv,datetime,collections,re,time,shutil
O=P('__CA_WORK__/model_review_parallel/anchor_v3/context');g=O/'s2_mags/targeted_taxonomy';S=O/'s1_anchors';D=O/'s4_enrichment';fast=D/'fast_20261214';C=O/'s5_controls'
def rd(p):return P(p).read_text(encoding='utf-8-sig')
def j(p):return json.loads(rd(p))
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def save(p,data):
 p=P(p);t=p.with_name(p.name+'.resume_tmp');txt=data if isinstance(data,str) else json.dumps(data,ensure_ascii=False,indent=2)+'\n'
 t.write_text(txt,encoding='utf8',newline='\n');os.replace(t,p);assert rd(p)==txt
def add(p,s):save(p,rd(p).rstrip()+'\n\n'+s.strip()+'\n')
X=O/'s4_enrichment/exploratory_20261214'
Y=O/'s4_enrichment/exact';Y.mkdir(exist_ok=True)
from fractions import Fraction
from math import comb,log10
from functools import lru_cache
from decimal import Decimal,localcontext
from collections import Counter,defaultdict
@lru_cache(maxsize=16384)
def exact_tail(groups,obs):
 # X_g counts positive windows assigned to anchor labels within genus g.
 # Count placements of t positives among n positions with a anchor positions.
 if obs==0:return Fraction(1)
 lower=upper=0;parts=[]
 for n,a,t in groups:
  assert 0<=a<=n and 0<=t<=n
  lo=max(0,t-(n-a));hi=min(t,a)
  lower+=lo;upper+=hi
  if hi>lo:parts.append((n,a,t,lo,hi))
 assert lower<=obs<=upper
 if obs==lower:return Fraction(1)
 reverse=upper-obs<=obs-lower-1
 last=(upper-obs) if reverse else (obs-lower-1)
 den=1;coeff=[1]
 for n,a,t,lo,hi in parts:
  den*=comb(n,t)
  limits=range(hi,max(lo-1,hi-last-1),-1) if reverse else range(lo,min(hi,lo+last)+1)
  vec=[comb(a,k)*comb(n-a,t-k) for k in limits]
  out=[0]*min(last+1,len(coeff)+len(vec)-1)
  if len(vec)==1:out=[x*vec[0] for x in coeff]
  elif len(vec)==2:
   for i,x in enumerate(coeff):
    out[i]+=x*vec[0]
    if i+1<len(out):out[i+1]+=x*vec[1]
  else:
   for k,y in enumerate(vec):
    for i,x in enumerate(coeff[:len(out)-k]):out[i+k]+=x*y
  coeff=out
 numerator=sum(coeff) if reverse else den-sum(coeff)
 assert 0<numerator<=den
 return Fraction(numerator,den)
def bh_probs(mass):
 total=sum(mass.values());previous=Fraction(1);rank=total;res={}
 for value in sorted(mass,reverse=True):
  previous=min(previous,value*total/rank)
  res[value]=(rank,previous)
  rank-=mass[value]
 assert not rank
 return res
def fulltext(v):
 with localcontext() as ctx:
  ctx.prec=20
  return str(Decimal(v.numerator)/Decimal(v.denominator))
import fcntl,psutil,traceback,resource,concurrent.futures
sys.path.insert(0,'__CA_REFERENCES__/CA8_PUBLIC_THRESHOLD_AUDIT_20261206/dependencies')
def one(r):
 d=Y/'strata'/r['key'];d.mkdir(parents=True,exist_ok=True)
 receipt=d/'DONE.json'
 if receipt.exists():return j(receipt)
 source=P(r['folder']);n=r['tested_families']
 assert r['null_permutations']==9999
 import _duckdb as db
 c=db.connect(config={'threads':3,'memory_limit':'9GiB'})
 try:
  c.read_parquet(r['result_file']).create_view('old')
  c.read_parquet(str(source/'events.parquet')).create_view('ev')
  c.read_csv(str(source/'base_cells.tsv'),delimiter='\t',header=True,all_varchar=True).create_view('cells')
  c.execute('''create temp table b as select cell_id,genus,cast(is_anchor as bigint) a,
  sum(n::bigint) over(partition by genus)::bigint N_all,
  sum(n::bigint*is_anchor::bigint) over(partition by genus)::bigint N_a from cells''')
  c.execute('''create temp table pats as select pattern_id,min(family_id) family_id,
  min(anchor_positive)::bigint ap,min(control_positive)::bigint cp,count(*)::bigint mult
  from old group by pattern_id''')
  no_positive,nzero=c.execute('select count(*),coalesce(sum(mult),0) from pats where ap=0').fetchone()
  m=Counter();vals=[];p1=Fraction(1)
  if nzero:m[p1]=int(nzero)
  res=c.execute("""with hits as (
  select f.pattern_id,b.genus,b.N_all,b.N_a,sum(e.successes)::bigint t,sum(b.a*e.successes)::bigint tg
  from ev e join (select * from pats where ap>0) f using(family_id) join b using(cell_id) group by all)
  select h.pattern_id,any_value(f.ap),any_value(f.cp),any_value(f.mult),sum(tg),sum(t),
  list([h.N_all,h.N_a,t]) from hits h join pats f using(pattern_id) group by 1""")
  while True:
   batch=res.fetchmany(3000)
   if not batch:break
   for pat,ap,cp,mass,seen,total,parts in batch:
    assert ap==seen and ap+cp==total
    val=exact_tail(tuple(sorted(tuple(p) for p in parts)),ap)
    m[val]+=int(mass);vals.append((pat,val))
  assert sum(m.values())==n and no_positive+len(vals)==r['GLMM_response_patterns'],(n,sum(m.values()),r['key'])
  bh=bh_probs(m)
  c.execute('create temp table pos(pattern_id varchar,ind integer)')
  if vals:
   c.execute('insert into pos select unnest(?),unnest(?)',[[x[0] for x in vals],[bh[x[1]][0] for x in vals]])
  c.execute('create temp table pr(ind integer,P_exact double,q_exact double,P_precise varchar,q_precise varchar,log10_P double,log10_q double,numerator varchar,denominator varchar,multiplicity integer,pass_q boolean)')
  lines=[(idx,float(p),float(q),fulltext(p),fulltext(q),log10(p.numerator)-log10(p.denominator),log10(q.numerator)-log10(q.denominator),str(p.numerator),str(p.denominator),m[p],q<Fraction(1,100)) for p,(idx,q) in bh.items()]
  c.execute('insert into pr select '+','.join('unnest(?)' for z in lines[0]),[list(a) for a in zip(*lines)])
  oneidx=bh.get(p1,(0,None))[0]
  c.execute('create temp table pt as select pats.pattern_id,case when pats.ap=0 then '+str(oneidx)+' else pos.ind end ind from pats left join pos using(pattern_id)')
  path=d/'exact.parquet';tmp=d/'exact.tmp';dist=d/'discrete_p.parquet'
  c.execute('COPY pr TO ? (FORMAT PARQUET, COMPRESSION ZSTD)',[str(dist)])
  c.execute("""COPY (select o.family_id,o.pattern_id,o.cohort,o.stratum_level,o.stratum_value,o.anchor_positive,o.control_positive,o.anchor_windows,o.control_windows,o.prevalence_difference,o.anchor_genera,o.anchor_phyla,o.is_known_marker,o.is_housekeeping_control,o.accepted_family_tags,o.unique_AA_members,
  o.P as MC_P,o.q as MC_q, pr.P_exact as P, pr.q_exact as q,pr.ind as p_group,pr.log10_P,pr.log10_q,pr.pass_q,
  row_number() over(order by pr.ind,o.prevalence_difference desc,o.family_id) as enrichment_rank,
  (row_number() over(order by pr.ind,o.prevalence_difference desc,o.family_id))::double/count(*) over() as enrichment_rank_fraction
  from old o join pt using(pattern_id) join pr using(ind)) TO ? (FORMAT PARQUET, COMPRESSION ZSTD)""",[str(tmp)])
  ck=c.execute("select count(*),count(*) filter(where P=0 or q=0),count(*) filter(where pass_q<>(q<0.01)) from read_parquet(?)",[str(tmp)]).fetchone()
  assert ck[0]==n
  os.replace(tmp,path)
  rec=dict(utc=now(),config=r['config'],key=r['key'],tested_families=n,patterns=len(vals)+no_positive,probability_groups=len(lines),zero_anchor_patterns=no_positive,source=r['result_file'],file=str(path),rational_tail_table=str(dist),float_underflow_rows=ck[1],float_cutoff_rounding_rows=ck[2])
  save(receipt,rec);return rec
 finally:c.close()
