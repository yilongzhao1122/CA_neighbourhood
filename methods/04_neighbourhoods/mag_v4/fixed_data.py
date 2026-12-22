from common import *
import gzip,math
o=Path('s6/browser');o.mkdir(exist_ok=True)
c=db(4,11);e=c.execute
e("""create table scores as
select f.pid,f.stratum,f.n_t,f.n_b,f.pos_t,f.pos_b,f.info,f.delta_pp,f.ci_lo,f.ci_hi,f.bh,f.by_q,
 s.reason,s.pool_events,s.nb,s.pool_delta_pp,s.p0_a0_k5_positive,s.p0_a0_k5_zero_background,f.n_core,f.genera_t,f.projects_t,f.p,f.log_p,f.OR_lower,f.OR_upper,f.OR_mle,f.positive_mags
 from 's5/fixed/book.parquet' f join 's3/resampling/fixed/k*.parquet's using(pid,stratum)""")
assert e('select count(*),count(distinct(pid,stratum))from scores').fetchone()==(544136,544136)
labels={k:v['label']for k,v in load('CA_context_v4/inputs/design.json')['existing_class_mapping'].items()}
em=load('CA_context_v4/inputs/design.json');idx={}
e("""create table named as from 's5/functional/titles.parquet'""")
def fmt(v):
 if v is None:return v
 if isinstance(v,float):
  if math.isinf(v):return '∞' if v>0 else '-∞'
  if math.isnan(v):return None
  return float(format(v,'.7g'))
 return v
for a,(nt,nb) in sorted({k:(n,b) for k,n,b in e("select distinct stratum,n_t,n_b from scores").fetchall()}.items()):
 dr={};reasons={};n=0;tokens=0
 e("""select f.*exclude(stratum,n_t,n_b),t.full_arrangement,u.full_arrangement as bgtitle from scores f
 left join named t on t.stratum=f.stratum and t.pid=f.pid and t.t=1
 left join named u on u.stratum=f.stratum and u.pid=f.pid and u.t=0
 where f.stratum=? order by f.pid""",[a])
 cols=[q[0] for q in c.description];assert cols[0]=='pid'
 dest=o/(a+'.jsonl.gz');tmp=dest.with_suffix('.pending')
 def key(s):
  global tokens
  if s is None:return None
  terms=s.split(' / ')
  tokens+=len(terms)
  return [dr.setdefault(t,len(dr))for t in terms]
 with gzip.GzipFile(filename=str(tmp),mode='wb',compresslevel=5,mtime=0)as f:
  while batch:=c.fetchmany(4096):
   for row in batch:
    z=list(row);assert bool(z[1])==bool(z[-2]) and bool(z[2])==bool(z[-1])
    z[-2]=key(z[-2]);z[-1]=key(z[-1]);z[9]=reasons.setdefault(z[9],len(reasons))
    f.write((json.dumps([fmt(v)for v in z],ensure_ascii=False,separators=(',',':'),allow_nan=False)+'\n').encode());n+=1
  f.write((json.dumps(list(dr),ensure_ascii=False,separators=(',',':'))+'\n').encode())
 tmp.replace(dest)
 idx[a]=dict(label=labels[a],targets=nt,backgrounds=nb,tests=n,reasons=list(reasons),tokens=tokens,distinct_tokens=len(dr),bytes=dest.stat().st_size,sha=digest(dest),cols=cols)
 print(a,n,len(dr),idx[a]['bytes'],flush=True)
assert sum(v['tests'] for v in idx.values())==544136
put(o/'INDEX.json',idx)
