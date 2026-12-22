from specials import *
import pandas as pd
from collections import defaultdict
positions=list(range(-10,0))+list(range(1,11))
def run(g):
 d=Path('functions',g);d.mkdir(exist_ok=True,parents=True)
 if (d/'DONE.json').exists():return
 raw=load(Path('calls',g,'DONE.json'));cs=[str(Path('genomes',b,'cds.parquet'))for b in raw['batches']]
 c=db(5,13);e=c.execute
 def save(s,n):return sqlcopy(e,s,d/(n+'.parquet'))
 e(f"""create table src as select a.*,b.central,b.callable,b.eligible,b.prior_ref_hit from 'calls/{g}/ledger.parquet'a join 'derived/{g}/flags.parquet'b using(oid)""")
 e(f"""create temp table mm as with b as
 (select distinct qid,model from 'screen/{g}/calls.parquet' where (starts_with(model,'K') or hmm_cov>=.6)
 union select qid,tag from 'ndh/{g}/ndh.parquet')
 select oid,rid,ord0,strand,model from src join b using(qid)where is_full=1
 union all select oid,rid,ord0,strand,concat('F',fid)from src where is_full=1 and fid in
 (__CA_FAMILY_012__,__CA_FAMILY_013__,__CA_FAMILY_014__,__CA_FAMILY_015__,__CA_FAMILY_016__,__CA_FAMILY_017__,__CA_FAMILY_018__,__CA_FAMILY_019__,__CA_FAMILY_001__,__CA_FAMILY_002__,__CA_FAMILY_003__,__CA_FAMILY_020__,65796,__CA_FAMILY_021__)
 union all select t.oid,t.rid,t.ord0,t.strand,typ from (select *,case when regexp_matches(lower(concat_ws(' ',gene,product)),'cynr|lysr|transcriptional regulator|transcriptional regulatory')then 'Reg'
 when regexp_matches(lower(concat_ws(' ',gene,product)),'sbtb|bicarbonate transporter regulatory')then 'annot_SbtB'
 when regexp_matches(lower(concat_ws(' ',gene,product)),'nxr[ab]|nitrite oxidoreductase')then 'annot_Nxr'
 when regexp_matches(lower(concat_ws(' ',gene,product)),'nar[gh]|nitrate reductase')then 'annot_Nar'
 when regexp_matches(lower(concat_ws(' ',gene,product)),'aspartyl.trna synthetase|aspartate.trna ligase')then 'annot_Asp'end typ from read_parquet({cs})where is_full=1)t where typ is not null""")
 save('select *from mm order by oid,model','markers')
 attrs=defaultdict(set);oid_of={};where=defaultdict(set)
 synonyms={'Rot':'PF00639 PF13145 PF13616','Gln':'K04751 K04752','Best':'PF01062 K08994','Shell':'PF00936 PF03319','RbcL':'K01601 PF00016 PF02788','Asp':'K01876 K09759 annot_Asp','CsoS2':'PF12288 NF050159 NF050161','Rota':'PF00639 PF13145 PF13616'}
 syn={w:k for k,line in synonyms.items() if k!='Rota' for w in line.split()}
 for u,r,j,s,tag in e('from mm').fetchall():
  attrs[u].add(tag);where[tag].add(u)
  if tag in syn:attrs[u].add(syn[tag]);where[syn[tag]].add(u)
 # Coordinates derive from one contiguous run of ord0 within each molecule.
 aa=e("""select oid,ord0,total,circ,strand,central,callable,aid from src order by oid""").fetchnumpy()
 o,j,N,ring,st,cl,call,aid=[a.tolist() for a in aa.values()]
 origin={u:j for j,u in enumerate(o)if u in attrs or cl[j]not in ('ordinary','pseudogene','unknown','uncertain')}
 def move(z,t):
  k=j[z]+t
  if 0<=k<N[z]:return z+t
  if ring[z]and N[z]>=21:return z-j[z]+k%N[z]
  return -1
 def marker(z,k):return k in attrs.get(o[z],()) if z>=0 else False
 def at(z,sign,rels):
  return [move(z,x*sign)for x in rels]
 def right(z,sign,rel,tag):
  y=move(z,rel*sign)
  return y if y>=0 and marker(y,tag.lstrip('-'))and st[y]==sign*(1-2*tag.startswith('-')) else -1
 features=[];blocks=[];loops=0
 for pid,(panel,codes,title,tt,parallel) in defs.items():
  refpos=min(tt,key=lambda x:len(where[tt[x].lstrip('-')]))
  first=tt[refpos]
  for u in where[first.lstrip('-')]:
   y=origin[u]
   if not parallel:
    for off in positions:
     z=move(y,off)
     if z>=0 and st[z]:features.append((pid,o[z],st[z],-off*st[z],u,0,1,True))
    continue
   sign=st[y]*(-1 if first.startswith('-')else 1)
   if not sign:continue
   z=move(y,-refpos*sign)
   if z<0:continue
   ids=[right(z,sign,k,v)for k,v in tt.items()]
   if min(ids)<0 or len(set(ids))!=len(ids):continue
   # Reverse-oriented projection retained separately from a native orientation match.
   features.append((pid,o[z],sign,refpos,u,0,len(ids),st[z]==sign))
   if pid in (-101,-201,-204,-701,-902):
    lo,hi=min(tt),max(tt);A=ids[0];B=ids[-1];co=[]
    for x in range(-10,11):
     if not x or x+hi-lo>10 or x<0<=x+hi-lo:continue
     w=move(A,-x*sign)
     if w<0:continue
     if st[w]==sign and w!=z:features.append((pid,o[w],sign,x,o[A],x-lo,len(ids),True))
     if cl[w] not in ('ordinary','unknown','pseudogene','uncertain','DabA','CupAB'):co.append((o[w],x,cl[w],st[w]==sign))
    ext=at(A,sign,range(-10,hi-lo+11))
    co_any=[w for w in ext if w>=0 and cl[w]not in ('ordinary','unknown','pseudogene','uncertain','DabA','CupAB') and w not in ids]
    test=all(w>=0 and cl[w] not in ('unknown','uncertain')for w in ext)
    marks='|'.join(','.join(sorted(attrs.get(o[k],()))) for k in ids)
    blocks.append((pid,aid[z],o[A],o[B],sign,o[z],cl[z],st[z]==sign,int(call[z]),test,len(set(co_any)),json.dumps(co),marks))
 # Expanded independently by CsoS2, Rubisco, shell and Cup/DAB anchors in either direction.
 rows=[];extra=set()
 for tag in ('CsoS2','PF10070','PF10216','PF02560','K00370','K02567','PF05982','K00374','F3','F4','CupS','PF00361','RbcL','Shell','K02036','K00253','PF06315'):
  extra.update(where[tag])
 for z in sorted({origin[u]for u in extra}|{x for x in origin.values()if cl[x] not in ('ordinary','pseudogene','unknown','uncertain')}):
  if not st[z]:continue
  rels=[*range(-10,11)]
  subs=at(z,st[z],rels);pp=[]
  for rel,y in zip(rels,subs):
   if y>=0 and (o[y]in attrs or cl[y]not in ('ordinary','pseudogene','unknown')):
    pp.append((rel,o[y],int(st[y]==st[z]),cl[y],sorted(attrs.get(o[y],()))))
  rows.append((o[z],aid[z],cl[z],int(call[z]),','.join(sorted(attrs.get(o[z],()))),json.dumps(pp,separators=(',',':'))))
 def table(name,rr,cols,query):
  t=pd.DataFrame(rr,columns=cols.split());c.register(name,t)
  n=save(query,name);c.unregister(name);return n
 nh=table('reads0',features,'pid oid orient rel seed_oid displacement n concordant',"""select p.pid::int pid,p.oid::int oid,p.orient::tinyint orient,p.rel::tinyint rel,p.seed_oid::int seed_oid,p.displacement::tinyint displacement,p.n::tinyint n,p.concordant::boolean concordant,s.aid,s.rid,s.central,s.callable,s.eligible,s.prior_ref_hit,s.iloc from reads0 p join src s using(oid) order by pid,oid""")
 nb=table('blocks',blocks,'pid aid first_oid last_oid orient projected central concordant callable comparable nearby_CA CA_offsets labels','select pid::int pid,aid::int aid,first_oid::int first_oid,last_oid::int last_oid,orient::int orient,projected::int projected,central::varchar central,concordant::bool concordant,callable::bool callable,comparable::bool comparable,nearby_CA::int nearby_CA,CA_offsets::varchar CA_offsets,labels::varchar labels from blocks order by pid,first_oid')
 nw=table('systems',rows,'oid aid central callable marks local_tags','select oid::int oid,aid::int aid,central::varchar central,callable::bool callable,marks::varchar marks,local_tags::varchar local_tags from systems order by oid')
 print(now(),g,nh,nb,nw,flush=True)
 put(d/'DONE.json',dict(utc=now(),g=g,n_reads=nh,blocks=nb,windows=nw,script=sha(__file__),rules=sha('bin/specials.py'),sha={k.name:sha(k)for k in d.glob('*.parquet')}))
if __name__=='__main__':run(sys.argv[1])
