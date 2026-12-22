from common import *
from Bio import Phylo
import pandas as pd,numpy as np
from post import waitstage
import sister_tests as s
host=Path('s4/hosts');dest=s.dest
def cluster(tree,threshold):
 # Each block is one maximal subtree below the Newick display root. Cut by actual maximum patristic separation.
 info={}
 for v in tree.find_clades(order='postorder'):
  assert (v.branch_length or 0)>=0
  kids=sorted([info[a][0]+(a.branch_length or 0) for a in v.clades],reverse=True)
  info[v]=(max(kids,default=0.),max([sum(kids[:2])]+[info[a][1]for a in v.clades]))
 def scan(v):
  if info[v][1]<=threshold:
   names=sorted(q.name for q in v.get_terminals());yield names[0],names,info[v][1],v.confidence;return
  for k in v.clades:yield from scan(k)
 return {q:(k,len(names),dia,sup)for k,names,dia,sup in scan(tree.root)for q in names}
def build():
 z=[]
 for marker in ['ar53','bac120']:
  tr=Phylo.read(host/(marker+'.nwk'),'newick');clusters=[cluster(tr,lim)for lim in [.05,.1]]
  for q in sorted(clusters[0]):
   rec=dict(mag_key=q,marker=marker)
   for cl,st in zip(clusters,['tight','broad']):
    k,n,dia,sup=cl[q];rec.update({st:k,st+'_n':n,st+'_diameter':dia,st+'_support':sup})
   z.append(rec)
 assert len(z)==len({r['mag_key']for r in z})==19452
 write(host/'blocks.tsv',z)
def screen():
 o=dest/'host';o.mkdir(exist_ok=True)
 e(f"""create table pop as select a.*,b.tight,b.broad from '{dest}/design.parquet'a join read_csv('s4/hosts/blocks.tsv',delim='\t',header=true)b using(mag_key)""")
 assert e("select count(*) from pop").fetchone()[0]==470488
 e(f"create table nt as select distinct sid,yy from '{dest}/keys.parquet'")
 coverage=[]
 for j, in e("select distinct contrast from 's4/sisters/main.parquet'order by 1").fetchall():
  f=o/f'c{j:04}.parquet'
  mat=e("select ix,a,tight,broad,study_id,sha_pick from pop where contrast=?",[j]).fetchall()
  idx=[s.index([(i,b,a) for i,a,t,w,p,sh in mat for b in [fun(t,w,p,sh)]]) for fun in [lambda t,w,p,sh:t,lambda t,w,p,sh:w,lambda t,w,p,sh:(w,p)if p else None,lambda t,w,p,sh:(w,p)if p and sh else None]]
  types=['tight','broad','both','dedup']
  coverage.append(dict(contrast=j,n=len(mat),**{k+'_overlap':len(z)for k,z in zip(types,idx)}))
  if f.exists():continue
  data=e(f"select sid,yy,weight from '{dest}/main.parquet'join nt using(sid) where contrast=?",[j]).fetchall()
  rows=[]
  for sid,yy,w in data:
   r=[j,sid,w]
   for b in idx:r.extend(s.blocked(b,yy))
   rows.append(r)
  fr=pd.DataFrame(rows,columns=['contrast','sid','weight']+[k+ext for k in types for ext in ['_effective','_score','_p']]);c.register('fr',fr)
  dump(c,"from fr",f);c.unregister('fr')
  print(now(),j,len(rows),flush=True)
 write(dest/'host_overlap.tsv',coverage)
 s.c=c;s.e=e
 n=s.adjust('controlled',types,f"from '{o}/c*.parquet'")
 assert n==load(dest/'DONE.json')['n']
 dump(c,f"""select a.*,k.pid,b.raw_q,b.genus_q,b.study_q,b.joint_q from '{dest}/controlled.parquet'a join '{dest}/main.parquet'b using(contrast,sid)join '{dest}/keys.parquet'k using(sid) where b.joint_q<=0.05 or a.both_q<=0.05 order by 1,2""",dest/'joint_host.tsv')
def effects():
 # A second analysis of the main matched estimates uses lineage blocks for uncertainty and leave-one-out.
 for key in ['tight','broad']:
  e(f"""create or replace table w as select k.target,k.stratum,k.mag_key,b.{key} block from 's3/union/primary/class/membership.parquet' k join read_csv('s4/hosts/blocks.tsv',header=true,delim='\t')b using(mag_key) where t=1""".replace(' block from',' as blockid from'))
  e("create or replace table den as select blockid,stratum,count(*)n from w group by 1,2")
  dump(c,f"""with agg as(select p.pid,w.stratum,w.blockid,sum(p.dp)sd from 's3/union/blocks/primary_events.parquet'p join w using(target,stratum,mag_key)group by 1,2,3),
   totals as (select stratum,count(*)G,sum(n*n) n2 from den group by 1),
   u as(select s.pid,s.stratum,any_value(s.delta_pp)delta_pp,any_value(n_t)nt,sum(sd*sd)ss,sum(sd*n)sy,min(if(n<n_t,(s.delta_pp*n_t-100*sd)/(n_t-n),null)) loo_min,max(if(n<n_t,(s.delta_pp*n_t-100*sd)/(n_t-n),null))loo_max
   from agg z join den using(blockid,stratum) join 's5/fixed/book.parquet's using(pid,stratum)group by 1,2)
   select u.*,g,if(g>1,100*sqrt(g/(g-1)*greatest(0,ss-2*delta_pp/100*sy+(delta_pp/100)^2*n2))/nt,null)block_se_pp
   from u join totals using(stratum)""",host/(key+'_effects.parquet'))
  # Leave out a block with no nonzero contribution explicitly too.
  dump(c,f"""with ord as(select *,row_number()over(partition by stratum order by n desc,blockid)as rk from den),
   affected as(select distinct p.pid,w.stratum,w.blockid from 's3/union/blocks/primary_events.parquet'p join w using(target,stratum,mag_key)),
   scoped as (select *,row_number()over(partition by pid,stratum order by rk) rn,row_number()over(partition by pid,stratum order by rk desc) rev_rn from affected join ord using(stratum,blockid) join (select distinct stratum,g from '{host}/{key}_effects.parquet')using(stratum)),
   gaps as(select pid,stratum,max(g)g1,countif(rk=rn)+1 first_rank,max(g)-countif(rk=g+1-rev_rn)last_rank from scoped group by 1,2),
   first_free as(select j.pid,j.stratum,hi.n zmax,lo.n zmin from gaps j left join ord hi on hi.stratum=j.stratum and hi.rk=j.first_rank left join ord lo on lo.stratum=j.stratum and lo.rk=j.last_rank)
   select a.*,least(loo_min,delta_pp*nt/(nt-zmin),delta_pp*nt/(nt-zmax)) min_including_unaffected, greatest(loo_max,delta_pp*nt/(nt-zmin),delta_pp*nt/(nt-zmax))max_including_unaffected,
   delta_pp-1.959964*block_se_pp lo_pp,delta_pp+1.959964*block_se_pp hi_pp
   from '{host}/{key}_effects.parquet'a left join first_free using(pid,stratum)""",host/(key+'_sensitivity.parquet'))
def main():
 waitstage('host')
 if not (host/'blocks.tsv').exists():build()
 if not (dest/'joint_host.tsv').exists():screen()
 effects()
 for k in ['tight','broad']:
  qa=e(f"select count(*),countif(min_including_unaffected>max_including_unaffected or block_se_pp<0) from '{host}/{k}_sensitivity.parquet'").fetchone()
  assert qa==(544136,0),qa
 put(host/'BLOCK_DONE.json',dict(utc=now(),design='Tree blocks defined by maximal subtrees of diameter <=0.05 or 0.10 substitutions/site in marker trees. Use Newick display root for reproducibility, not ancestral inference. Control test conditional on number of positive MAGs within each block or block and registered study, same joint family as sister tests. Final dedup contrast drops duplicate full CA SHA. The thresholds are sensitivity settings. Sparse block conditional p=1 where uninformative. Matched variance uses CR1 block score deviations across all blocks. LOO extremes include explicitly affected blocks and the exact largest and smallest unaffected blocks by the first rank gap in both directions.'))
if __name__=='__main__':
 c=db(4,13);e=c.execute;main()
