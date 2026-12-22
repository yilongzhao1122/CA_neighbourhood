from core import *
from concurrent.futures import ThreadPoolExecutor
import fcntl
lock=open('qc/.check','w');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
if not Path('qc/discordant.parquet').exists():
 c=db(10,30);e=c.execute
 e("create view f as from 'align/G*/family.parquet'")
 sqlcopy(e,"""with s as (select aa_sha256 from f group by 1 having count(distinct (tier,fid,if(tier='outside',best_fid,null)))>1)
 select qid,aa_sha256,fid,best_fid,tier,copies,bits,runner_bits,runner_fid from f semi join s using(aa_sha256) order by aa_sha256,qid""",'qc/discordant.parquet')
 print(e("select count(*),count(distinct aa_sha256),count(distinct aa_sha256)filter(where fid is not null) from 'qc/discordant.parquet'").fetchone(),flush=True)
 assert not e("select count(*)from 'qc/discordant.parquet' where fid in (__CA_FAMILY_012__,__CA_FAMILY_013__,__CA_FAMILY_014__,__CA_FAMILY_015__,__CA_FAMILY_016__,__CA_FAMILY_017__,__CA_FAMILY_018__,__CA_FAMILY_019__,__CA_FAMILY_001__,__CA_FAMILY_002__,__CA_FAMILY_003__,__CA_FAMILY_020__,65796,__CA_FAMILY_021__)").fetchone()[0]
 c.close()
def step(g):
 with open('logs/'+g+'.final.log','a')as f:
  for script,out in [('rev_correct','curated'),('facts_final','occ2')]:
   if Path(out,g,'DONE.json').exists():continue
   subprocess.run([sys.executable,'-u','bin/'+script+'.py',g],stdout=f,stderr=f,check=True)
 print(now(),g,load('curated/'+g+'/DONE.json')['delta'],flush=True)
step('G000')
with ThreadPoolExecutor(3)as x:list(x.map(step,list(load('align/plan.json'))[1:]))
out={g:load('curated/'+g+'/DONE.json')['delta']for g in load('align/plan.json')}
put('qc/FINAL_SITE_CHECK.json',dict(utc=now(),changes=out,totals=list(map(sum,zip(*out.values())))))
