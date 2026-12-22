"""Read-only lookup of a fixed pattern in the union 70/5 class tests. Output under N/s6/lookup only."""
from common import *
def run(outdir,p,k):
 assert p>0 and k in load('CA_context_v4/inputs/design.json')['existing_class_mapping']
 z=outdir/f'{p}_{k}';z.mkdir(exist_ok=True,parents=True)
 s=Path('bin/lookup.sql').read_text().replace("__CA_PATTERN_001__::BIGINT,'iota_MICAH'",f"{p}::BIGINT,'{k}'")
 c=db(2,5);e=c.execute;entries=[]
 for part in s.split('-- name: ')[1:]:
  tag,sql=part.strip().split('\n',1)
  print(now(),tag,flush=True)
  if tag=='question':e(sql);continue
  e('create or replace temp table selected as '+sql)
  if tag=='results':
   base=dicts(e('from selected'));assert len(base)==1,'No unique test in fixed primary union for this group';base=base[0]
  if tag=='counts':
   x=dicts(e('from selected'))[0]
   for col in ['pos_t','pos_b','n_t','n_b','info','delta_pp']:assert abs(x[col]-base[col])<1.e-9
  if tag=='centers':
   assert e("select count(*),count(distinct(target,center_query_id))from selected").fetchone()==(base['pos_t']+base['pos_b'],)*2
  f=z/(tag+'.tsv');dump(c,'from selected',f)
  entries.append(dict(name=tag,rows=e("select count(*)from selected").fetchone()[0],sha256=digest(f)))
 write(z/'manifest.tsv',entries)
 put(z/'QA.json',dict(utc=now(),pid=p,stratum=k,sql=H(s),queries=len(entries),matched_counts=True))
