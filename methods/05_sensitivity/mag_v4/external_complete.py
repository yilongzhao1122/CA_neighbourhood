from domain import *
import numpy as np,shutil
z=Path('s6/next');prev=z/'before_counter';prev.mkdir(exist_ok=True)
for n in ['external_queue.tsv','summary.tsv','DONE.json']:
 if not (prev/n).exists():shutil.copyfile(z/n,prev/n)
meta=load(prev/'DONE.json')
assert digest(prev/'external_queue.tsv')==meta['sha']['external_queue.tsv']
rows=tsv(prev/'external_queue.tsv')
c=db(2,4);e=c.execute
found=[]
for p,g in [('__CA_PATTERN_005__','CsoSCA'),('__CA_PATTERN_006__','beta')]:
 path=Path('s4')/g;aln=fa(path/'core50.afa')
 for q in sorted((path/'place_core50').glob('q*/msa.afa')):aln.update(fa(q))
 names=sorted(aln);ix={k:i for i,k in enumerate(names)}
 m=np.array([list(aln[k])for k in names],dtype='S1');ok=(m!=b'-')&(m!=b'X')&(m!=b'?')
 sizes=ok.sum(1)
 data=dicts(e(f"""select s.query_id,s.mag_key,s.y,s.full_window,d.leaf,s.study_id,s.genus from 's4/domain_map.parquet'd join 's4/atlas/case_states.parquet's using(query_id,tree)where s.tree='{g}'and pid={p}"""))
 leaf={r['query_id']:r['leaf'] for r in data}
 eligible=[r for r in data if r['y']==0 and r['full_window'] and r['leaf']in ix]
 for v in rows:
  if v['module_id']!=p or v['near_counterexamples']!='NA':continue
  t=v['center_query_ids'];i=ix[leaf[t]]
  union=ok&ok[i];count=union.sum(1);ident=((m==m[i])&union).sum(1)/np.maximum(1,count)
  matches=[(-ident[ix[r['leaf']]],-count[ix[r['leaf']]],r['query_id'],r)for r in eligible if r['mag_key']!=v['mag_key']and count[ix[r['leaf']]]>=.6*max(sizes[ix[r['leaf']]],sizes[i])]
  if matches:
   frac,length,counter,h=min(matches)
   v['near_counterexamples']=counter;v['nearest_method']='同源区 50% 覆盖列内双侧可比残基至少 60%，另一 MAG 完整窗口阴性，取共同残基一致率最高者'
   found.append(dict(module_id=p,query=t,tree=g,leaf=leaf[t],negative=counter,negative_leaf=h['leaf'],identity=-frac,n_aligned=-length,genus=h['genus'],project=h['study_id']))
write(z/'controls_nearest.tsv',found)
write(z/'external_queue.tsv',rows)
dump(c,"""select module_id,center_class,count(*) query_records,count(distinct mag_key) mags,count(distinct subgroup) subgroups,countif(near_counterexamples='NA')without_counter from read_csv('s6/next/external_queue.tsv',header=true,delim='\t',all_varchar=true)group by 1,2 order by 1,2""",z/'summary.tsv')
meta.update(utc=now(),previous='before_counter/DONE.json',added_controls=len(found),no_counter=sum(t['near_counterexamples']=='NA'for t in rows),sha={f.name:digest(f)for f in z.iterdir()if f.suffix in ('.tsv','.faa')})
assert len(found)+meta['no_counter']==10
put(z/'DONE.json',meta)
