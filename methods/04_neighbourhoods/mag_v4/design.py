from common import *
from itertools import combinations
sys.path.insert(0,str(N/'CA_context_v4/scripts'))
from overlap import conflicts,rank
c=db(4,7);e=c.execute
def design(flag):
 groups=collections.defaultdict(dict);member=collections.defaultdict(list);meta={}
 for code,m,t,q,g,ct,ord0 in e(f"""select CA_class,mag_key,query_id,center_query_id,matched_anchor_locus_id,contig,center_ord from 's1/original_windows.parquet' where paired and {flag}=1 order by 1,2,3,4""").fetchall():
  groups[g][q]=(ct,ord0);meta[g]=(code,m,t)
  if q==t:member[(code,m)].append(g)
 rows=[]
 for g,v in sorted(groups.items()):
  code,m,t=meta[g];assert len(v)==6
  for n in range(6,1,-1):
   valid=[s for s in combinations(sorted(v),n) if not any(conflicts(v[i],v[j]) for i,j in combinations(s,2))]
   if valid:break
  best=min(valid,key=lambda ss:rank('subset',*ss))
  assert t in best and all(not conflicts(v[t],v[j]) for j in v if j!=t)
  cand=member[(code,m)];primary=(g==min(cand,key=lambda gid:rank('group',gid)))
  rows.append(dict(target=t,mag_key=m,code=code,stratum=code,matched_anchor_locus_id=g,retained_m=n-1,retained_controls=','.join(i for i in best if i!=t),one_per_class_mag=int(primary),copies=len(cand),weight=1/len(cand),reselected=','.join(str(i) for i in range(1,31) if g==min(cand,key=lambda x:rank('reselect',str(i),x)))))
 return rows
for flag,prefix in [('main70_5','70'),('sensitivity90_5','90')]:
 f=Path('s1/design'+prefix+'.tsv');write(f,design(flag))
 dump(c,f"from read_csv('{f}',header=true,delim='\t',types={{'retained_controls':'VARCHAR','reselected':'VARCHAR'}})",f.with_suffix('.parquet'))
 print(prefix,e(f"select count(*),sum(one_per_class_mag),sum(retained_m*one_per_class_mag),count(distinct mag_key) from '{f.with_suffix('.parquet')}'").fetchone(),flush=True)
assert e("""select count(*) from 's1/design70.parquet' a full join read_csv('replay/design70.tsv.gz',delim='\t',header=true) b using(target,code,retained_m,retained_controls,one_per_class_MAG) where a.mag_key is null or b.MAG is null""").fetchone()[0]==0
dump(c,"""select a.query_id,a.CA_class,a.mag_key,a.aa_sha256,a.genus,a.phylum,a.study_id,a.species_cluster,a.species_cluster_sensitivity90_5,a.r70,a.r90,a.full_window,a.paired,s.set_id,s.block,
 exists (select 1 from 's1/anchors.parquet' a1 join read_csv('s1/split.tsv',header=true,delim='\t') s1 using(mag_key) where s1.set_id='discovery' and a1.aa_sha256=a.aa_sha256) and s.set_id='holdout' as exact_train_center
 from 's1/anchors.parquet' a join read_csv('s1/split.tsv',header=true,delim='\t') s using(mag_key) where a.full_window and (a.r70 or a.r90)""",'s1/split_targets.parquet')
dump(c,"""select CA_class,set_id,count(*) n,count(distinct mag_key) mags,countif(exact_train_center) leaked_centers,countif(paired and r70) paired70,countif(paired and r90) paired90 from 's1/split_targets.parquet' group by 1,2 order by 1,2""",'s1/split_coverage.tsv')
for k in ['mag_key','study_id','species_cluster','species_cluster_sensitivity90_5']:
 assert not e(f"select {k} from 's1/split_targets.parquet' where set_id<>'project_missing' and {k} is not null group by 1 having count(distinct set_id)>1 limit 1").fetchall()
