from common import *
assert Path('state/S0.OK').exists()
c=db(7);e=c.execute
for t,f in [('a','anchors_v31'),('w','windows_v31'),('n','neighbors_v31'),('b','background_exclusions')]:e(f"create view {t} as from '{D}/{f}.parquet'")
e(f"create view x as from '{V}/windows/finish/excluded.parquet'")
e(f"create view m as from '{W}/MAG_quality_taxonomy_species.parquet'")
e(f"create view reg as from '{REG}' where old_scope='include'")
e("create view sel as select * from a where analysis_layer in ('strict_CA','special')")
checks={}
def check(name,q,expect):
 r=e(q).fetchone();print(name,r,flush=True);checks[name]=r
 if expect!=None:assert r==expect,(name,r,expect)
check('id',"select count(*),count(distinct query_id),countif(strict_deconflicted),countif((analysis_layer='strict_CA') is distinct from strict_deconflicted) from a",(149664,149664,100309,0))
check('entry',"select count(*),count(distinct aa_sha256),countif(partial!='00' or full_window!=(ord0>=10 and n_after>=10)),countif(CA_class in ('DabA','CupAB')) from sel",(110679,82237,0,0))
check('source',"select count(*),count(reg.mag_key),countif(m.cache_path<>reg.cache_path or m.genome_id<>reg.genome_id),countif((r70 or r90) and m.fna_path is null) from sel left join reg using(mag_key) left join m using(mag_key)",(110679,110679,0,0))
check('excl',"select count(*),count(distinct query_id),countif(b.query_id is null or x.query_id is null) from b full join x using(query_id,mag_key)",(333197,333197,0))
check('windows',"select count(*),count(distinct window_id),countif(paired),count(distinct matched_anchor_locus_id) filter(where paired),countif(center_query_id=query_id and not is_anchor) from w",(241653,241653,187692,31282,0))
check('group',"select count(*) from (select matched_anchor_locus_id from w group by 1 having count(*)<>count(distinct center_query_id) or count(*)<>case when bool_or(paired)then 6 else 1 end or sum(is_anchor)<>1 or count(distinct mag_key)<>1 or count(distinct center_strand)<>1)",(0,))
check('center',"select count(*) from w left join a on w.query_id=a.query_id where a.query_id is null or w.mag_key<>a.mag_key or w.matched_anchor_locus_id<>a.locus_id or (is_anchor=1 and (center_hash<>aa_sha256 or center_ord<>a.ord0 or center_strand<>a.strand or w.contig<>a.contig))",(0,))
check('background',"select count(*) from w where is_anchor=0 and center_query_id in (select query_id from b)",(0,))
check('orf',"select count(*),countif(w.window_id is null or n.query_id=w.center_query_id or n.contig!=w.contig or n.mag_key!=w.mag_key or n.relative_ORF=0 or abs(n.relative_ORF)>10 or n.relative_ORF<>n.genomic_offset*if(w.center_strand='-',-1,1) or n.same_strand!=(n.neighbor_strand=w.center_strand)::int or n.center_query_id!=w.center_query_id or n.matched_anchor_locus_id!=w.matched_anchor_locus_id or n.center_gap_bp<>if(n.genomic_offset>0,n.neighbor_start-w.center_end-1,w.center_start-n.neighbor_end-1)) from n left join w using(window_id)",(4370209,0))
check('visibility',"select count(*) from (select w.window_id,any_value(w.full_window) f,count(n.query_id)ct,count(distinct n.relative_ORF)nr from w left join n using(window_id) group by 1 having ct<>nr or (ct=20)<>f)",(0,))
check('adjacent',"select count(*) from (select *,if(genomic_offset>0,neighbor_start-coalesce(lag(neighbor_end)over(partition by window_id,genomic_offset>0 order by genomic_offset),center_end)-1,coalesce(lead(neighbor_start)over(partition by window_id,genomic_offset>0 order by genomic_offset),center_start)-neighbor_end-1) g from n)where g is distinct from adjacent_gap_bp",(0,))
check('families',f"select count(*),count(distinct aa_sha256),count(distinct family_id) from '{V}/families/verified/neighbor_family_members.parquet'",(3441949,3441949,1523678))
dump(c,"select * from sel order by query_id",'s1/anchors.parquet')
dump(c,"select CA_class,count(*) loci,count(distinct aa_sha256) aa,count(distinct mag_key) mags,countif(ord0>=2 and n_after>=2) visible2,countif(ord0>=5 and n_after>=5) visible5,countif(full_window) visible10,countif(r70) rep70,countif(r70 and full_window) full70,countif(r70 and paired) paired70,countif(r90) rep90,countif(r90 and full_window) full90,countif(r90 and paired) paired90,countif(comparable70) legacy70 from sel group by 1 order by 1",'s1/flow.tsv')
dump(c,"select s.mag_key,r.genome_id,r.cache_path,r.cached_cds::int ncds,m.fna_path,r.sha256,r.size_bytes::bigint nbytes,s.n_target,s.pool from (select mag_key,count(*) n_target,bool_or(coalesce(r70 or r90,false) and full_window) pool from sel group by 1)s join reg r using(mag_key) left join m using(mag_key) order by mag_key",'s1/registry.parquet')
dump(c,"select w.* from w semi join sel using(query_id)",'s1/original_windows.parquet')
dump(c,"select * from n semi join (select window_id from 's1/original_windows.parquet') using(window_id)",'s1/original_neighbors.parquet')
# Label-blind, block the same MAG, project, and each species partition over both representative tiers.
ids=e("select distinct mag_key,study_id,species_cluster,species_cluster_sensitivity90_5 from sel where (r70 or r90) and full_window order by 1").fetchall()
parent={}
def find(a):
 while parent.setdefault(a,a)!=a:parent[a]=parent[parent[a]];a=parent[a]
 return a
for mag,study,sp,sp90 in ids:
 if not study:continue
 for prefix,k in zip(['p','a','b'],[study,sp,sp90]):
  if k:
   a,b=find(mag),find(prefix+k);parent[max(a,b)]=min(a,b)
cnt=collections.Counter(find(k) for k,p,*_ in ids if p)
held=set();total=sum(cnt.values());acc=0
for block in sorted(cnt,key=lambda k:(-cnt[k],H('v4split|'+k))):
 if abs(acc+cnt[block]-.30*total)<abs(acc-.30*total):held.add(block);acc+=cnt[block]
write('s1/split.tsv',({'mag_key':k,'block':find(k) if p else 'NA','set_id':('holdout' if find(k) in held else 'discovery') if p else 'project_missing','block_MAGs':cnt[find(k)] if p else 0} for k,p,*_ in ids))
print('split',len(ids),len(cnt),total,acc,cnt.most_common(3))
dump(c,"select mag_key from (select *,row_number()over(partition by CA_class,strand,comparison order by sha256('v4pilot|'||query_id)) rn from sel) where rn<=3 union select mag_key from sel where CA_class='HHQ' union select mag_key from (select mag_key from sel group by 1 having count(*)>1 order by count(*) desc,mag_key limit 20) order by 1",'s1/pilot.tsv')
put('state/checks.json',dict(utc=now(),checks=checks,source_hash={str(t):digest(t) for t in [REG,W/'MAG_quality_taxonomy_species.parquet',V/'inputs/positions.parquet',*sorted((V/'code').glob('*.py'))]},split=dict(eligible=len(ids),blocks=len(cnt),largest=cnt.most_common(5),assigned=total,holdout=acc,hash=digest('s1/split.tsv')),pilot_hash=digest('s1/pilot.tsv')))
