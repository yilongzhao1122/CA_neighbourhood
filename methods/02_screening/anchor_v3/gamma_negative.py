from base import *
import fcntl
J=B/'independent_checks_20261215';lock=open(J/'gamma.lock','a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
assert not (J/'GAMMA_DONE.json').exists()
roles={r['id']:r['role'] for r in rows('gamma/roles_WT.tsv')}
src={r['id']:r['source']for r in rows('deliverables/source_blocked.tsv')if r['lane']=='gamma'}
block={r['id']:r['held_block']for r in rows('deliverables/source_blocked.tsv')if r['lane']=='gamma'}
assert all(r['source']==src[r['id']]for r in rows('gamma/roles_WT.tsv'))
c=db(4);e=c.execute
e("""create table a as select shard,query_id,aa_sha256,mag_key,partial,within_both,site_ok,pos_score,comp_score,extra_competing,extra_support,evidence_conflict,fusion,transferase,scaffold,n_lanes,full_window,r70,r90 from 'deliverables/anchors_v3.parquet' where lane='gamma' and result='no_positive_margin'""")
assert e("select count(*),countif(partial='00' and within_both and site_ok)from a").fetchone()==(129902,129902)
unique=e("select distinct aa_sha256,pos_score,comp_score,extra_competing from a").fetchall()
todo={k:(int(p),int(q),int(y)) for k,p,q,y in unique}
assert len(todo)==len(unique)==95237
def best(d):return max(d.values(),default=0)
def single(s):return next(iter(s))if len(s)==1 else ''
def extract():
 for r,wt in zip(rows('gamma/comparisons.tsv'),rows('gamma/cad_WT.tsv'),strict=True):
  k=r['aa_sha256'];assert k==wt['id']
  if k not in todo:continue
  op,oq,y=todo.pop(k)
  d=json.loads(r['panel']);d['CAD']=[float(wt['identity']),float(wt['coverage']),int(wt['span']),int(wt['score'])]
  pos={};neg={}
  for j,(pid,cov,span,score)in d.items():
   if span<70 or score<50:continue
   if roles[j]=='pos' and pid>=.4 and cov>=.8:pos[j]=score
   if roles[j]in ('nd','other'):neg[j]=score
  assert (op,oq)==(best(pos),best(neg)),(k,op,oq,pos,neg)
  if y:neg['YrdA']=y
  assert not op or op*10<11*best(neg)
  rival={j for j in neg if op and op*10<11*neg[j]}
  origins={src[j]for j in rival};units={block[j]for j in rival}
  source=single(origins);unit=single(units)
  m1=best({j:t for j,t in neg.items() if src[j]!=source})
  m2=best({j:t for j,t in neg.items() if block[j]!=unit})
  p2=best({j:t for j,t in pos.items() if block[j]!=unit})
  whole=bool(p2 and p2*10>=11*m2)
  assert bool(source)==bool(op and op*10>=m1*11) and bool(unit)==bool(op and op*10>=m2*11)and(not whole or unit)
  # Independent exhaustive deletion for every origin and related block using only archived scores
  for mapping,flip in ((src,source),(block,unit)):
   success={s for s in set(mapping[j] for j in neg) if op and op*10>=11*max((t for j,t in neg.items()if mapping[j]!=s),default=0)}
   assert success==({flip} if flip else set())
  assert {s for s in set(block[j]for j in neg)if max((t for j,t in pos.items()if block[j]!=s),default=0)*10>=max(1,11*max((t for j,t in neg.items()if block[j]!=s),default=0))}==({unit} if whole else set())
  yield dict(aa_sha256=k,positive_n=len(pos),positive_blocks=len({block[j]for j in pos}),competitor_n=len(rival),rivals='|'.join(sorted(rival)),source_n=len(origins),group_n=len(units),flip_source=source,flip_block=unit,flip_both=whole,positive_after=p2 if unit else None,comp_after=m2 if unit else None,source_comp_after=m1 if source else None)
 assert not todo
if not (J/'gamma_dep.tsv').exists():
 tab(J/'gamma_dep.tmp',extract());(J/'gamma_dep.tmp').replace(J/'gamma_dep.tsv')
e(f"""create table u as select a.*,t.*exclude(aa_sha256),
 not (evidence_conflict or fusion or extra_support or transferase or scaffold or n_lanes>1) clear_other_flags,
 case when pos_score=0 then 'no_matching_positive' when group_n>=2 then 'multiple_blocks' when source_n>=2 then 'one_block_multiple_studies' else 'single_study' end category
 from a join read_csv_auto('{J}/gamma_dep.tsv',header=true,delim='\t',sample_size=-1)t using(aa_sha256)""")
assert e("select count(*),count(distinct(shard,query_id)),countif((pos_score>0)<>(positive_n>0)),countif((pos_score=0)<>(group_n=0)),countif(clear_other_flags is null) from u").fetchone()==(129902,129902,0,0,0)
if not (J/'gamma_members.parquet').exists():dump(c,'select * from u',str(J/'gamma_members.parquet'))
if not (J/'gamma_loci.parquet').exists():dump(c,'select *exclude(aa_sha256,mag_key,partial,within_both,site_ok) from u order by shard,query_id',str(J/'gamma_loci.parquet'))
stats="""count(*) loci,count(distinct aa_sha256) aa,count(distinct mag_key) MAGs,countif(positive_blocks>=2) two_pos_blocks,countif(flip_source is not null) source_flip,countif(flip_block is not null) block_flip,countif(flip_both) both_flip,countif(extra_support) existing_extra,countif(evidence_conflict) conflicting,countif(clear_other_flags) clear_other,countif(clear_other_flags and flip_both) both_clear,countif(clear_other_flags and flip_both and positive_blocks>=2) both_clear_multi,countif(r70 and full_window) w70,countif(r90 and full_window) w90,countif(r70 and full_window and clear_other_flags and flip_both) both_clear70,countif(r90 and full_window and clear_other_flags and flip_both) both_clear90"""
for label,cols,condition in [('summary','category','true'),('origins','flip_source,flip_block','flip_source is not null'),('blocks','flip_block','flip_block is not null'),('rivals','rivals','pos_score>0')]:
 dump(c,f"select {cols},{stats} from u where {condition} group by all order by loci desc",str(J/f'gamma_{label}.tsv'))
total=e("select "+stats+" from u");result=dict(zip([x[0]for x in total.description],total.fetchone()))
put(J/'GAMMA_DONE.json',dict(utc=now(),**result,reference='gamma/roles_WT.tsv, deliverables/source_blocked.tsv, extra_competing=YrdA',screen='no_positive_margin only',summary='Each deletion compared with exhaustive deletion of all eligible sources and groups. Evidence unchanged.',original_score_errors=0,exhaustive_deletion_errors=0,s5_unmodified=True))
print((J/'GAMMA_DONE.json').read_text())
