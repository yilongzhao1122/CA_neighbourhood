from base import *
from collections import Counter,defaultdict
import shutil
D=B/'deliverables';c=db(4);e=c.execute
recs=list(rows(D/'reference_evidence.tsv'));spl={r['row_id']:r for r in rows(D/'exposure_and_splits.tsv')}
refs={r['record']:r for r in rows(P/'reference_tests.tsv')}
div={r['accession']:r for r in rows(H/'evidence/public_evidence_20261214/diversity_tests.tsv')}
gg={r['key']:r for r in rows(G/'comparison.tsv')}
bt=defaultdict(list)
for r in rows(T/'probe_comparison.tsv'):
 bt[re.sub(r'^test_Red_[12]$','test_Red',r['probe'])].append(r)
res={r['id']:r for r in rows(D/'challenge_all.tsv')}
xc={r['screen_id']:r for r in rows(D/'assay_diagnostics.tsv')}
ev=[]
for k in recs:
 key=k['record'];sc='';support='';scope='';unit=k['parent'];sid=k['row_id'];study=k['study']
 if k['panel']=='reference':
  p=refs[key];assert k['sha256']==p['sha256']
  sc=p['HMM_pass60_and_ligands_seen'];support=p['CDD_or_COG'];scope='archived HMM + reported ligand, CDD/COG evidence'
 elif k['panel']=='diversity':
  p=div[unit];assert k['sha256']==p['sha256']
  sc=p['matches'];support=p['organism'];scope='profile-selected homolog, not validation'
 elif k['panel']=='gamma':
  g=gg[key];sc='legacy='+g['strict']+' dual='+g['expanded'];support=g['alternative_domain'];scope='legacy gamma endpoint comparison'
 elif k['panel']=='beta':
  sc=' | '.join(r['probe']+' '+r['old_status']+' to '+r['new_status'] for r in bt[key])
  scope='archived beta tree test' if sc else 'expanded reference landmark'
 else:
  x=res[key];sc=x['hmm'];support=x['rps'];scope='new '+x['split']
 if key in xc:study=xc[key]['study']
 ev.append(dict(row_id=sid,sha256=k['sha256'],parent=unit,study=study,panel=k['panel'],profile_or_family=k['reported_family'],endpoint=k['endpoint'],use_scope=scope,models_or_tree=sc,other_evidence=support,component=spl[sid]['component'],split=spl[sid]['split'],exact_condition_evidence=xc.get(key,{}).get('evidence_id','')))
tab(D/'reference_predictions.tsv',ev)
# Compute post-hoc prioritization without allowing it to change a single primary class.
e(f"create view z as select * from '{D}/anchors_v2.parquet'")
dump(c,"""select model,old_status,new_status,v1_tier,count(*) loci,count(distinct aa_sha256) AA,count(distinct mag_key) MAGs,countif(r70 and fixed_matched and adjustable) original_adjustable70,countif(r90 and fixed_matched and adjustable) original_adjustable90 from z where lane='beta' and old_status is not null and partial='00' group by all order by all""",str(D/'beta_complete.tsv'))
dump(c,"""select lane,count(*) loci,count(distinct aa_sha256) AA,count(distinct mag_key) MAGs,countif(r70 and rematched and adjustable) adjusted70,countif(r90 and rematched and adjustable) adjusted90 from z where v2_inclusive group by all order by all""",str(D/'by_family.tsv'))
dump(c,"""select shard,query_id,mag_key,aa_sha256,m1,m2,triad,gamma_edge,gamma_LWR,r70,r90,rematched,adjustable from z where gamma_dual and not v1_strict and gamma_diagnostic='hydration_or_training' and n_concordant=3 and not ccmM_signal""",str(D/'gamma_followup_only.parquet'))
dump(c,"""select count(*) loci,count(distinct aa_sha256) AA,count(distinct mag_key) MAGs,countif(r70) rep70,countif(r70 and rematched and adjustable) adjusted70,countif(r90 and rematched and adjustable) adjusted90 from 'deliverables/gamma_followup_only.parquet'""",str(D/'gamma_followup_counts.tsv'))
# Check coverage of original and incremental lists
q=f"""with orig as (select z.shard, z.query_id, n.query_id as neighbor_query, n.relative_ORF, n.aa_sha256 from z join '{O}/s3_families/neighbor_window_relations.parquet' n on z.mag_key=n.mag_key and n.window_id='MAGdb_v1.0.0:'||z.query_id||':anchor' where z.v2_extended and z.pair_status='original_fixed'),
inc as (select n.shard,n.anchor_query,n.neighbor_query,n.relative_ORF,n.aa_sha256 from 'incremental_neighbors.parquet' n where n.window_idx=0),
uu as (select * from orig union all select * from inc)
select count(*) n, count(distinct (shard,query_id)) num_sets from uu"""
print(e(q).fetchall())
# local readers should see a permanent accession and a trace to queries
shutil.copyfile(T/'representative_transition.tsv',D/'beta_representatives.tsv')
shutil.copyfile(H/'SERVER_INPUTS.tsv',D/'source_paths.tsv')
shutil.copyfile(H/'evidence/public_evidence_20261214/literature_screen.tsv',D/'literature_screen.tsv')
for n in ('assay_conditions.tsv','construct_crosswalk.tsv','exact_construct_activity.tsv','competing_functions.tsv'):
 if n=='assay_conditions.tsv':continue
 if n=='construct_crosswalk.tsv':
  inc={r['construct_id']for r in rows('condition_links.tsv')};tab(D/n,[r for r in rows(n) if r['construct_id'] in inc])
 else:shutil.copyfile(n,D/n)
# Code and small provenance files are kept independent of the host project.

def hashfile(p):
 with open(p,'rb')as fh:return hashlib.file_digest(fh,'sha256').hexdigest()
for l in (H/'MANIFEST.sha256').read_text().splitlines():
 val,name=l.split('  ',1);assert hashfile(H/name)==val,name
ff=[B/n for n in ['broad_index.parquet','domains.parquet','module_domains.parquet','comparison_windows.parquet','incremental_neighbors.parquet','structure_map.parquet','gamma_branch/placement.tsv','gamma_branch/excluded.tsv','gamma_branch/epa/epa_result.jplace','new_panel.faa','panel2.faa','challenge.faa','measured/challenge.faa','gamma_branch/command.log','challenge/commands.log','measured/challenge/commands.log','supplement/challenge/commands.log','supplement/FROZEN.json','measured/FROZEN.json','handoff/MANIFEST.sha256']]
ff+=list((B/'code').glob('*.py'))+list(D.glob('*.parquet'))
tab(D/'server_files.tsv',[dict(path=str(p),bytes=p.stat().st_size,sha256=hashfile(p))for p in ff])
print('hashes',len(ff))

