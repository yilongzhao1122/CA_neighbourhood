from base import *
from Bio.SeqIO.FastaIO import SimpleFastaParser
import math,multiprocessing
stage=int(sys.argv[1]);d=B/'context'/('s1_anchors'if stage==1 else 's2_mags')
assert not (d/'QA.json').exists()
if stage==2:assert json.load(open(B/'context/s1_anchors/STEP1_GATE.json'))['pass']
c=db(6);e=c.execute
p='deliverables/anchors_v3.parquet'if stage==1 else 'context/s2_mags/S2_anchor_windows.parquet'
nt=e(f"select count(*) from '{p}'").fetchone()[0];seed=2026121500+stage;n=max(200,math.ceil(nt/100))
if not (d/'sample.parquet').exists():
 dump(c,f"select * from '{p}' order by sha256('{seed}|'||shard||'|'||query_id) limit {n}",str(d.relative_to(B)/'sample.parquet'))
e(f"create temp table sample as select * from '{d}/sample.parquet'")
assert e("select count(*),count(distinct(shard,query_id)) from sample").fetchone()==(n,n)
def asdict(sql):
 f=e(sql);fields=[r[0]for r in f.description];return [dict(zip(fields,r))for r in f.fetchall()]
err=[];audit=collections.Counter()
def expect(z,field,x,y):
 if x!=y:err.append(dict(shard=z['shard'],query_id=z['query_id'],field=field,computed=str(x),stored=str(y)))
 audit[field]+=1
if stage==1:
 data=asdict(f"""select a.*,coalesce(b.aa_sha256,h.aa_sha256) raw_aa,coalesce(b.mag_key,h.mag_key) raw_mag,coalesce(b.partial,h.partial) raw_partial,coalesce(b.ord0,h.ord0::int) raw_i,coalesce(b.n_after,h.n_after::int) raw_j,prev.rescue_map,prev.n_concordant from sample a left join '{V2}/tmp/ingest/b*.parquet' b using(shard,query_id)
 left join {tsv(V2/'cup_meta.tsv')} h using(shard,query_id) left join '{D}/anchors_v2.parquet' prev using(shard,query_id)""")
 need={r['aa_sha256']for r in data if r['votes'] is not None};veto={}
 for i in rows('beta/votes.tsv'):
  if len(i['id'])==64:veto.setdefault(i['id'],[]).append((i['hydro']=='True',float(i['margin'])))
 geo={};scores={};cad={r['id']:r for r in rows('gamma/cad_WT.tsv')if r['id']in need}
 for l in ['gamma','beta']:
  kind={r['id']:r['role']for r in rows(l+('/roles_WT.tsv'if l=='gamma'else'/roles.tsv'))}
  for r in rows(l+'/comparisons.tsv'):
   k=r['aa_sha256']
   if k not in need:continue
   votes=collections.defaultdict(list)
   for key,(ident,cov,span,sc,length,tri)in json.loads(r['geometry']).items():
    if tri[:3]==('CHC'if l=='beta'else 'HHH')and span>=100 and sc>=60:votes[tri].append(key)
   tops=sorted([(len(w),len(set(w)-{'3TEN','3VQJ','9QEV'}),u[4:])for u,w in votes.items()],reverse=True)
   geo[(l,k)]=tops[0]if tops else (0,0,'')
   sim=json.loads(r['panel'])
   if l=='gamma':
    v=cad[k];sim['CAD']=[float(v['identity']),float(v['coverage']),int(v['span']),int(v['score'])]
   pos=[(sc,j)for j,(ident,cov,span,sc)in sim.items()if kind[j]=='pos'and span>=70 and sc>=50 and ident>=(.4 if l=='gamma'else .35)and cov>=(.8 if l=='gamma'else .7)]
   neg=[sc for j,(_,_,span,sc)in sim.items()if kind[j]in ['rival','nd','other']and sc>=50 and span>=70]
   scores[(l,k)]=(max(pos,default=(0,'')),max(neg,default=0))
 for z in data:
  for field,key in [('raw_aa','aa_sha256'),('raw_mag','mag_key'),('raw_partial','partial')]:expect(z,field,z[field],z[key])
  expect(z,'window',min(z['raw_i'],z['raw_j'])>=10,z['full_window'])
  k=z['aa_sha256'];l=z['lane'];ok=False;valid=z['partial']=='00'
  if valid and l=='alpha':
   ok=bool(z['n_lanes']<=1 and (z['v1_strict'] and (z['n_concordant']or 0)>=2 or z['v1_class']=='alpha'and not z['v1_strict']and z['rescue_map']))
  if valid and (l,k)in geo:
   (ps,ref),ns=scores[(l,k)]
   ct,act,loc=geo[(l,k)]
   expect(z,'template_map',(ct,act,loc),(z['votes'],z['active_templates'],z['sites']or ''))
   expect(z,'panel_scores',(ps,ns),(z['pos_score'],z['comp_score']))
   support=ps>0 and ps*10>=11*ns
   if l=='beta' and z['ligand_observed']=='CHC'and z['model']in ('PF00484','PF20686'):
    a=veto[z['subgroup_representative_AA']];expect(z,'blocks',len(a),10)
    old=(z['old_status'],z['new_status']);h=min(q[1]for q in a)
    ok=support and z['dyad_observed']=='DR' and 'hydrolase_negative'not in old
    if z['model']=='PF20686':ok=ok and ref in ('CAref_HnCsoSCA','CAref_CyCsoSCA','test_Tcr0841')
    else:ok=ok and not any(v[0]for v in a)and ('not_reference_hydrolase'in old or h>=math.log(100)) and ct>=2 and act>=1 and z['site_ok']
   elif l=='gamma' and (z['v2_extended']or z['additional_search']):
    bounds=True
    if loc and z['additional_search']:
     i,_,j=map(int,loc.split(','));bounds=z['overlap_start']<=i and j<=z['overlap_end']
    ok=support and bounds and ct>=3 and act>=2 and z['site_ok'] and z['n_lanes']<=1 and not (z['transferase'] or z['scaffold'] or z['gamma_diagnostic']=='transferase')
  expect(z,'locked',bool(ok),z['v3_strict'])
  if ok:
   ok=not(z['site_conflict'] or z['hyd_top'] or l=='gamma'and(z['small_subunit']or z['ccmM_model']or z['gamma_diagnostic']in ('conditional_non_detection','scaffold_or_other_assay') or z['pos_score']*10<11*z['extra_competing']))
  expect(z,'strict_context',bool(ok),z['strict_context'])
else:
 data=asdict(f"""select a.*,b.cache_path,b.completeness,b.contamination,b.full_scan_shard,
 coalesce(t.representative_main70_5,false) ref70,coalesce(t.representative_sensitivity90_5,false) ref90,t.genus refgen,t.study_id refstudy
 from sample a join '{O}/s2_mags/environment_quality_input.parquet' b using(mag_key)left join '{W}/MAG_quality_taxonomy_species.parquet' t using(mag_key)""")
 def reconstruct(z):
  ct=[];qid=None;digest=None;bounds=None
  with open(z['cache_path'])as f:
   for j,(title,seq) in enumerate(SimpleFastaParser(f),1):
    h=title.split('#')
    if h[0].strip().rsplit('_',1)[0]!=z['contig']:continue
    q=f"{z['mag_key']}_{j:06d}";ct.append((int(h[1]),int(h[2]),q))
    if q==z['query_id']:
     qid=q;digest=sha(seq.upper().removesuffix('*'));bounds=(int(h[1]),int(h[2]),'+' if int(h[3])>0 else '-')
  ids=[u[2] for u in sorted(ct)];i=ids.index(qid)if qid else -1
  return digest,bounds,i,len(ids)-i-1
 with multiprocessing.get_context('fork').Pool(min(12,len(os.sched_getaffinity(0))))as pool:
  for z,(digest,bounds,i,j)in zip(data,pool.imap(reconstruct,data,chunksize=3)):
   expect(z,'AA',digest,z['aa_sha256']);expect(z,'coordinates',bounds,(z['cds_from'],z['cds_to'],z['strand']))
   expect(z,'sides',(i,j,min(i,j)>=10),(z['ord0'],z['n_after'],z['full_window_both_sides']))
   expect(z,'quality',tuple(z['completeness']>=q and z['contamination']<=5 for q in (70,90)),(z['quality_70_5'],z['quality_90_5']))
   expect(z,'reps',(z['ref70'],z['ref90']),(z['representative_main70_5'],z['representative_sensitivity90_5']))
   expect(z,'scope',(z['full_scan_shard'],z['refgen'],z['refstudy']),(z['shard'],z['genus'],z['study_id']))
assert len(data)==n
if err:tab(d/'differences.tsv',err)
rep=dict(utc=now(),step=stage,denominator=nt,n=n,seed=seed,method='one frozen sample by SHA256(seed|shard|query_id), minimum 200',checks=dict(audit),differences=len(err),sample_sha=hashlib.sha256((d/'sample.parquet').read_bytes()).hexdigest())
rep['pass']=not err
put(d/'QA.json',rep);put(d/f'STEP{stage}_GATE.json',rep)
print(rep,err[:1]);assert not err
