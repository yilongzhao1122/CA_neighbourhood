"""Single S2 independent 1% window QA, >=200, after native S2 finishes.

Re-read original catalog/CheckM2, native GUNC/GTDB/skani and original FAA.
Independently reconstruct quality, sampled connected components, best scores,
taxonomy and full-window flags. Do not import production derivation functions
or rerun completed native classifiers/ANI/HMM scans.
"""
from pathlib import Path
from collections import defaultdict,deque
from concurrent.futures import ProcessPoolExecutor
from Bio.SeqIO.FastaIO import SimpleFastaParser
import csv,datetime,json,math,os,random,sys,psutil
O=Path('__CA_WORK__')
D=O/'s2_mags';RELEASE=Path('__CA_CATALOGUE__')
now=lambda:datetime.datetime.now(datetime.timezone.utc).isoformat()

def atomic(p,x):
 q=p.with_suffix(p.suffix+'.pending');q.write_text(json.dumps(x,ensure_ascii=False,indent=2)+'\n');os.replace(q,p)

def taxon(value):
 answer={}
 for word in str(value or '').split(';'):
  word=word.strip()
  if len(word)>3 and word[:3] in ['g__','p__']:answer[word[:3]]=word
 return answer

def source_windows(job):
 path,mag,queries=job;contigs=defaultdict(list);records={}
 with open(path) as f:
  for ordinal,(header,seq) in enumerate(SimpleFastaParser(f),1):
   a=header.split('#');ident=a[0].strip();q=mag+'_'+str(ordinal).zfill(6)
   contig=ident.rsplit('_',1)[0];record=(int(a[1]),int(a[2]),q)
   contigs[contig].append(record)
   if q in queries:records[q]=(contig,record)
 result={}
 for q,(contig,record) in records.items():
  ordered=sorted(contigs[contig]);i=ordered.index(record)
  result[q]=(min(i,10),min(len(ordered)-i-1,10))
 assert set(result)==set(queries),(mag,'missing original ORF in QA sample')
 return result

def main():
 assert not (D/'QA.json').exists(),'S2 QA already exists; inspect actual errors before considering any repeat'
 assert json.loads((O/'s1_anchors/STEP1_GATE.json').read_text())['pass']
 assert (D/'QUALITY_GUNC_SUMMARY.json').exists() and (D/'TAXONOMY_ANI_WINDOW_SUMMARY.json').exists()
 cpus=sorted(os.sched_getaffinity(0));load=os.getloadavg();fallback=load[1]>len(cpus) and load[2]>len(cpus) and psutil.swap_memory().percent>0
 budget=min(512,int((.75 if fallback else .9)*len(cpus)));os.sched_setaffinity(0,cpus[:budget])
 assert psutil.virtual_memory().available>max(.05*psutil.virtual_memory().total,32*1024**3)+32*1024**3
 sys.path.insert(0,'__CA_REFERENCES__/CA8_PUBLIC_THRESHOLD_AUDIT_20261206/dependencies');import duckdb
 duckdb.default_connection().execute('SET threads=1')
 c=duckdb.connect(config={'threads':budget});c.execute("SET memory_limit='16GiB'")
 population=c.execute('SELECT count(*) FROM read_parquet(?)',[str(D/'S2_anchor_windows.parquet')]).fetchone()[0]
 n=min(population,max(200,math.ceil(population*.01)));assert population>=200
 rng=random.Random(20261211);indices=sorted(rng.sample(range(population),n))
 c.register('sample_indices',__import__('pandas').DataFrame({'sample_index':indices}))
 sample=c.execute('''SELECT a.* FROM (SELECT *, row_number() OVER(ORDER BY locus_id)-1 sample_index FROM read_parquet(?)) a
 JOIN sample_indices s USING(sample_index) ORDER BY locus_id''',[str(D/'S2_anchor_windows.parquet')]).fetchdf().to_dict('records')
 assert len(sample)==n
 folder=D/'qa_sample';folder.mkdir(exist_ok=True)
 c.register('sampled_windows',__import__('pandas').DataFrame(sample));c.execute('COPY sampled_windows TO ? (FORMAT PARQUET,COMPRESSION ZSTD)',[str(folder/'windows.parquet')])
 errors=[];checks=defaultdict(int)
 def eq(key,got,want,ident):
  checks[key]+=1
  # Native parquet missing strings/booleans are represented by None or pandas NA.
  import pandas as pd
  left=None if got is None or pd.isna(got) else got;right=None if want is None or pd.isna(want) else want
  if isinstance(left,float) and isinstance(right,float):same=math.isclose(left,right,rel_tol=1e-12,abs_tol=1e-9)
  else:same=(left is None and right is None) or (left is not None and right is not None and left==right)
  if not same:errors.append({'id':ident,'check':key,'observed':str(left),'expected':str(right)})
 selected_mags={r['mag_key'] for r in sample}
 registry={};genome_to_mag={}
 with (O.parent/'01_anchor_registry/full_release_ORF_source_registry_v1/MAG_ORF_source_registry.tsv').open() as f:
  for r in csv.DictReader(f,delimiter='\t'):
   if r['old_scope']=='include':registry[r['mag_key']]=r;genome_to_mag[r['genome_id']]=r['mag_key']
 assert len(registry)==216744 and selected_mags<=set(registry)
 source={}
 with (RELEASE/'manifests/catalog.tsv').open() as f:
  for r in csv.DictReader(f,delimiter='\t'):
   if r['genome_id'] not in genome_to_mag:continue
   key=genome_to_mag[r['genome_id']]
   try:comp=float(r['completeness']);contam=float(r['contamination'])
   except (ValueError,TypeError):comp=contam=float('nan')
   try:n50=int(r['n50'])
   except (ValueError,TypeError):n50=None
   q70=comp>=70 and contam<=5;q90=comp>=90 and contam<=5
   source[key]={'completeness':comp,'contamination':contam,'n50':n50,'quality70':q70,'quality90':q90,
    'score':comp-5*contam+.5*math.log10(n50) if n50 is not None and n50>0 else float('nan'),
    'fna_path':str(RELEASE/r['fasta_path']),'taxonomy_gtdb':r['taxonomy_gtdb'],
    'original_source_fields':{field:r.get(field,'') for field in ['upstream_genome_id','upstream_sample_id','upstream_accession']}}
 assert len(source)==len(registry)
 # Re-read raw CheckM2 only for sampled MAGs. No full rerun of quality inference.
 raw_quality={};quality_path=Path('__CA_BATCHES__/bootstrap_v1_gmr_20260823/checkm2/quality_report.tsv')
 with quality_path.open() as f:
  for r in csv.DictReader(f,delimiter='\t'):
   mag=genome_to_mag.get(r['Name'])
   if mag in selected_mags:raw_quality[mag]=(float(r['Completeness']),float(r['Contamination']))
 for mag in selected_mags:
  eq('raw_CheckM2_present',mag in raw_quality,True,mag)
  if mag in raw_quality:
   eq('catalog_vs_raw_CheckM2_completeness',source[mag]['completeness'],raw_quality[mag][0],mag)
   eq('catalog_vs_raw_CheckM2_contamination',source[mag]['contamination'],raw_quality[mag][1],mag)
 gunc={}
 for p in [D/f'gunc_batches/batch_{n:05d}/native_output/GUNC.progenomes_2.1.maxCSS_level.tsv' for n in range(1,19)]:
  with p.open() as f:
   for r in csv.DictReader(f,delimiter='\t'):
    mag=genome_to_mag[r['genome']];assert mag not in gunc
    try:css=float(r['clade_separation_score'])
    except ValueError:css=float('nan')
    flag=r['pass.GUNC'].lower();gunc[mag]=(css>.45 and flag=='false',math.isfinite(css) and flag in ['true','false'])
 retained={m for m,r in source.items() if r['quality70']}
 retained90={m for m in retained if source[m]['quality90']}
 from qa_s2_study_sources import audit_registered_sources
 source_registration,expected_study=audit_registered_sources(c,O,registry,source,selected_mags,retained,eq)
 quality_observed={r['mag_key']:r for r in c.read_parquet(str(D/'environment_quality_GUNC.parquet')).fetchdf().to_dict('records') if r['mag_key'] in selected_mags}
 species_observed={r['mag_key']:r for r in c.read_parquet(str(D/'MAG_quality_taxonomy_species.parquet')).fetchdf().to_dict('records') if r['mag_key'] in selected_mags}
 native_tax={}
 graph=defaultdict(set);pairs=edges=0
 with (RELEASE/'manifests/redundant_pairs.tsv').open() as f:
  for row in csv.DictReader(f,delimiter='\t'):
   a,b=(genome_to_mag.get(row[k]) for k in ('genome_a','genome_b'))
   if a not in retained or b not in retained:continue
   pairs+=1
   if float(row['ani'])<95 or float(row['af_ref'])<30 or float(row['af_query'])<30:continue
   graph[a].add(b);graph[b].add(a);edges+=1
 hashes={}
 with (RELEASE/'manifests/identical_fasta_files.tsv').open() as f:
  for row in csv.DictReader(f,delimiter='\t'):
   a=genome_to_mag.get(row['genome_id'])
   if a in retained:
    b=hashes.setdefault(row['sha256'],a)
    if a!=b:graph[a].add(b);graph[b].add(a)
 cache={};cache90={}
 def component(mag,sensitivity):
  known=cache90 if sensitivity else cache;allowed=retained90 if sensitivity else retained
  if mag in known:return known[mag]
  seen={mag};queue=deque([mag])
  while queue:
   for node in graph[queue.popleft()]:
    if node in allowed and node not in seen:seen.add(node);queue.append(node)
  best=min(seen,key=lambda m:(-source[m]['score'],m));result=(min(seen),len(seen),best)
  for node in seen:known[node]=result
  return result
 expected={}
 for mag in sorted(selected_mags):
  r=source[mag];q=quality_observed[mag];excluded,evaluable=gunc.get(mag,(False,False))
  for field,val in [('completeness',r['completeness']),('contamination',r['contamination']),('n50',r['n50']),('quality_70_5',r['quality70']),('quality_90_5',r['quality90']),('exclude_GUNC',False),('GUNC_sensitivity_flag',excluded),('GUNC_evaluable',evaluable),('retained_for_taxonomy_ANI',mag in retained)]:eq(field,q[field],val,mag)
  if mag not in retained:
   expected[mag]={'main':False,'sens':False,'species_cluster':None,'species_cluster_size':None,'species_cluster_sensitivity90_5':None,'species_cluster_size_sensitivity90_5':None,'genus':None,'phylum':None,'taxonomy_source':None}
   continue
  lo,size,best=component(mag,False);other=species_observed[mag]
  if mag in retained90:lo90,size90,best90=component(mag,True)
  else:lo90=size90=best90=None
  old=r['taxonomy_gtdb']
  if 'g__' in taxon(old):tax=old;taxsrc='existing_catalog_GTDB_release_unspecified'
  elif mag in native_tax:tax=native_tax[mag];taxsrc='GTDBTk2.6.1_R226_original_gene_calls'
  else:tax=old;taxsrc='unresolved_catalog_pending_targeted'
  parsed=taxon(tax)
  e={'main':mag==best,'sens':mag==best90,'species_cluster':'ANI95_'+lo,'species_cluster_size':size,
   'species_cluster_sensitivity90_5':'ANI95_Q90_'+lo90 if lo90 else None,'species_cluster_size_sensitivity90_5':size90,
   'genus':parsed.get('g__'),'phylum':parsed.get('p__'),'taxonomy_source':taxsrc}
  expected[mag]=e
  for field in ['species_cluster','species_cluster_size','species_cluster_sensitivity90_5','species_cluster_size_sensitivity90_5','genus','phylum','taxonomy_source']:eq(field,other[field],e[field],mag)
  eq('representative_main70_5',other['representative_main70_5'],e['main'],mag);eq('representative_sensitivity90_5',other['representative_sensitivity90_5'],e['sens'],mag)
  eq('representative_quality_score',other['representative_quality_score'],r['score'],mag)
  eq('taxonomy_for_analysis',other['taxonomy_for_analysis'],tax or None,mag)
 # Rebuild sampled edge availability from full original gene calls.
 jobs=defaultdict(set)
 for row in sample:jobs[row['mag_key']].add(row['query_id'])
 native_windows={}
 with ProcessPoolExecutor(max_workers=min(budget,32,len(jobs)),mp_context=__import__('multiprocessing').get_context('spawn')) as pool:
  for result in pool.map(source_windows,[(registry[m]['cache_path'],m,qs) for m,qs in jobs.items()]):native_windows.update(result)
 for row in sample:
  ident=row['locus_id'];e=expected[row['mag_key']];left,right=native_windows[row['query_id']];full=left>=10 and right>=10
  eq('window_registered_study_id',row['study_id'],expected_study[row['mag_key']],ident)
  eq('window_original_source_catalogue',row['source_catalogue'],registry[row['mag_key']]['study_id'],ident)
  for field,val in [('available_left_n',left),('available_right_n',right),('full_window_both_sides',full),('main_window_eligible',row['anchor_tier']=='strict_main' and e['main'] and full),('sensitivity_window_eligible',row['anchor_tier']=='strict_main' and e['sens'] and full)]:eq(field,row[field],val,ident)
  for field in ['species_cluster','species_cluster_size','species_cluster_sensitivity90_5','species_cluster_size_sensitivity90_5','genus','phylum','taxonomy_source']:eq('window_'+field,row[field],e[field],ident)
 result={'utc':now(),'pass':not errors,'population_windows':population,'sample_windows':n,'sample_fraction':n/population,'sample_unique_MAGs':len(selected_mags),'sampling':'Python random sample without replacement of locus_id-sorted windows; seed20261211',
  'independent_checks':dict(checks),'differences':len(errors),'errors':errors,'native_ANI_pairs_read':pairs,'eligible_ANI_edges_read':edges,'registered_study_source_sample':source_registration,
  'method':'independent source/native-output parsing and sampled graph BFS; original FAA per-contig gene order recomputed; no production filtering functions imported',
  'native_estimation_not_repeated':['CheckM2','GUNC','GTDB-Tk','skani ANI','HMMER'],
  'QA_scope_limit':'sampled derived decisions, not experimental confirmation or re-estimation of classifier/ANI accuracy; S1 accepted layers reused',
  'source_paths':{'registry':str(O.parent/'01_anchor_registry/full_release_ORF_source_registry_v1/MAG_ORF_source_registry.tsv'),'catalog':str(RELEASE/'manifests/catalog.tsv'),'CheckM2':str(quality_path),'native_GUNC':str(D/'gunc_batches'),'GTDB_source':'catalog only','native_ANI':str(RELEASE/'manifests/redundant_pairs.tsv'),'identical':str(RELEASE/'manifests/identical_fasta_files.tsv'),
    'registered_source_overlay':str(O/'source_metadata/study_identifiers_v2/MAG_registered_project_overlay.parquet'),'source_metadata_summary':str(O/'source_metadata/study_identifiers_v2/SOURCE_METADATA_SUMMARY.json'),
    'accepted_original_identifier_relations':str(O.parent/'00_inventory/direct_public_source_accession_selection_v1'),'accepted_NCBI_registration':str(O.parent/'00_inventory/declared_NCBI_assembly_metadata_v1'),'accepted_ENA_registration':str(O.parent/'00_inventory/declared_SRA_runs_ENA_resolution_v2'),'SPIRE_selected_original_rows':str(O/'source_metadata/spire_native_origin_v1/selected_official_rows.tsv.gz'),'SPIRE_native_registration_batches':str(O/'source_metadata/spire_native_origin_v1/ena_registration/batches'),'SPIRE_actual_preflight_capture':str(O/'source_metadata/spire_native_origin_v1/ena_registration_preflight/__CA_ACCESSION_001__.json')},
  'sample_file':str(folder/'windows.parquet'),'CPU_budget':budget,'shared_server_fallback':fallback}
 atomic(D/'QA.json',result);print(json.dumps({k:result[k] for k in ['pass','population_windows','sample_windows','sample_unique_MAGs','differences']}),flush=True)
 assert not errors,'actual S2 QA differences; inspect QA.json, no dependent work'

if __name__=='__main__':main()
