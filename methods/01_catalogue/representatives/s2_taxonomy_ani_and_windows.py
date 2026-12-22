"""Select representatives from measured MAGdb edges, existing taxonomy and CheckM2. No native GUNC or all-vs-all search."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from collections import defaultdict
import csv,datetime,json,math,os,psutil,resource,subprocess,sys,time
O=Path('__CA_WORK__');D=O/'s2_mags'
now=lambda:datetime.datetime.now(datetime.timezone.utc).isoformat()

def atomic(p,x):
 q=p.with_suffix(p.suffix+'.pending');q.write_text(json.dumps(x,ensure_ascii=False,indent=2)+'\n');os.replace(q,p)

def ranks(value):
 if value is None:return {}
 return {p[:3]:p for p in str(value).split(';') if len(p.strip())>3 for p in [p.strip()] if p[:3] in ['d__','p__','c__','o__','f__','g__','s__']}


def load_catalog_ranks(c,allmeta):
 # Use the exact rank labels saved for the immutable quality input. No GTDB
 # run is requested here. The native input list is still made only post-GUNC.
 import hashlib,inspect
 base=D/'catalog_taxonomy'
 path=base/'catalog_ranks.parquet'
 if not path.exists():
  return {m:ranks(t) for m,t in zip(allmeta['mag_key'],allmeta['taxonomy_gtdb'])},None
 info=json.loads((base/'CATALOG_TAXONOMY_COUNTS.json').read_text())
 assert info['rank_table']==str(path) and path.stat().st_size==info['rank_bytes']
 assert hashlib.sha256(path.read_bytes()).hexdigest()==info['rank_sha256']
 assert inspect.getsource(ranks).strip()==info['parser'].strip()
 assert info['source']==str(D/'environment_quality_input.parquet')
 ordered=c.execute('select mag_key,genome_id,catalog_genus,catalog_phylum from read_parquet(?)',[str(path)]).fetchall()
 assert len(ordered)==len(allmeta)==len(set(allmeta['mag_key']))
 ids=dict(zip(allmeta['mag_key'],allmeta['genome_id']))
 saved={}
 for m,genome,genus,phylum in ordered:
  assert m not in saved and ids[m]==genome
  saved[m]={k:v for k,v in [('g__',genus),('p__',phylum)] if v}
 assert len(saved)==len(ids)
 assert sum('g__' not in saved[m] for m in allmeta.loc[allmeta['quality_70_5'],'mag_key'])==info['counts']['quality_70_5'][0]['missing_genus']
 return saved,str(path)

def main():
 assert (O/'AMENDMENT_V2_VERBATIM.md').is_file()
 assert (D/'QUALITY_GUNC_SUMMARY.json').exists(),'quality/GUNC must finish first'
 assert not (D/'TAXONOMY_ANI_WINDOW_SUMMARY.json').exists(),'reuse completed S2 derivations'
 tools=json.loads((O/'tools/S2_SOFTWARE_READY.json').read_text());prefix=Path(tools['prefix'])
 cpus=sorted(os.sched_getaffinity(0));n=len(cpus);load=os.getloadavg();fallback=load[1]>n and load[2]>n and psutil.swap_memory().percent>0
 policy=json.loads((O/'RESOURCE_POLICY.json').read_text());allowed=set(policy.get('MAG_execution_CPU_affinity',cpus));available=[c for c in cpus if c in allowed]
 budget=min(512,int(policy.get('MAG_effective_simultaneous_CPU_cap',512)),len(available),int((.75 if fallback else .9)*n));assert budget>=1;os.sched_setaffinity(0,available[:budget]);per=max(1,budget//2)
 reserve=max(.05*psutil.virtual_memory().total,32*1024**3)
 assert psutil.virtual_memory().available>.15*psutil.virtual_memory().total+9*1024**3
 assert psutil.disk_usage(O).free>500*1024**3,'check shared free space for new S2 native intermediates'
 resource.setrlimit(resource.RLIMIT_NOFILE,(65536,resource.getrlimit(resource.RLIMIT_NOFILE)[1]))
 sys.path.insert(0,'__CA_REFERENCES__/CA8_PUBLIC_THRESHOLD_AUDIT_20261206/dependencies');import duckdb,pandas as pd
 duckdb.default_connection().execute('SET threads=1')
 c=duckdb.connect(config={'threads':budget});c.execute("SET memory_limit='6GiB'")
 allmeta=c.read_parquet(str(D/'environment_quality_GUNC.parquet')).fetchdf();meta=allmeta[allmeta['retained_for_taxonomy_ANI']].copy()
 assert len(meta)>0 and not meta['mag_key'].duplicated().any()
 saved_ranks,rank_path=load_catalog_ranks(c,allmeta)
 pending=meta[meta['mag_key'].map(lambda key:'g__' not in saved_ranks[key])].copy()
 anidir=D/'ANI95'
 assert not policy['GUNC_new_runs'] and len(meta)==162597
 newtax={}
 commands={'source':'__CA_CATALOGUE__/manifests','new_native_GUNC_GTDB_skani':False,'evidence':str(anidir/'MAGdb_observed_links.parquet')}
 method={'utc':now(),'catalog_rank_input':rank_path,'environment_input_MAGs':len(allmeta),'CheckM2_MAGs':len(meta),'MAGs_missing_catalog_genus':len(pending),
  'taxonomy_policy':'reuse catalog GTDB, preserve unknown. Target unresolved representatives before genus conditioned analysis.',
  'ANI_policy':'approximate components from released dRep representatives, observed skani residual pairs ANI>=95 with bilateral AF>=30, plus identical FASTA SHA256. Not global all-vs-all.',
  'representative_policy':'highest completeness -5*contamination +0.5*log10(N50); ties by mag_key; independent 90/5 components',
  'window_policy':'strict +/-10 ORFs on both sides','CPU_budget':budget}
 meta['genus']=meta['mag_key'].map(lambda k:saved_ranks[k].get('g__'))
 meta['phylum']=meta['mag_key'].map(lambda k:saved_ranks[k].get('p__'))
 meta['taxonomy_for_analysis']=meta['taxonomy_gtdb']
 meta['taxonomy_source']=meta['genus'].map(lambda x:'existing_catalog_GTDB_release_unspecified' if pd.notna(x) else 'unresolved_catalog_pending_targeted')
 # Sparse graph clustering. All genomes, including isolated nodes, get a cluster.
 keys=list(meta['mag_key']);index={m:i for i,m in enumerate(keys)};parent=list(range(len(keys)));size=[1]*len(keys)
 parent90=list(range(len(keys)));size90=[1]*len(keys);is90=dict(zip(meta['mag_key'],meta['quality_90_5']))
 def find(x,roots=parent):
  while roots[x]!=x:roots[x]=roots[roots[x]];x=roots[x]
  return x
 def union(a,b,roots=parent,sizes=size):
  a=find(a,roots);b=find(b,roots)
  if a!=b:
   if sizes[a]<sizes[b]:a,b=b,a
   roots[b]=a;sizes[a]+=sizes[b]
 links=c.read_parquet(str(anidir/'MAGdb_observed_links.parquet')).fetchall()
 pair_count=len(links);edge_count=0
 for a,b,skani,identical in links:
  assert a!=b and (skani or identical)
  union(index[a],index[b]);edge_count+=int(skani)
  if is90[a] and is90[b]:union(index[a],index[b],parent90,size90)
 members=defaultdict(list)
 for key,i in index.items():members[find(i)].append(key)
 cluster={};cluster_size={}
 for group in members.values():
  label='ANI95_'+min(group)
  for key in group:cluster[key]=label;cluster_size[key]=len(group)
 meta['species_cluster']=meta['mag_key'].map(cluster);meta['species_cluster_size']=meta['mag_key'].map(cluster_size)
 members90=defaultdict(list)
 for key,i in index.items():
  if is90[key]:members90[find(i,parent90)].append(key)
 cluster90={};cluster_size90={}
 for group in members90.values():
  for key in group:cluster90[key]='ANI95_Q90_'+min(group);cluster_size90[key]=len(group)
 meta['species_cluster_sensitivity90_5']=meta['mag_key'].map(cluster90);meta['species_cluster_size_sensitivity90_5']=meta['mag_key'].map(cluster_size90)
 order=meta.sort_values(['species_cluster','representative_quality_score','mag_key'],ascending=[True,False,True])
 main=set(order.drop_duplicates('species_cluster')['mag_key'])
 sens_order=meta[meta['quality_90_5']].sort_values(['species_cluster_sensitivity90_5','representative_quality_score','mag_key'],ascending=[True,False,True])
 sens=set(sens_order.drop_duplicates('species_cluster_sensitivity90_5')['mag_key'])
 meta['representative_main70_5']=meta['mag_key'].isin(main);meta['representative_sensitivity90_5']=meta['mag_key'].isin(sens)
 meta['taxonomy_resolved_genus_phylum']=meta['genus'].notna()&meta['phylum'].notna()
 meta.to_csv(D/'ANI_species_cluster_members.tsv',sep='\t',index=False)
 c.register('post_gunc_species',meta)
 c.execute('COPY post_gunc_species TO ? (FORMAT PARQUET,COMPRESSION ZSTD)',[str(D/'MAG_quality_taxonomy_species.parquet')])
 # MAG-only native work is complete independently of the S1 tree.
 atomic(D/'MAG_FILTERS_DONE.json',{'utc':now(),'environment_MAGs':len(allmeta),'CheckM2_MAGs':len(meta),'main_representative_MAGs':len(main),'sensitivity_representative_MAGs':len(sens),'species_clusters':int(meta['species_cluster'].nunique()),'genera':int(meta['genus'].nunique()),'phyla':int(meta['phylum'].nunique()),'commands':commands,'S1_not_required_for_MAG_filtering':True,'single_S2_QA_pending':True})
 # Only joining FINAL anchors to the accepted MAG set waits for S1.
 while not (O/'s1_anchors/STEP1_GATE.json').exists():
  atomic(D/'FINAL_ANCHOR_JOIN_WAIT.json',{'utc':now(),'all_four_MAG_native_components_complete':True,'reason':'only final anchor/window assembly waits for S1; MAG filtering was independent'})
  time.sleep(30)
 assert json.loads((O/'s1_anchors/STEP1_GATE.json').read_text())['pass']
 # Join the original coordinate/window evidence, without rebuilding it.
 sources=list(csv.DictReader((O/'s1_anchors/ENVIRONMENT_INPUT_SOURCES.tsv').open(),delimiter='\t'))
 # Reuse the S2 projection of original side counts when available. The
 # representative and quality conditions below are still evaluated only here.
 side_dir=D/'window_side_counts'
 side_file=side_dir/'available_ORFs.parquet'
 if side_file.exists():
  info=json.loads((side_dir/'READ_PROGRESS.json').read_text())
  assert info['sources_processed']==len(sources)==info['sources']
  assert info['result']==str(side_file) and info['bytes']==side_file.stat().st_size
  c.read_parquet(str(side_file)).create_view('windows')
  assert c.execute("SELECT count(*) FROM windows").fetchone()[0]==info['all_S1_layers']
  assert not c.execute('SELECT 1 FROM read_parquet(?) a ANTI JOIN windows w USING(locus_id,mag_key) LIMIT 1',[str(O/'s1_anchors/s1_anchor_layers.parquet')]).fetchone(), 'S1 locus/MAG missing from saved window side counts'
  method['window_count_input']=str(side_file)
 else:
  c.read_parquet([str(Path(r['broad_locus_parquet']).with_name('CA_context_window10_anchor.parquet')) for r in sources]).create_view('windows')
  method['window_count_input']='original shard files'
 atomic(D/'S2_TAXONOMY_ANI_METHOD.json',method)
 c.read_parquet(str(O/'s1_anchors/s1_anchor_layers.parquet')).create_view('S1_layers')
 c.read_parquet(str(O/'source_metadata/study_identifiers_v2/MAG_registered_project_overlay.parquet')).create_view('registered_source_metadata')
 source_fields=['study_id','study_name','source_catalogue','source_catalogue_name','study_project_evidence_route','study_registration_status','assembly_and_run_project_disagreement']
 original_columns={r[0] for r in c.execute('DESCRIBE S1_layers').fetchall()};replace=[name for name in source_fields if name in original_columns]
 layer_projection='a.*'+(' EXCLUDE('+','.join(replace)+')' if replace else '')
 project_projection=','.join('p.'+name for name in source_fields)
 c.execute('''CREATE TABLE filtered_anchor_windows AS SELECT '''+layer_projection+','+project_projection+''',m.species_cluster,m.species_cluster_size,m.species_cluster_sensitivity90_5,m.species_cluster_size_sensitivity90_5,m.genus,m.phylum,m.taxonomy_source,m.taxonomy_resolved_genus_phylum,
 m.completeness,m.contamination,m.n50,m.representative_quality_score,m.representative_main70_5,m.representative_sensitivity90_5,
 try_cast(w.available_left_n AS INTEGER) available_left_n,try_cast(w.available_right_n AS INTEGER) available_right_n,
 coalesce(try_cast(w.available_left_n AS INTEGER)>=10 AND try_cast(w.available_right_n AS INTEGER)>=10,false) full_window_both_sides,
 a.anchor_tier='strict_main' AND coalesce(m.representative_main70_5,false) AND coalesce(try_cast(w.available_left_n AS INTEGER)>=10 AND try_cast(w.available_right_n AS INTEGER)>=10,false) main_window_eligible,
 a.anchor_tier='strict_main' AND coalesce(m.representative_sensitivity90_5,false) AND coalesce(try_cast(w.available_left_n AS INTEGER)>=10 AND try_cast(w.available_right_n AS INTEGER)>=10,false) sensitivity_window_eligible
 FROM S1_layers a LEFT JOIN post_gunc_species m USING(mag_key) LEFT JOIN registered_source_metadata p ON p.mag_key=a.mag_key LEFT JOIN windows w ON a.locus_id=w.locus_id ''')
 c.execute('COPY filtered_anchor_windows TO ? (FORMAT PARQUET,COMPRESSION ZSTD)',[str(D/'S2_anchor_windows.parquet')])
 before=c.execute('SELECT count(*) FROM S1_layers').fetchone()[0];after=c.execute('SELECT count(*) FROM filtered_anchor_windows').fetchone()[0];assert before==after,'window join must not duplicate or lose S1 loci'
 window_counts=c.execute('SELECT CA_class,CA_model_subclass,count(*) FILTER(WHERE main_window_eligible),count(*) FILTER(WHERE sensitivity_window_eligible) FROM filtered_anchor_windows GROUP BY 1,2 ORDER BY 1,2').fetchall()
 window_population=c.execute('''SELECT count(*) FILTER(WHERE anchor_tier='strict_main' AND representative_main70_5),
 count(*) FILTER(WHERE main_window_eligible),count(DISTINCT mag_key) FILTER(WHERE main_window_eligible),
 count(*) FILTER(WHERE anchor_tier='strict_main' AND representative_sensitivity90_5),
 count(*) FILTER(WHERE sensitivity_window_eligible),count(DISTINCT mag_key) FILTER(WHERE sensitivity_window_eligible)
 FROM filtered_anchor_windows''').fetchone()
 def cohort_counts(df,cluster_col='species_cluster'):return {'MAGs':len(df),'species_clusters':int(df[cluster_col].nunique()),'genera':int(df['genus'].nunique()),'phyla':int(df['phylum'].nunique()),'unresolved_genus_phylum':int((~df['taxonomy_resolved_genus_phylum']).sum())}
 def catalog_taxon_counts(df):
  values=[saved_ranks[key] for key in df['mag_key']]
  return {'MAGs':len(df),'catalog_genera':len({r['g__'] for r in values if 'g__' in r}),'catalog_phyla':len({r['p__'] for r in values if 'p__' in r}),
   'missing_catalog_genus_MAGs':sum('g__' not in r for r in values),'species_clusters':'not yet assigned at this filtering stage'}
 result={'utc':now(),'all_CheckM2':cohort_counts(meta),'main_representatives70_5':cohort_counts(meta[meta['representative_main70_5']]),
  'sensitivity_representatives90_5':cohort_counts(meta[meta['representative_sensitivity90_5']],'species_cluster_sensitivity90_5'),'representative_union_MAGs':len(main|sens),
  'unique_measured_or_identical_pairs':pair_count,'ANI95_bilateral_AF30_edges':edge_count,'native_new_GTDB_classified_rows':len(newtax),
  'anchor_layer_rows_preserved':after,'window_count_columns':['CA_class','CA_model_subclass','main_complete_windows','sensitivity_complete_windows'],'window_counts':window_counts,
  'filter_trace':{'before_quality':catalog_taxon_counts(allmeta),'after_CheckM2_70_5':catalog_taxon_counts(allmeta[allmeta['quality_70_5']]),'after_release_reuse':catalog_taxon_counts(meta),
   'after_CheckM2_90_5':catalog_taxon_counts(allmeta[allmeta['quality_90_5']]),
   'after_release_reuse_90_5':catalog_taxon_counts(meta[meta['quality_90_5']]),
   'removed_by_quality90_5':len(allmeta)-int(allmeta['quality_90_5'].sum()),
   'removed_by_GUNC_90_5':int(allmeta['quality_90_5'].sum())-int(meta['quality_90_5'].sum()),
   'MAG_reduction_by_sensitivity95ANI_representative_selection':int(meta['quality_90_5'].sum())-len(sens),
   'removed_by_quality70_5':len(allmeta)-int(allmeta['quality_70_5'].sum()),'removed_by_GUNC':int(allmeta['quality_70_5'].sum())-len(meta),
   'removed_by_missing_taxonomy':0,'MAG_reduction_by_main95ANI_representative_selection':len(meta)-len(main)},
  'window_completeness':dict(zip(['main_rep_strict_windows_before_edge_filter','main_complete_strict_windows','main_MAGs_with_complete_strict_window','sens_rep_strict_windows_before_edge_filter','sens_complete_strict_windows','sens_MAGs_with_complete_strict_window'],window_population)),
  'unresolved_taxonomy_policy':'no genus/phylum invented; explicit flags remain for downstream genus-conditioned analysis decisions',
  'commands':commands,'method_file':str(D/'S2_TAXONOMY_ANI_METHOD.json'),'independent_single_S2_QA_and_sensitivity_enrichment_complete':False}
 atomic(D/'TAXONOMY_ANI_WINDOW_SUMMARY.json',result);print(json.dumps(result),flush=True)

if __name__=='__main__':main()
