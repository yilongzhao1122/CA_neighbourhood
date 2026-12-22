"""Reuse accepted literal-origin/registration assets for all environment MAGs.
No network, no sequence inference, no old QA rerun or origin transfer.
Raw catalogue labels remain separate from actual registered project groups.
"""
from pathlib import Path
import json,os,sys,traceback
from novel_stage_runtime import O,now,atomic,resources
R=O.parent;D=O/'source_metadata/study_identifiers_v1'
S=R/'00_inventory/direct_public_source_accession_selection_v1'
N=R/'00_inventory/declared_NCBI_assembly_metadata_v1'
NQ=R/'00_inventory/declared_NCBI_assembly_metadata_independent_QA_v1'
U=R/'00_inventory/declared_SRA_runs_ENA_resolution_v2'
UQ=R/'00_inventory/declared_SRA_runs_ENA_independent_QA_v5'


def main():
 assert not (D/'SOURCE_METADATA_SUMMARY.json').exists(),'reuse completed source metadata component; no duplicate old lookups'
 assert os.access(O,os.W_OK);D.mkdir(parents=True,exist_ok=True);runtime=resources(16)
 receipts={key:json.loads((folder/'FINAL_RECEIPT.json').read_text()) for key,folder in [('selection',S),('NCBI',N),('NCBI_QA',NQ),('ENA',U),('ENA_QA',UQ)]}
 assert receipts['selection']['accepted_as_frozen_query_selection'] and receipts['selection']['selection_is_CA_blind']
 assert not any(receipts['selection']['QA_error_counts'].values())
 assert receipts['NCBI']['accepted'] and receipts['NCBI_QA']['accepted'] and receipts['NCBI_QA']['all_batch_QA_errors_zero']
 assert receipts['NCBI']['mapping_SHA256']==receipts['NCBI_QA']['source_mapping_SHA256'] and receipts['NCBI']['Parquet_SHA256']==receipts['NCBI_QA']['source_Parquet_SHA256']
 assert receipts['ENA']['accepted'] and receipts['ENA_QA']['accepted'] and not any(receipts['ENA_QA']['QA_error_counts'].values())
 assert receipts['ENA']['mapping_SHA256']==receipts['ENA_QA']['source_mapping_SHA256']
 scratch=O/'tmp/registered_study_sources';scratch.mkdir(parents=True,exist_ok=True)
 sys.path.insert(0,'__CA_REFERENCES__/CA8_PUBLIC_THRESHOLD_AUDIT_20261206/dependencies');import duckdb
 c=duckdb.connect();c.execute('SET threads='+str(min(16,runtime['CPU_budget'])));c.execute("SET memory_limit='8GiB'");c.execute('SET temp_directory=?',[str(scratch)])
 inputs={'registry':R/'01_anchor_registry/full_release_ORF_source_registry_v1/MAG_ORF_source_registry.parquet',
         'assembly_origins':S/'declared_direct_assembly_relations.parquet','run_origins':S/'declared_direct_run_relations.parquet',
         'NCBI_exact_registration':N/'NCBI_exact_assembly_registration_mapping.parquet','ENA_exact_registration':U/'ENA_run_project_sample_mapping.tsv'}
 for name,path in inputs.items():
  if path.suffix=='.parquet':c.read_parquet(str(path)).create_view(name)
  else:c.read_csv(str(path),delimiter='\t',header=True,all_varchar=True).create_view(name)
 c.execute("CREATE TEMP TABLE env AS SELECT mag_key,genome_id,study_id source_catalogue,study_name source_catalogue_name FROM registry WHERE old_scope='include'")
 assert c.execute('SELECT count(*),count(DISTINCT mag_key),count(DISTINCT genome_id) FROM env').fetchone()==(216744,216744,216744)
 c.execute('''CREATE TEMP TABLE assembly_evidence AS SELECT e.*,a.source_field,a.assembly_accession,n.assembly_accession exact_returned_accession,
  nullif(trim(n.BioProject_primary),'') primary_assembly_project,nullif(trim(n.BioSample_primary),'') primary_assembly_sample,
  n.assembly_status,n.exact_requested_version_record,n.raw_response_path,n.raw_report_index
  FROM env e JOIN assembly_origins a USING(genome_id) LEFT JOIN NCBI_exact_registration n USING(assembly_accession)''')
 c.execute('''CREATE TEMP TABLE run_evidence AS SELECT e.*,u.source_field,u.run_accession,v.run_accession exact_returned_run,
  nullif(trim(v.study_accession),'') primary_run_project,v.secondary_study_accession,v.sample_accession,v.secondary_sample_accession,v.experiment_accession
  FROM env e JOIN run_origins u USING(genome_id) LEFT JOIN ENA_exact_registration v USING(run_accession)''')
 assert c.execute("SELECT count(*) FROM assembly_evidence WHERE exact_returned_accession IS NOT NULL AND (assembly_accession<>exact_returned_accession OR lower(exact_requested_version_record)<>'true')").fetchone()[0]==0
 for table,field in [('assembly_evidence','primary_assembly_project'),('run_evidence','primary_run_project')]:
  assert c.execute("SELECT count(*) FROM "+table+" WHERE "+field+" IS NOT NULL AND NOT regexp_full_match("+field+",'PRJ[A-Z]{2}[0-9]+')").fetchone()[0]==0,'unexpected registered project syntax; inspect raw source, do not invent IDs'
 c.execute('''CREATE TEMP TABLE a AS SELECT mag_key,
  list(DISTINCT assembly_accession ORDER BY assembly_accession) assembly_accessions,
  list(DISTINCT primary_assembly_project ORDER BY primary_assembly_project) FILTER(WHERE primary_assembly_project IS NOT NULL) assembly_projects,
  list(DISTINCT assembly_status ORDER BY assembly_status) FILTER(WHERE assembly_status IS NOT NULL) assembly_statuses,
  count(DISTINCT assembly_accession) declared_assembly_count,count(DISTINCT exact_returned_accession) exact_assembly_records
  FROM assembly_evidence GROUP BY 1''')
 c.execute('''CREATE TEMP TABLE u AS SELECT mag_key,
  list(DISTINCT run_accession ORDER BY run_accession) run_accessions,
  list(DISTINCT primary_run_project ORDER BY primary_run_project) FILTER(WHERE primary_run_project IS NOT NULL) run_projects,
  count(DISTINCT run_accession) declared_run_count,count(DISTINCT exact_returned_run) exact_run_records
  FROM run_evidence GROUP BY 1''')
 c.execute('''CREATE TEMP TABLE merged AS SELECT e.*,
  coalesce(a.assembly_accessions,[]::VARCHAR[]) assembly_accessions,coalesce(a.assembly_projects,[]::VARCHAR[]) assembly_projects,
  coalesce(a.assembly_statuses,[]::VARCHAR[]) assembly_statuses,coalesce(a.declared_assembly_count,0) declared_assembly_count,coalesce(a.exact_assembly_records,0) exact_assembly_records,
  coalesce(u.run_accessions,[]::VARCHAR[]) run_accessions,coalesce(u.run_projects,[]::VARCHAR[]) run_projects,
  coalesce(u.declared_run_count,0) declared_run_count,coalesce(u.exact_run_records,0) exact_run_records
  FROM env e LEFT JOIN a USING(mag_key) LEFT JOIN u USING(mag_key)''')
 c.execute('''CREATE TEMP TABLE chosen AS SELECT *,
  CASE WHEN len(run_projects)=1 THEN run_projects[1]
       WHEN len(run_projects)=0 AND len(assembly_projects)=1 THEN assembly_projects[1] ELSE NULL END study_id,
  CASE WHEN len(run_projects)=1 THEN 'direct_sequencing_run_primary_project'
       WHEN len(run_projects)=0 AND len(assembly_projects)=1 THEN 'exact_assembly_primary_project_fallback'
       ELSE 'unresolved' END study_project_evidence_route,
  CASE WHEN len(run_projects)=1 AND len(assembly_projects)>0 THEN NOT list_has_all(assembly_projects,run_projects) OR len(assembly_projects)>1 ELSE false END assembly_and_run_project_disagreement,
  CASE WHEN len(run_projects)>1 THEN 'unresolved_multiple_run_projects'
       WHEN len(run_projects)=1 THEN 'resolved_run_project'
       WHEN len(assembly_projects)>1 THEN 'unresolved_multiple_assembly_projects'
       WHEN len(assembly_projects)=1 THEN 'resolved_assembly_project'
       WHEN declared_assembly_count+declared_run_count=0 THEN 'unresolved_no_direct_origin_identifier'
       WHEN exact_assembly_records+exact_run_records=0 THEN 'unresolved_no_exact_registration_returned'
       ELSE 'unresolved_returned_without_primary_project' END study_registration_status
  FROM merged''')
 c.execute('''CREATE TEMP TABLE final AS SELECT mag_key,genome_id,source_catalogue,source_catalogue_name,study_id,
  CASE WHEN study_id IS NOT NULL THEN 'Registered source project '||study_id ELSE NULL END study_name,
  study_project_evidence_route,study_registration_status,assembly_and_run_project_disagreement,
  to_json(assembly_accessions) declared_assembly_accessions_JSON,to_json(run_accessions) declared_run_accessions_JSON,
  to_json(assembly_projects) exact_assembly_primary_projects_JSON,to_json(run_projects) exact_run_primary_projects_JSON,to_json(assembly_statuses) exact_assembly_statuses_JSON,
  declared_assembly_count,exact_assembly_records,declared_run_count,exact_run_records
  FROM chosen ORDER BY mag_key''')
 assert c.execute('SELECT count(*),count(DISTINCT mag_key),count(DISTINCT genome_id) FROM final').fetchone()==(216744,216744,216744)
 assert c.execute('SELECT count(*) FROM (SELECT mag_key,genome_id,source_catalogue,source_catalogue_name FROM final EXCEPT SELECT * FROM env)').fetchone()[0]==0
 output={'MAG_registered_project_overlay.parquet':'final','exact_assembly_project_relations.parquet':'assembly_evidence','exact_run_project_relations.parquet':'run_evidence'}
 for name,table in output.items():c.execute('COPY '+table+' TO ? (FORMAT PARQUET,COMPRESSION ZSTD)',[str(D/name)])
 rows=c.execute('SELECT source_catalogue,count(*) MAGs,count(study_id) project_resolved_MAGs,count(DISTINCT study_id) registered_project_groups FROM final GROUP BY 1 ORDER BY 1').fetchdf().to_dict('records')
 status=dict(c.execute('SELECT study_registration_status,count(*) FROM final GROUP BY 1').fetchall())
 known,groups=c.execute('SELECT count(study_id),count(DISTINCT study_id) FROM final').fetchone()
 conflicts=c.execute('SELECT count(*) FROM final WHERE assembly_and_run_project_disagreement').fetchone()[0]
 summary={'utc':now(),'scope':'all216744 pre-quality environment MAG source records; metadata only, not S2/S4 scientific acceptance',
  'source_metadata_component_complete':True,'environment_MAG_records':216744,'resolved_registered_project_MAGs':known,'unresolved_registered_project_MAGs':216744-known,
  'resolved_coverage_percent':100*known/216744,'registered_project_groups':groups,'counts_by_source_catalogue':rows,'registration_status_counts':status,
  'assembly_and_run_primary_project_disagreement_MAGs':conflicts,
  'study_definition':'registered source project: one explicit sequencing-run primary BioProject preferred; if no resolved run project, one exact-version assembly primary BioProject; multiple same-layer projects remain unresolved',
  'different_origin_layers':'assembly-registration and sequencing-registration can differ; retain both and flag, never impute one into the other',
  'raw_source_catalogue_labels_preserved':True,'original_scope_or_quality_or_ANI_selection_not_changed':True,'unknown_project_not_filled_from_catalogue_species_cluster_or_other_MAG':True,
  'independent_studies_or_sampling_proven':False,'registered_project_group_does_not_guarantee_independent_study':True,
  'data_origin_reuse':{key:{'path':str(folder/'FINAL_RECEIPT.json'),'accepted':True} for key,folder in [('selection',S),('NCBI',N),('NCBI_QA',NQ),('ENA',U),('ENA_QA',UQ)]},
  'old_producer_independent_QA_pending_flags_superseded_only_by_later_accepted_matching_QA_receipts':True,
  'input_paths':{k:str(v) for k,v in inputs.items()},'output_paths':{name:str(D/name)for name in output},
  'output_rows':{name:c.execute('SELECT count(*) FROM '+table).fetchone()[0] for name,table in output.items()},
  'new_network_registration_or_sequence_requests':0,'old_asset_hash_recomputations':0,'old_source_QA_or_native_calculations_repeated':False,
  'single_S2_scientific_QA_will_audit_sampled_joined_metadata':True,'new_separate_scientific_QA_created':False,
  'runtime':{**runtime,'metadata_only_DuckDB_threads':min(16,runtime['CPU_budget']),'same_live_IQtree_threads_unchanged':64}}
 c.close();atomic(D/'SOURCE_METADATA_SUMMARY.json',summary)
 print(json.dumps({k:summary[k] for k in ['source_metadata_component_complete','environment_MAG_records','resolved_registered_project_MAGs','unresolved_registered_project_MAGs','registered_project_groups','resolved_coverage_percent','assembly_and_run_primary_project_disagreement_MAGs','registration_status_counts']}))


if __name__=='__main__':
 try:main()
 except Exception:
  if D.exists():(D/'FAILURE.txt').write_text(traceback.format_exc())
  raise
