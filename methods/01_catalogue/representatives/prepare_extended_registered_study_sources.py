"""Add completed direct SPIRE origin registration to the immutable v1 overlay.

No old registration or biological calculation is repeated. The existing
resolved population is unchanged; full original environmental scope remains.
"""
from pathlib import Path
import hashlib, json, os, sys
from novel_stage_runtime import O, now, atomic, resources
from resolve_spire_origin_registrations import typed_identifier

V1 = O / 'source_metadata/study_identifiers_v1'
D = O / 'source_metadata/spire_native_origin_v1'
E = D / 'ena_registration'
V2 = O / 'source_metadata/study_identifiers_v2'


def main():
    assert not (V2 / 'SOURCE_METADATA_SUMMARY.json').exists(), 'reuse completed extended overlay'
    assert not (O / 's2_mags/environment_quality_input.parquet').exists(), 'S2 already started: use metadata-only rejoin, never restart biology'
    source = json.loads((D / 'SOURCE_ORIGIN_SUMMARY.json').read_text())
    registration = json.loads((E / 'REGISTRATION_SUMMARY.json').read_text())
    assert source['component_complete'] and registration['component_complete']
    assert not source['S2_or_S4_inputs_changed'] and not registration['existing_S2_or_S4_source_inputs_changed']
    runtime = resources(8)
    V2.mkdir(parents=True, exist_ok=True)
    sys.path.insert(0, '__CA_REFERENCES__/CA8_PUBLIC_THRESHOLD_AUDIT_20261206/dependencies')
    import duckdb
    c = duckdb.connect()
    c.execute('SET threads=8'); c.execute("SET memory_limit='4GiB'")
    c.read_parquet(str(V1 / 'MAG_registered_project_overlay.parquet')).create_view('base')
    origins = c.read_parquet(str(D / 'MAG_direct_SPIRE_sample_origins.parquet')).df()
    origins['requested_field'] = [typed_identifier(x) for x in origins.derived_from_sample]
    c.register('origins', origins)
    c.read_parquet(str(E / 'ENA_origin_registration_status.parquet')).create_view('native_registration')
    c.execute('''CREATE TEMP TABLE extension AS SELECT a.*,
      r.registered_project,r.primary_projects_JSON,
      CASE WHEN NOT a.origin_record_returned THEN 'official_genome_ID_not_returned'
           WHEN a.requested_field IS NULL THEN 'unsupported_or_missing_literal_source_identifier'
           ELSE r.registration_status END registration_status
      FROM origins a LEFT JOIN native_registration r
      ON r.requested_identifier=a.derived_from_sample AND r.requested_field=a.requested_field''')
    assert c.execute('SELECT count(*),count(DISTINCT mag_key) FROM extension').fetchone() == (len(origins), len(origins))
    assert c.execute("SELECT count(*) FROM extension e LEFT JOIN base b USING(mag_key,genome_id) WHERE b.mag_key IS NULL OR b.study_id IS NOT NULL OR b.source_catalogue<>'spire_2024'").fetchone()[0] == 0
    assert c.execute("SELECT count(*) FROM extension e JOIN base b USING(mag_key,genome_id) WHERE e.registered_project IS NOT NULL AND json_array_length(b.exact_run_primary_projects_JSON)>1").fetchone()[0] == 0, 'do not override multiple declared sequencing projects with a provider origin'
    assert c.execute('SELECT count(*) FROM extension WHERE registration_status IS NULL').fetchone()[0] == 0
    assert c.execute("SELECT count(*) FROM extension WHERE registered_project IS NOT NULL AND registration_status<>'resolved_unique_primary_project'").fetchone()[0] == 0
    c.execute('''CREATE TEMP TABLE final AS SELECT b.* EXCLUDE(study_id,study_name,study_project_evidence_route,study_registration_status),
      coalesce(e.registered_project,b.study_id) study_id,
      CASE WHEN e.registered_project IS NOT NULL THEN 'Registered source project '||e.registered_project ELSE b.study_name END study_name,
      CASE WHEN e.registered_project IS NOT NULL THEN 'direct_SPIRE_origin_unique_sequencing_project' ELSE b.study_project_evidence_route END study_project_evidence_route,
      CASE WHEN e.registered_project IS NOT NULL THEN 'resolved_SPIRE_origin_project'
           WHEN e.mag_key IS NOT NULL THEN 'unresolved_SPIRE_origin_'||e.registration_status ELSE b.study_registration_status END study_registration_status,
      e.source_genome_id direct_SPIRE_source_genome_id,e.derived_from_sample direct_SPIRE_source_identifier,
      e.requested_field direct_SPIRE_lookup_field,e.origin_record_returned direct_SPIRE_origin_returned,
      e.primary_projects_JSON direct_SPIRE_primary_projects_JSON,e.registration_status direct_origin_registration_status
      FROM base b LEFT JOIN extension e USING(mag_key,genome_id) ORDER BY b.mag_key''')
    assert c.execute('SELECT count(*),count(DISTINCT mag_key),count(DISTINCT genome_id) FROM final').fetchone() == (216744,216744,216744)
    cols = [r[0] for r in c.execute('DESCRIBE base').fetchall()]
    # Every original field of every previously resolved record must be unchanged.
    comparison = ','.join('"'+name+'"' for name in cols)
    assert c.execute('SELECT count(*) FROM (SELECT '+comparison+' FROM final WHERE mag_key IN (SELECT mag_key FROM base WHERE study_id IS NOT NULL) EXCEPT SELECT '+comparison+' FROM base WHERE study_id IS NOT NULL)').fetchone()[0] == 0
    assert c.execute("SELECT count(*) FROM final WHERE study_id IS NOT NULL AND NOT regexp_full_match(study_id,'PRJ[A-Z]{2}[0-9]+')").fetchone()[0] == 0
    path = V2 / 'MAG_registered_project_overlay.parquet'
    c.execute('COPY final TO ? (FORMAT PARQUET,COMPRESSION ZSTD)', [str(path)])
    known, groups = c.execute('SELECT count(study_id),count(DISTINCT study_id) FROM final').fetchone()
    added = c.execute("SELECT count(*) FROM final WHERE study_registration_status='resolved_SPIRE_origin_project'").fetchone()[0]
    previous = json.loads((V1 / 'SOURCE_METADATA_SUMMARY.json').read_text())
    assert known == previous['resolved_registered_project_MAGs'] + added
    summary = {**previous, 'utc': now(), 'source_metadata_component_complete': True,
        'component_version': 'study_identifiers_v2', 'previous_component': str(V1 / 'SOURCE_METADATA_SUMMARY.json'),
        'resolved_registered_project_MAGs': known, 'unresolved_registered_project_MAGs': 216744-known,
        'resolved_coverage_percent': 100*known/216744, 'registered_project_groups': groups,
        'new_SPIRE_origin_resolved_MAGs': added,
        'counts_by_source_catalogue': c.execute('SELECT source_catalogue,count(*) MAGs,count(study_id) project_resolved_MAGs,count(DISTINCT study_id) registered_project_groups FROM final GROUP BY 1 ORDER BY 1').fetchdf().to_dict('records'),
        'registration_status_counts': dict(c.execute('SELECT study_registration_status,count(*) FROM final GROUP BY 1').fetchall()),
        'study_definition': previous['study_definition']+'; previously unresolved SPIRE only: direct official origin identifier -> all native matching runs have exactly one complete valid primary project',
        'input_paths': {**previous['input_paths'], 'previous_overlay': str(V1 / 'MAG_registered_project_overlay.parquet'),
            'SPIRE_direct_origins': source['direct_origin_mapping'], 'SPIRE_registration_summary': str(E / 'REGISTRATION_SUMMARY.json'),
            'SPIRE_identifier_status': str(E / 'ENA_origin_registration_status.parquet'),
            'SPIRE_native_relations': str(E / 'ENA_direct_origin_registration_relations.parquet')},
        'output_paths': {'MAG_registered_project_overlay.parquet': str(path),
            'reused_exact_assembly_project_relations.parquet': str(V1 / 'exact_assembly_project_relations.parquet'),
            'reused_exact_run_project_relations.parquet': str(V1 / 'exact_run_project_relations.parquet')},
        'output_rows': {'MAG_registered_project_overlay.parquet': 216744},
        'final_overlay_SHA256': hashlib.file_digest(path.open('rb'), 'sha256').hexdigest(),
        'previously_resolved_records_all_original_fields_unchanged': True,
        'old_native_scans_or_registration_requests_repeated': False,
        'new_network_registration_requests_scope': 'exact typed official SPIRE sources of previously unresolved environmental MAGs only',
        'actual_new_native_request_batches': registration['completed_native_request_batches'],
        'pipeline_inputs_activated': False,
        'single_S2_scientific_QA_will_audit_sampled_joined_metadata': True,
        'runtime': {k:v for k,v in runtime.items() if k!='CPU_affinity'}}
    # Override inherited v1 network counter: its zero applies only to the old component.
    summary.pop('new_network_registration_or_sequence_requests', None)
    c.close(); atomic(V2 / 'SOURCE_METADATA_SUMMARY.json', summary)
    print(json.dumps({k:summary[k] for k in ['component_version','resolved_registered_project_MAGs',
        'unresolved_registered_project_MAGs','registered_project_groups','new_SPIRE_origin_resolved_MAGs','resolved_coverage_percent']}), flush=True)


if __name__ == '__main__': main()
