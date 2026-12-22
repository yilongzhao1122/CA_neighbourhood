"""Resolve only exact, already declared environmental SPIRE source identifiers.

Native ENA identifier fields only. Completed requests are immutable/reused;
there is no genome/annotation search and no source inference across MAGs.
"""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv, hashlib, io, json, os, re, sys, threading, time, urllib.parse, urllib.request
from novel_stage_runtime import O, now, atomic, resources

D = O / 'source_metadata/spire_native_origin_v1'
E = D / 'ena_registration'
FIELDS = ['run_accession', 'study_accession', 'secondary_study_accession',
          'sample_accession', 'secondary_sample_accession', 'experiment_accession']
PATTERNS = [('sample_accession', r'SAM(?:N|EA|D)[0-9]+'),
            ('secondary_sample_accession', r'[EDS]RS[0-9]+'),
            ('run_accession', r'[EDS]RR[0-9]+'),
            ('experiment_accession', r'[EDS]RX[0-9]+')]
PROJECT = re.compile(r'PRJ[A-Z]{2}[0-9]+')
RATE_LOCK = threading.Lock()
LAST_START = 0.0


def typed_identifier(value):
    # Whole literal only: local aliases, suffixes and lists are not guessed.
    if not isinstance(value, str): return None
    for field, pattern in PATTERNS:
        if re.fullmatch(pattern, value): return field
    return None


def tokens(value):
    return set(x.strip() for x in (value or '').split(';') if x.strip())


def parse_response(raw, requests):
    reader = csv.DictReader(io.StringIO(raw), delimiter='\t')
    assert reader.fieldnames == FIELDS, ('unexpected ENA header', reader.fieldnames)
    result = []
    for line in reader:
        assert set(line) == set(FIELDS) and None not in line
        assert re.fullmatch(r'[EDS]RR[0-9]+', line['run_accession']), line
        matching = [(field, ident) for field, ident in requests if ident in tokens(line[field])]
        assert matching, 'native response did not match any requested exact identifier'
        for field, ident in matching:
            result.append({'requested_field': field, 'requested_identifier': ident, **line})
    # Identical native rows can be returned through more than one lookup path.
    return [dict(zip(['requested_field', 'requested_identifier', *FIELDS], row))
            for row in sorted({tuple(r[k] for k in ['requested_field', 'requested_identifier', *FIELDS]) for r in result})]


def request_batch(item):
    global LAST_START
    number, requests = item
    folder = E / 'batches' / f'batch_{number:05d}'
    folder.mkdir(parents=True, exist_ok=True)
    query = ' OR '.join(f'{field}="{ident}"' for field, ident in requests)
    url = 'https://www.ebi.ac.uk/ena/portal/api/search?' + urllib.parse.urlencode({
        'result': 'read_run', 'query': query, 'fields': ','.join(FIELDS), 'format': 'tsv', 'limit': '0'})
    expected = {'requests': requests, 'url': url, 'fields': FIELDS, 'limit': 0}
    plan = folder / 'REQUEST.json'
    if plan.exists(): assert json.loads(plan.read_text()) == json.loads(json.dumps(expected))
    else: atomic(plan, expected)
    response_path = folder / 'native_identifier_response.tsv'
    done = folder / 'DONE.json'
    if done.exists():
        receipt = json.loads(done.read_text())
        raw = response_path.read_text()
        rows = parse_response(raw, requests)
        assert receipt['matched_identifier_run_rows'] == len(rows)
        return rows, receipt
    # A request only counts complete after native response parsing and atomic DONE.
    for attempt in range(1, 4):
        try:
            with RATE_LOCK:
                delay = max(0., .8 - (time.monotonic() - LAST_START))
                if delay: time.sleep(delay)
                LAST_START = time.monotonic()
            started = now()
            req = urllib.request.Request(url, headers={'User-Agent': 'CA-context-origin-metadata/1.0'})
            with urllib.request.urlopen(req, timeout=60) as response:
                assert response.status == 200
                raw_bytes = response.read()
                raw = raw_bytes.decode('utf-8-sig')
                http = {'status': response.status, 'url': response.geturl(),
                        'content_length': response.headers.get('Content-Length')}
            if http['content_length'] is not None: assert len(raw_bytes) == int(http['content_length'])
            rows = parse_response(raw, requests)
            pending = response_path.with_suffix('.pending')
            pending.write_bytes(raw_bytes)
            os.replace(pending, response_path)
            receipt = {'started_utc': started, 'completed_utc': now(), **http,
                       'response_bytes': len(raw_bytes), 'query_identifiers': len(requests),
                       'matched_identifier_run_rows': len(rows), 'attempt': attempt,
                       'response_fields_only': FIELDS, 'no_sequence_or_biological_attributes': True}
            atomic(done, receipt)
            print(json.dumps({'batch': number, 'done': True, 'identifiers': len(requests),
                              'relation_rows': len(rows)}), flush=True)
            return rows, receipt
        except Exception as exc:
            atomic(folder / f'ATTEMPT_{attempt}_ERROR.json', {'utc': now(), 'type': type(exc).__name__, 'message': str(exc)})
            if attempt == 3: raise
            time.sleep(2 ** attempt)


def main():
    assert not (E / 'REGISTRATION_SUMMARY.json').exists(), 'reuse completed registration component'
    origin_summary = json.loads((D / 'SOURCE_ORIGIN_SUMMARY.json').read_text())
    assert origin_summary['component_complete'] and origin_summary['outside_whitelist_rows_retained'] == 0
    runtime = resources(4)
    E.mkdir(parents=True, exist_ok=True)
    sys.path.insert(0, '__CA_REFERENCES__/CA8_PUBLIC_THRESHOLD_AUDIT_20261206/dependencies')
    import duckdb
    import pandas as pd
    c = duckdb.connect()
    c.execute('SET threads=8')
    c.execute("SET memory_limit='4GiB'")
    origins = c.read_parquet(str(D / 'MAG_direct_SPIRE_sample_origins.parquet')).df()
    requested = sorted({(typed_identifier(r.derived_from_sample), r.derived_from_sample)
                        for r in origins.itertuples() if r.origin_record_returned and typed_identifier(r.derived_from_sample)})
    pilot = json.loads((D / 'ena_registration_preflight/__CA_ACCESSION_001__.json').read_text())
    pilot_key = ('sample_accession', '__CA_ACCESSION_001__')
    assert pilot['requested_identifier'] == pilot_key[1] and pilot['query_limit'] == 0
    assert pilot['raw_HTTP_bytes_saved'] is False and pilot['normalized_native_fields_not_a_synthetic_fixture']
    assert pilot['native_response_identifier_fields'] == FIELDS
    pilot_rows = []
    if pilot_key in requested:
        out = io.StringIO()
        writer = csv.DictWriter(out, fieldnames=FIELDS, delimiter='\t', lineterminator='\n')
        writer.writeheader(); writer.writerows(pilot['rows'])
        pilot_rows = parse_response(out.getvalue(), [pilot_key])
    pending = [item for item in requested if item != pilot_key]
    batches = [(i + 1, pending[start:start + 40]) for i, start in enumerate(range(0, len(pending), 40))]
    plan = {'origin_mapping_SHA256': origin_summary['mapping_SHA256'], 'requested_identifiers': requested,
            'pilot_captured_fields_reused': pilot_key in requested, 'pilot_capture_is_not_raw_HTTP': True,
            'batch_identifiers': 40, 'concurrency': 2, 'minimum_request_start_interval_seconds': .8,
            'ENA_fields': FIELDS, 'limit': 0, 'batches': len(batches),
            'project_choice': 'all returned runs have a valid primary project and exactly one distinct primary BioProject; otherwise unresolved'}
    pp = E / 'REQUEST_PLAN.json'
    if pp.exists(): assert json.loads(pp.read_text()) == json.loads(json.dumps(plan))
    else: atomic(pp, plan)
    print(json.dumps({'started_utc': now(), 'unique_typed_identifiers': len(requested), 'batches': len(batches)}), flush=True)
    relations, receipts = list(pilot_rows), []
    with ThreadPoolExecutor(max_workers=2) as executor:
        for future in as_completed([executor.submit(request_batch, b) for b in batches]):
            rows, receipt = future.result()
            relations.extend(rows); receipts.append(receipt)
    by_id = {key: [] for key in requested}
    for row in relations: by_id[(row['requested_field'], row['requested_identifier'])].append(row)
    statuses = []
    for (field, ident), records in by_id.items():
        projects = sorted({r['study_accession'] for r in records if PROJECT.fullmatch(r['study_accession'] or '')})
        invalid = sum(not PROJECT.fullmatch(r['study_accession'] or '') for r in records)
        status = ('no_matching_native_runs_returned' if not records else
                  'returned_run_missing_or_invalid_primary_project' if invalid else
                  'multiple_primary_projects' if len(projects) != 1 else 'resolved_unique_primary_project')
        statuses.append({'requested_field': field, 'requested_identifier': ident,
                         'native_run_records': len(records), 'primary_projects_JSON': json.dumps(projects),
                         'missing_or_invalid_primary_rows': invalid, 'registration_status': status,
                         'registered_project': projects[0] if status == 'resolved_unique_primary_project' else None,
                         'evidence_capture': 'normalized_actual_preflight_fields' if (field, ident) == pilot_key else 'native_HTTP_identifier_TSV'})
    relation_df = pd.DataFrame(relations, columns=['requested_field', 'requested_identifier', *FIELDS])
    status_df = pd.DataFrame(statuses, columns=['requested_field', 'requested_identifier', 'native_run_records',
        'primary_projects_JSON', 'missing_or_invalid_primary_rows', 'registration_status', 'registered_project', 'evidence_capture'])
    outputs = {'ENA_direct_origin_registration_relations.parquet': relation_df,
               'ENA_origin_registration_status.parquet': status_df}
    for name, frame in outputs.items():
        c.register('output_records', frame)
        c.execute('COPY output_records TO ? (FORMAT PARQUET,COMPRESSION ZSTD)', [str(E / name)])
        c.unregister('output_records')
    summary = {'completed_utc': now(), 'component_complete': True, 'target_environment_MAGs': len(origins),
        'unique_typed_identifiers': len(requested), 'registration_identifier_status_counts': status_df.registration_status.value_counts().to_dict(),
        'unique_resolved_projects': status_df.registered_project.nunique(), 'native_identifier_run_relation_rows': len(relations),
        'completed_native_request_batches': len(receipts), 'pilot_successful_actual_lookup_reused': bool(pilot_rows),
        'pilot_capture_not_raw_HTTP': True, 'lookup_fields': FIELDS, 'limit': 0,
        'source_origin_mapping': origin_summary['direct_origin_mapping'], 'request_plan': str(pp),
        'output_paths': {name: str(E / name) for name in outputs},
        'final_mapping_SHA256': {name: hashlib.file_digest((E / name).open('rb'), 'sha256').hexdigest() for name in outputs},
        'existing_S2_or_S4_source_inputs_changed': False, 'independent_study_or_sampling_proven': False,
        'scientific_QA_or_CA_context_result_created': False,
        'runtime': {k: v for k, v in runtime.items() if k != 'CPU_affinity'}}
    c.close(); atomic(E / 'REGISTRATION_SUMMARY.json', summary)
    print(json.dumps(summary), flush=True)


if __name__ == '__main__':
    try: main()
    except Exception:
        import traceback
        E.mkdir(parents=True, exist_ok=True)
        (E / 'FAILURE.txt').write_text(traceback.format_exc())
        raise
