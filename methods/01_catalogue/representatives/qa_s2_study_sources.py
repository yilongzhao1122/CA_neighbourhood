"""Registered-source join section of the one future S2 window QA.
Independently uses accepted original literal relations and native metadata;
does not import or use the source-overlay producer's grouping decisions.
"""
from collections import defaultdict
from pathlib import Path
import csv,gzip,json,re
import pandas as pd
R=Path('__CA_PARENT__')


def independent_SPIRE_projects(O,registry,original_catalog,selected,old_resolved,eq):
 """Read official selected original rows + native HTTP, not producer mappings."""
 d=O/'source_metadata/spire_native_origin_v1';ena=d/'ena_registration'
 wanted=defaultdict(list)
 for mag in selected:
  if registry[mag]['study_id']=='spire_2024' and mag not in old_resolved:
   literal=original_catalog[mag]['original_source_fields']['upstream_genome_id']
   if re.fullmatch(r'spire_mag_[0-9]+',literal or ''):wanted[literal].append(mag)
 native_origins={}
 with gzip.open(d/'selected_official_rows.tsv.gz','rt') as handle:
  reader=csv.DictReader(handle,delimiter='\t')
  assert reader.fieldnames[1]=='genome_id' and reader.fieldnames[-1]=='derived_from_sample'
  for row in reader:
   if row['genome_id'] in wanted:
    eq('official_SPIRE_unique_source_genome',row['genome_id'] in native_origins,False,row['genome_id'])
    native_origins[row['genome_id']]=row['derived_from_sample']
 def classify(value):
  for field,pattern in [('sample_accession',r'SAM(?:N|EA|D)[0-9]+'),('secondary_sample_accession',r'[EDS]RS[0-9]+'),('run_accession',r'[EDS]RR[0-9]+'),('experiment_accession',r'[EDS]RX[0-9]+')]:
   if re.fullmatch(pattern,value or ''):return field
  return None
 identifiers={(classify(v),v) for v in native_origins.values() if classify(v)}
 native_rows={key:[] for key in identifiers};located=set();requests_read=0
 fields=['run_accession','study_accession','secondary_study_accession','sample_accession','secondary_sample_accession','experiment_accession']
 for plan_path in sorted((ena/'batches').glob('batch_*/REQUEST.json')):
  plan=json.loads(plan_path.read_text());hit=identifiers.intersection(tuple(x) for x in plan['requests'])
  if not hit:continue
  eq('ENA_native_identifier_field_selection',plan['fields']==fields,True,str(plan_path));eq('ENA_complete_results_limit',plan['limit'],0,str(plan_path))
  done=json.loads((plan_path.parent/'DONE.json').read_text());eq('ENA_native_response_complete_status',done['status'],200,str(plan_path))
  eq('ENA_request_unique_location',bool(located.intersection(hit)),False,str(plan_path))
  located.update(hit);requests_read+=1
  with (plan_path.parent/'native_identifier_response.tsv').open(encoding='utf-8-sig') as handle:
   reader=csv.DictReader(handle,delimiter='\t');eq('ENA_original_native_response_header',reader.fieldnames==fields,True,str(plan_path))
   for row in reader:
    for field,value in hit:
     if value in {x.strip() for x in (row[field] or '').split(';') if x.strip()}:native_rows[(field,value)].append(row)
 pilot=('sample_accession','__CA_ACCESSION_001__')
 if pilot in identifiers:
  captured=json.loads((d/'ena_registration_preflight/__CA_ACCESSION_001__.json').read_text())
  eq('preflight_capture_actual_not_synthetic',captured['normalized_native_fields_not_a_synthetic_fixture'],True,pilot[1])
  eq('preflight_capture_not_claimed_raw',captured['raw_HTTP_bytes_saved'],False,pilot[1])
  eq('preflight_complete_results_limit',captured['query_limit'],0,pilot[1])
  eq('preflight_exact_identifier',captured['requested_identifier'],pilot[1],pilot[1])
  eq('preflight_not_requeried',pilot in located,False,pilot[1]);located.add(pilot)
  for row in captured['rows']:
   eq('preflight_returned_identifier',row[pilot[0]],pilot[1],pilot[1]);native_rows[pilot].append(row)
 eq('SPIRE_all_typed_sources_have_complete_native_lookup',located==identifiers,True,'sampled metadata')
 chosen={}
 for genome,mag_ids in wanted.items():
  value=native_origins.get(genome);field=classify(value);rows=native_rows.get((field,value),[])
  projects={r['study_accession'] for r in rows if re.fullmatch(r'PRJ[A-Z]{2}[0-9]+',r['study_accession'] or '')}
  complete=bool(rows) and all(re.fullmatch(r'PRJ[A-Z]{2}[0-9]+',r['study_accession'] or '') for r in rows)
  project=next(iter(projects)) if complete and len(projects)==1 else None
  for mag in mag_ids:chosen[mag]=project
 return chosen,{'SPIRE_original_genome_rows_sampled':len(native_origins),'SPIRE_native_source_identifiers_sampled':len(identifiers),
                'SPIRE_native_batches_read':requests_read,'SPIRE_preflight_actual_fields_reused':pilot in identifiers,
                'SPIRE_projects_derived_from_original_rows_and_native_responses':True}


def audit_registered_sources(c,O,registry,original_catalog,sampled_MAGs,retained_MAGs,eq):
 selected=set(sampled_MAGs);overlay=O/'source_metadata/study_identifiers_v2';path=overlay/'MAG_registered_project_overlay.parquet'
 # Bounded supplemental source edge cases belong to this same scientific QA.
 # Select on reported categories before testing discrepancies; no new windows
 # or separate QA is generated, and all random sampled MAGs remain included.
 extra=[]
 for condition,limit in [("assembly_and_run_project_disagreement=true",4),("study_registration_status='unresolved_no_exact_registration_returned'",2),
                         ("study_registration_status='unresolved_returned_without_primary_project'",2),("study_registration_status='resolved_SPIRE_origin_project'",4),
                         ("direct_origin_registration_status='multiple_primary_projects'",2),("direct_origin_registration_status='no_matching_native_runs_returned'",2)]:
  extra.extend(r[0] for r in c.execute('SELECT mag_key FROM read_parquet(?) WHERE '+condition+' ORDER BY mag_key LIMIT '+str(limit),[str(path)]).fetchall())
 selected.update(extra);ids={registry[mag]['genome_id']:mag for mag in selected}
 c.register('qa2_source_ids',pd.DataFrame({'genome_id':sorted(ids)}))
 s=R/'00_inventory/direct_public_source_accession_selection_v1'
 asm=c.execute('SELECT a.* FROM read_parquet(?) a SEMI JOIN qa2_source_ids q USING(genome_id)',[str(s/'declared_direct_assembly_relations.parquet')]).fetchdf().to_dict('records')
 runs=c.execute('SELECT a.* FROM read_parquet(?) a SEMI JOIN qa2_source_ids q USING(genome_id)',[str(s/'declared_direct_run_relations.parquet')]).fetchdf().to_dict('records')
 c.register('qa2_source_assembly_ids',pd.DataFrame({'assembly_accession':sorted({r['assembly_accession'] for r in asm})}))
 ncbi_path=R/'00_inventory/declared_NCBI_assembly_metadata_v1/NCBI_exact_assembly_registration_mapping.parquet'
 native={r['assembly_accession']:r for r in c.execute('SELECT n.assembly_accession,n.BioProject_primary,n.exact_requested_version_record FROM read_parquet(?) n SEMI JOIN qa2_source_assembly_ids q USING(assembly_accession)',[str(ncbi_path)]).fetchdf().to_dict('records')}
 ena_path=R/'00_inventory/declared_SRA_runs_ENA_resolution_v2/ENA_run_project_sample_mapping.tsv';wanted={r['run_accession'] for r in runs}
 with ena_path.open() as handle:ena={r['run_accession']:r for r in csv.DictReader(handle,delimiter='\t') if r['run_accession'] in wanted}
 ap=defaultdict(set);up=defaultdict(set)
 for row in asm:
  mag=ids[row['genome_id']];literal=row['assembly_accession'];field=row['source_field']
  eq('registered_assembly_original_literal',literal in (original_catalog[mag]['original_source_fields'][field] or ''),True,mag+'|'+literal)
  item=native.get(literal)
  if item is not None:
   eq('native_assembly_exact_version_flag',item['exact_requested_version_record'].lower(),'true',mag+'|'+literal)
   value=item['BioProject_primary']
   if value is not None and pd.notna(value) and str(value).strip():ap[mag].add(str(value).strip())
 for row in runs:
  mag=ids[row['genome_id']];literal=row['run_accession'];field=row['source_field']
  eq('registered_run_original_literal',literal in (original_catalog[mag]['original_source_fields'][field] or ''),True,mag+'|'+literal)
  value=ena.get(literal,{}).get('study_accession')
  if value and value.strip():up[mag].add(value.strip())
 old_resolved={mag for mag in selected if len(up[mag])==1 or (not up[mag] and len(ap[mag])==1)}
 spire_chosen,spire_summary=independent_SPIRE_projects(O,registry,original_catalog,selected,old_resolved,eq)
 c.register('qa2_source_MAGs',pd.DataFrame({'mag_key':sorted(selected)}))
 observed={}
 for label,filename in [('quality','environment_quality_GUNC.parquet'),('taxonomy_species','MAG_quality_taxonomy_species.parquet')]:
  observed[label]={r['mag_key']:r for r in c.execute('SELECT m.mag_key,m.study_id,m.study_name,m.source_catalogue,m.source_catalogue_name,m.study_project_evidence_route,m.assembly_and_run_project_disagreement FROM read_parquet(?) m SEMI JOIN qa2_source_MAGs q USING(mag_key)',[str(O/'s2_mags'/filename)]).fetchdf().to_dict('records')}
 chosen={}
 for mag in sorted(selected):
  if len(up[mag])==1:project=next(iter(up[mag]));route='direct_sequencing_run_primary_project'
  elif not up[mag] and len(ap[mag])==1:project=next(iter(ap[mag]));route='exact_assembly_primary_project_fallback'
  else:project=None;route='unresolved'
  if project is None and spire_chosen.get(mag) is not None:
   eq('SPIRE_no_ambiguous_old_run_project_override',len(up[mag])>1,False,mag)
   project=spire_chosen[mag];route='direct_SPIRE_origin_unique_sequencing_project'
  chosen[mag]=project
  disagreement=bool(len(up[mag])==1 and ap[mag] and (ap[mag]!=up[mag]))
  for label,rows in observed.items():
   eq('source_metadata_MAG_present_'+label,mag in rows,True if label=='quality' else mag in retained_MAGs,mag)
   if mag not in rows:continue
   expected={'study_id':project,'study_name':None if project is None else 'Registered source project '+project,
             'source_catalogue':registry[mag]['study_id'],'source_catalogue_name':registry[mag]['study_name'],
             'study_project_evidence_route':route,'assembly_and_run_project_disagreement':disagreement}
   for key,value in expected.items():eq('registered_source_'+label+'_'+key,rows[mag][key],value,mag)
 return {'random_window_source_MAGs':len(sampled_MAGs),'supplemental_edgecase_MAGs':len(selected-set(sampled_MAGs)),
         'audited_metadata_MAGs':len(selected),'random_window_sample_not_changed':True,'resolved_source_groups_in_audited_MAGs':len({p for p in chosen.values() if p}),
         'source_grouping_from_old_accepted_literals_and_native_registrations':True,**spire_summary,
         'raw_catalogue_never_used_to_fill_unknown_study':True,
         'network_lookups_during_QA_or_original_metadata_QA_repeats':0,'new_separate_scientific_QA_created':False},chosen
