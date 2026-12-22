"""Recover exact declared environmental SPIRE MAG -> original sample IDs.

Streams the official metadata file and retains only whitelisted source MAG
rows. No sequences, new biological annotation or outside-scope records are
stored or analysed; no MAG cluster/representative transfers a sample ID.
"""
from pathlib import Path
import csv,datetime,gzip,hashlib,json,os,sys,urllib.request
from novel_stage_runtime import O,now,atomic,resources
URL='https://black.embl.de/~fullam/spire/metadata/spire_v1_genome_metadata.tsv.gz'
D=O/'source_metadata/spire_native_origin_v1'


class CountedReader:
    def __init__(self,reader):self.reader=reader;self.bytes_read=0
    def read(self,size=-1):
        data=self.reader.read(size);self.bytes_read+=len(data);return data


def main():
    assert not (D/'SOURCE_ORIGIN_SUMMARY.json').exists(),'reuse completed origin recovery'
    assert os.access(O,os.W_OK);runtime=resources(4);D.mkdir(parents=True,exist_ok=True)
    assert not (D/'selected_official_rows.tsv.gz').exists(),'inspect partial recovery before repeating download'
    sys.path.insert(0,'__CA_REFERENCES__/CA8_PUBLIC_THRESHOLD_AUDIT_20261206/dependencies');import duckdb
    c=duckdb.connect();c.execute('SET threads=8');c.execute("SET memory_limit='4GiB'")
    c.read_csv('__CA_CATALOGUE__/manifests/catalog.tsv',delimiter='\t',header=True,all_varchar=True).create_view('catalog')
    c.read_parquet(str(O/'source_metadata/study_identifiers_v1/MAG_registered_project_overlay.parquet')).create_view('overlay')
    targets=c.execute('''SELECT p.mag_key,p.genome_id,c.upstream_genome_id source_genome_id
        FROM overlay p JOIN catalog c USING(genome_id) WHERE p.study_id IS NULL AND p.source_catalogue='spire_2024'
        AND regexp_full_match(c.upstream_genome_id,'spire_mag_[0-9]+') ORDER BY p.mag_key''').fetchdf()
    assert not targets.empty and not targets.mag_key.duplicated().any()
    targets.to_csv(D/'declared_environment_MAG_targets.tsv',sep='\t',index=False)
    wanted={x.encode() for x in targets.source_genome_id};observed={};total_rows=0
    raw=D/'selected_official_rows.tsv.gz';started=now()
    request=urllib.request.Request(URL,headers={'User-Agent':'CA-context-origin-metadata/1.0'})
    with urllib.request.urlopen(request,timeout=90) as response:
        counted=CountedReader(response)
        http={'url':response.geturl(),'status':response.status,'content_length':response.headers.get('Content-Length'),
              'Last-Modified':response.headers.get('Last-Modified'),'ETag':response.headers.get('ETag')}
        with gzip.GzipFile(fileobj=counted) as source,gzip.open(raw,'wt',compresslevel=1) as out:
            header=source.readline().decode().rstrip('\r\n').split('\t')
            assert header[0]=='genome_id' and 'derived_from_sample' in header
            sample_column=header.index('derived_from_sample');writer=csv.writer(out,delimiter='\t',lineterminator='\n')
            writer.writerow(['source_row_index',*header])
            for index,line in enumerate(source,1):
                total_rows=index
                # Only the first identifier is inspected on unselected rows.
                # No source labels, taxonomy, sequence or other row attributes
                # of non-whitelisted MAGs enter the retained data.
                if line.split(b'\t',1)[0] not in wanted:continue
                fields=line.decode().rstrip('\r\n').split('\t');assert len(fields)==len(header)
                ident=fields[0];assert ident not in observed,'duplicate exact official genome ID'
                observed[ident]={'source_genome_id':ident,'derived_from_sample':fields[sample_column],
                    'source_row_index':index,'source_url':URL}
                writer.writerow([index,*fields])
        received=counted.bytes_read
    if http['content_length'] is not None:assert received==int(http['content_length']),'incomplete compressed metadata stream'
    atomic(D/'OFFICIAL_HEADER_AND_HTTP.json',{'started_utc':started,'completed_utc':now(),**http,'header':header,
        'compressed_bytes_read':received,'retained_only_declared_environment_source_rows':True})
    import pandas as pd
    origin=pd.DataFrame(list(observed.values()),columns=['source_genome_id','derived_from_sample','source_row_index','source_url'])
    merged=targets.merge(origin,on='source_genome_id',how='left',validate='many_to_one')
    merged['origin_record_returned']=merged.source_row_index.notna()
    c.register('direct_origin',merged)
    result=D/'MAG_direct_SPIRE_sample_origins.parquet'
    c.execute('COPY direct_origin TO ? (FORMAT PARQUET,COMPRESSION ZSTD)',[str(result)])
    counts=c.execute('''SELECT count(*),count(*) FILTER(WHERE origin_record_returned),count(DISTINCT source_genome_id),
        count(DISTINCT derived_from_sample) FILTER(WHERE derived_from_sample IS NOT NULL AND length(trim(derived_from_sample))>0),
        count(*) FILTER(WHERE origin_record_returned AND regexp_full_match(derived_from_sample,'SAM[NED][A-Z]?[0-9]+')),
        count(*) FILTER(WHERE origin_record_returned AND regexp_full_match(derived_from_sample,'[EDS]RS[0-9]+')),
        count(*) FILTER(WHERE origin_record_returned AND regexp_full_match(derived_from_sample,'[EDS]RR[0-9]+')),
        count(*) FILTER(WHERE origin_record_returned AND regexp_full_match(derived_from_sample,'[EDS]RX[0-9]+'))
        FROM direct_origin''').fetchone()
    digest=hashlib.file_digest(result.open('rb'),'sha256').hexdigest()
    summary={'started_utc':started,'completed_utc':now(),'component_complete':True,'source_url':URL,
        'existing_catalogue_and_frozen_environment_whitelist_reused':True,'whitelist_basis':'unresolved existing environmental SPIRE records; exact native upstream_genome_id only',
        'counts_columns':['target_environment_MAGs','MAGs_with_exact_official_origin','unique_declared_source_genome_IDs','distinct_returned_sample_labels',
            'MAGs_with_primary_BioSample_syntax','MAGs_with_secondary_sample_syntax','MAGs_with_run_syntax','MAGs_with_experiment_syntax'],
        'counts':list(counts),'official_metadata_rows_streamed_for_identifier_selection':total_rows,
        'outside_whitelist_rows_retained':0,'outside_whitelist_attributes_or_sequences_used':False,
        'compressed_network_bytes_read':received,'full_unfiltered_download_retained':False,
        'selected_original_rows':str(raw),'source_header_and_HTTP':str(D/'OFFICIAL_HEADER_AND_HTTP.json'),
        'direct_origin_mapping':str(result),'mapping_SHA256':digest,
        'origin_mapping_is_not_BioProject_or_independent_study_resolution':True,
        'S2_or_S4_inputs_changed':False,'scientific_QA_or_CA_context_result_created':False,
        'next':'resolve only these directly declared sample IDs to native registered projects, preserve unknown/multiple-project cases and original scope',
        'runtime':runtime}
    c.close();atomic(D/'SOURCE_ORIGIN_SUMMARY.json',summary)
    print(json.dumps({k:summary[k] for k in ['component_complete','counts_columns','counts','compressed_network_bytes_read','outside_whitelist_rows_retained','S2_or_S4_inputs_changed']}))


if __name__=='__main__':main()
