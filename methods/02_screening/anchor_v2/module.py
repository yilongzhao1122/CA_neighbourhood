from base import *
c=db(8)
root=O.parent/'04_neighbor_annotation/environment_missing_module_Pfam39_v1/shards'
paths=[str(root/x['source_shard']/'module_profile_domains.parquet') for x in rows(S/'ENVIRONMENT_INPUT_SOURCES.tsv')]
assert len(paths)==4044
c.read_parquet(paths,filename=True).create_view('mods')
dump(c,"""select regexp_extract(filename,'(include[.][0-9]+)',1) shard,protein_id query_id,sequence_sha256 aa_sha256,versioned_accession,accession,full_bits,domain_bits,hmm_from,hmm_to,model_length,alignment_from,alignment_to,envelope_from,envelope_to,protein_length,(hmm_to::int-hmm_from::int+1)/model_length::int cov from mods where native_GA_accepted::boolean and accession in ('PF10216','PF00916','PF01740')""",'module_domains.parquet')
print(c.execute("select accession,count(*),count(distinct (shard,query_id)),count(distinct (shard,query_id))filter(cov>=.6) from 'module_domains.parquet' group by all").fetchall())

