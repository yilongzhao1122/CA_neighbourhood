from common import *
c=db(2,4);e=c.execute
out=Path('s5/historical');qa={}
for k,qid,den in [('DabA_27','neighbor_locus_id',27),('bestrophin_cross','query_id',62)]:
 inp='CA_context_v4/history/v31_'+k+('.csv' if den==27 else '.tsv')
 tabs=f"""select h.*,n.genomic_offset as original_offset,n.neighbor_locus_id as original_neighbor,n.center_query_id as original_center,n.family_id as original_family_id,n.partial as member_partial,n.accessions from read_csv_auto('{inp}') h left join '{D}/neighbors_v31.parquet' n using(window_id,{qid},aa_sha256,relative_ORF,same_strand,mag_key,neighbor_start,neighbor_end,neighbor_strand)"""
 v=e(f"select count(*),count(original_neighbor),count(distinct window_id),countif(relative_ORF<0),count(distinct aa_sha256) from ({tabs})").fetchone()
 assert v[0]==v[1]==den,v
 qa[k]=v
 dump(c,tabs,out/(k+'_full_flanks.tsv'))
put(out/'EXAMPLE_QA.json',dict(utc=now(),matched=qa,fields='all, found by exact ID+coordinates+strand+aa+position, windows, upstream, distinct AA'))
print(qa)
