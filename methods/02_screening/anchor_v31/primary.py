from base import *
from analysis_views import setup
d=J/'s6';d.mkdir(exist_ok=True);c=db(12);setup(c);e=c.execute
m=json.load(open('screen/SUMMARY.json'))
assert 1<=m['candidate_families']<=200 and all(not n for k,n in json.load(open('screen/QA/QA.json')).items()if 'differences'in k)
e("""create table p as select *,left(family_id,12) fid,count(*)over(partition by family_id) signals from 'screen/full.parquet' where screening_result='eligible' qualify row_number()over(partition by family_id order by log10_q,CI_lower::double desc,anchor_positive desc,sid)=1""")
assert e("select count(distinct fid)from p").fetchone()[0]==m['candidate_families']
dump(c,"select *from p order by log10_q",'s6/primary.tsv')
dump(c,"select *from p",'s6/primary.parquet')
dump(c,"""select p.sid,p.fid,k.*,t.genus,t.study_id,t.phylum,t.CA_class,t.CA_subgroup,t.source_catalogue,t.species_cluster_size,t.GUNC_status,t.comparison from p join 'results/window_neighbors.parquet' k using(family_id) join w using(sid,window_id) join 'results/matched.parquet' t using(window_id)""",'s6/relations.parquet')
print(e("select sid,stratum_value,count(*),sum(anchor_positive),sum(anchor_genera)from p group by all").fetchall())
assert not e("""select fid from p left join(select fid,count(distinct window_id) filter(where is_anchor=1)a,count(distinct window_id)filter(where is_anchor=0)b from 's6/relations.parquet'group by all)using(fid)where a is distinct from anchor_positive or b is distinct from control_positive""").fetchall()
dump(c,"""select fx.*,j.significant_phyla,j.status0,j.fit_status,j.singular,j."OR",j.CI_lower,j.CI_upper,j.screening_result from fx semi join p using(family_id)left join 'screen/full.parquet' j using(sid,family_id)""",'s6/all_strata.parquet')
print(e("select count(*),count(distinct mag_key),count(distinct neighbor_locus_id) from 's6/relations.parquet' where is_anchor=1").fetchone())

