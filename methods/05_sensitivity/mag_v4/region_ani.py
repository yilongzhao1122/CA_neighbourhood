from common import *
from ca_tree import tsv,run
d=Path('s5/regions');x=d/'ani';x.mkdir(exist_ok=True)
c=db(3,5);e=c.execute
v=dicts(e(f"""select distinct t.mag_key,t.genome_id,'__CA_CATALOGUE__/'||r.fasta_path path,r.sha256,a.species_cluster,a.species_cluster_sensitivity90_5,a.genus,a.study_id
 from 's1/registry.parquet' t semi join '{d}/contexts.parquet' u using(mag_key)
 join '{REG}' r using(mag_key,genome_id,sha256)
 left join '{W}/MAG_quality_taxonomy_species.parquet' a using(mag_key) order by 1""".replace("ry.parquet' t semi","ry.parquet' t semi")))
aud={a['mag_key']:a['source_sha']for a in tsv(d/'audit.tsv')}
assert len(v)==len(aud) and all(a['sha256']==aud[a['mag_key']] for a in v)
write(x/'inputs.tsv',v);atomic(x/'list.txt',''.join(a['path']+'\n' for a in v))
tool=O/'tools/mag_quality/bin/skani';version=subprocess.check_output([str(tool),'--version']).decode().strip()
run(x,'triangle',[tool,'triangle','--sparse','--min-af','1','-t','5','-l','list.txt'],'pairs.tsv')
j={a['path']:a['mag_key'] for a in v}
rows=[]
for y in tsv(x/'pairs.tsv'):
 a,b,k,l,m,*_=y.values()
 if a==b:continue
 rows.append(dict(ref=j[a],query_id=j[b],ani=k,aligned_ref=l,aligned_query=m))
write(x/'measured.tsv',rows)
e(f"""create table w as select * from read_csv('{x}/measured.tsv',delim='\t',header=true)""")
e(f"""create table inputs as from read_csv('{x}/inputs.tsv',delim='\t',header=true)""")
q=f"""with allpairs as (select a.mag_key x,b.mag_key y,a.genus=g.genus same_genus,a.study_id=g.study_id same_project,a.species_cluster=g.species_cluster same_old_component
 from inputs a join inputs b on a.mag_key<b.mag_key join inputs g on b.mag_key=g.mag_key),
 h as (select least(ref,query_id) x,greatest(ref,query_id)y,ani,if(ref<query_id,aligned_ref,aligned_query) af_x,if(ref<query_id,aligned_query,aligned_ref)af_y from w),
 z as (select least(x,y)x,greatest(x,y)y,skani,identical from '{O}/s2_mags/ANI95/MAGdb_observed_links.parquet')
 select *,coalesce(ani>=95 and af_x>=30 and af_y>=30,false) linked_here from allpairs left join h using(x,y) left join z using(x,y)"""
dump(c,q,x/'audit.parquet')
qa=e(f"select count(*),count(ani),countif(linked_here),countif(linked_here and same_old_component is false) from '{x}/audit.parquet'").fetchone()
assert qa[0]==len(v)*(len(v)-1)//2
dump(c,f"""select distinct b.mag1,b.mag2,b.c1,b.c2,b.q1,b.q2,b.pid,b.same_tokens,b.both_flanks,b.all_bridge,b.same_adjacent,t.* from 's5/slots/bridge.parquet' b join '{x}/audit.parquet' t on least(mag1,mag2)=x and greatest(mag1,mag2)=y where b.pid in (__CA_PATTERN_001__,__CA_PATTERN_002__,__CA_PATTERN_003__,__CA_PATTERN_004__) order by pid,same_tokens desc""",x/'focus.tsv')
put(x/'DONE.json',dict(utc=now(),version=version,genomes=len(v),qa=qa,method='Selected environmental windows only. Null is not emitted by skani, never zero ANI. No changes to discovery sample. Old links are flags, no numeric ANI.'))
print(qa)
