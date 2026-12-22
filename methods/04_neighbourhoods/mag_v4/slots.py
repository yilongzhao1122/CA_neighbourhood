from common import *
d=Path('s5/slots');d.mkdir(exist_ok=True)
c=db(6,14);e=c.execute
def make(n,sql):
 f=d/(n+'.parquet')
 if not f.exists():dump(c,sql,f)
 e(f"create view {n} as from '{f}'")
 print(now(),n,e(f"select count(*) from {n}").fetchone(),flush=True)
make('signs',"""select pid,count(*) slots,min(rel) l,max(rel) r from 's5/fixed/tokens.parquet' where pid in (select pid from 's5/fixed/book.parquet' where pos_t>0 group by 1 having count(*)>=2) or pid in (__CA_PATTERN_005__,__CA_PATTERN_006__) group by 1""")
e("create table tok as from 's5/fixed/tokens.parquet' join signs using(pid)")
e("create view genes as from 's5/members/orf_map.parquet'")
e("create table cand as select mag_key,contig,ord0,fid,if(strand='+',1,-1) st from genes semi join tok using(fid)")
make('possible',"""with v as (select pid,mag_key,contig,ord0-rel*orientation*st as central,orientation*st as dir,slots,rel from cand join tok using(fid))
select pid,mag_key,contig,central,dir from v group by 1,2,3,4,5,slots having count(distinct rel)=slots""")
# Every logged AA is an observed member; no inference outside the ORFs with assigned v4 family.
make('mapped',"""select p.*,g.query_id as centre,g.fid center_fid,g.aa_sha256 center_sha,g.strand,g.partial,g.excluded,g.aa_len,
 (if(g.strand='+',1,-1)=p.dir and g.query_id is not null)dir_match,a.CA_class,a.CA_subgroup,a.genus,a.phylum,a.study_id,a.main70_5,a.paired,
 case when g.query_id is null then 'edge_no_slot' when g.partial<>'00' then 'partial' when a.query_id is not null and if(g.strand='+',1,-1)=p.dir then 'CA'
 when a.query_id is not null then 'CA_opposite' when excluded then 'excluded_homolog' when if(g.strand='+',1,-1)<>p.dir then 'other_opposite' else 'other' end as slot_status
 from possible p left join genes g on g.mag_key=p.mag_key and g.contig=p.contig and g.ord0=p.central
 left join 's1/anchors.parquet' a on g.query_id=a.query_id""")
qa=e("""with old as (select pid,center_query_id centre from 's2/union/hits.parquet' semi join signs using(pid) join 's2/union/key.parquet' using(wid) join 's1/anchors.parquet' on query_id=center_query_id),
 newobs as (select pid,centre from mapped where CA_class is not null and dir_match)
 select count(*),countif(old.centre is null),countif(newobs.centre is null) from old full join newobs using(pid,centre)""").fetchone()
assert qa[1:]==(0,0),qa
make('full_orfs',"""select p.pid,p.centre,p.slot_status,p.dir,g.*, (g.ord0-p.central)*dir as rel,if(g.strand='+',1,-1)*dir as ori,a.CA_class as ca_at_position
 from mapped p join genes g on g.mag_key=p.mag_key and g.contig=p.contig and g.ord0 between p.central-10 and p.central+10
 left join 's1/anchors.parquet' a on g.query_id=a.query_id where p.centre is not null""")
make('pairs',"""select x.pid,x.centre q1,y.centre q2,x.CA_class c1,y.CA_class c2,x.mag_key mag1,y.mag_key mag2,x.genus=y.genus same_genus,x.study_id=y.study_id same_project
 from mapped x join mapped y on x.pid=y.pid and x.CA_class<y.CA_class where x.dir_match and y.dir_match""")
make('bridge',"""with z as (select p.*,s.slots,s.l,s.r,lo.rel,lo.fid=hi.fid and lo.ori=hi.ori as shared,lo.aa_sha256=hi.aa_sha256 as identical_AA,lo.fid is not null and hi.fid is not null as typed,
 lo.rel between least(0,s.l) and greatest(0,s.r) as interior,lo.rel<>0 and lo.rel not in (select rel from tok t where t.pid=p.pid) as extra
 from pairs p join signs s using(pid)
 join full_orfs lo on p.q1=lo.centre and lo.pid=p.pid
 join full_orfs hi on p.q2=hi.centre and hi.pid=p.pid and lo.rel=hi.rel where lo.rel<>0),
 h as (select pid,q1,q2,slots,l,r,count(*) visible,countif(typed) n_typed,countif(shared) same_tokens,
 countif(shared and rel<0) same_left,countif(shared and rel>0) same_right,
 countif(shared and interior) same_inner,countif(shared and extra) additional,
 countif(identical_AA) exact_aa,countif(shared and abs(rel)=1) same_adjacent,
 min(abs(rel))filter(where not coalesce(shared,false) and rel<0) as left_break,
 min(abs(rel))filter(where not coalesce(shared,false) and rel>0) as right_break,
 string_agg(rel::varchar,',' order by rel)filter(where shared) same_positions from z group by 1,2,3,4,5,6)
 select *,same_inner=greatest(r,0)-least(l,0) as all_bridge,same_left>0 and same_right>0 as both_flanks from h join pairs using(pid,q1,q2)""")
assert not e("select count(*) from bridge where same_tokens<slots").fetchone()[0]
dump(c,"select pid,c1,c2,count(*) n_links,countif(mag1=mag2)same_mag,countif(same_genus)same_genus,countif(same_project)same_project,countif(both_flanks) shared_both,countif(all_bridge)full_to_center,countif(same_adjacent=2)immediate_both,countif(all_bridge and both_flanks)both_full,max(additional) max_extra from bridge group by 1,2,3 order by 1,2,3",d/'connections.tsv')
dump(c,"select pid,slot_status,CA_class,count(*) n,count(distinct mag_key) n_MAG from mapped group by 1,2,3 order by 1,2,3",d/'slot_counts.tsv')
dump(c,"from bridge where pid in (__CA_PATTERN_001__,__CA_PATTERN_002__,__CA_PATTERN_003__,__CA_PATTERN_004__) order by pid,c1,c2,q1,q2",d/'four.tsv')
dump(c,"from full_orfs where ca_at_position is not null and rel<>0 and slot_status not like 'CA%' order by pid,centre,rel",d/'shifted.tsv')
put(d/'DONE.json',dict(utc=now(),qa_matching=qa,design='All fixed tested in >=2 classes with >=1 target in each, plus 2 cases. Infer slot by relative order + direction using observed partner tokens in ORF map. Other here means not a selected CA in our 110679-locus registry. Missing assignment is NA. Descriptive only, not rate estimate.',n=e("select count(distinct pid),count(*),sum(all_bridge::int),sum(both_flanks::int),countif(all_bridge and both_flanks) from bridge").fetchone()))
