from common import *
src=Path('CA_context_v4/history');d=Path('s5/historical');d.mkdir(exist_ok=True)
def main():
 c=db(5,17);e=c.execute;ids=[]
 for name in ['v1_36.csv','v1_zero48.tsv','v1_alpha6.tsv','v31_28.tsv','v31_previously_examined.csv']:
  v='v1' if name.startswith('v1_')else 'v31'
  for i,t in enumerate(csv.DictReader((src/name).open(encoding='utf-8-sig'),delimiter=','if name.endswith('.csv')else '\t'),1):
   key=t['old_id'] if name=='v1_36.csv' else t['family_id'];assert len(key)==64
   ids.append(dict(source_file=name,original_row=i,ver=v,old_id=key,interpretation=t.get('representative_label_cn',t.get('label','')),layer=t.get('stratum_value',t.get('scope',t.get('legacy',''))),status_as_supplied=t.get('status',''),unmodified_row=json.dumps(t,ensure_ascii=False)))
 assert len(ids)==198
 write(d/'requests.tsv',ids)
 e(f"create table req as from read_csv('{d}/requests.tsv',delim='\t',header=true,all_varchar=true)")
 e("create table w as from 's2/union/index.parquet'")
 e("create view m as from 's2/dictionary/union/members.parquet'")
 e("create view cur as from 's5/members/local.parquet'")
 e("create view a as from 's1/anchors.parquet'")
 e("create table kept as select wid,target,t from 's3/union/primary/class/membership.parquet'")
 e("create table sig as select k.fid,p.pid,st.stratum,st.pos_t,st.pos_b,st.n_t,st.n_b,st.bh,st.by_q from 's2/union/patterns.parquet' p join 's2/union/tokens.parquet' k on k.wid=p.rep and p.mask=(1::int<<if(k.relative_ORF<0,k.relative_ORF+10,k.relative_ORF+9)::int) join 's3/union/primary/class/single.parquet' st using(pid) where p.kind=1".replace('select k.fid','select abs(k.token) fid'))
 for ver,oldmembers,oldwindows,oldn in [('v1',O/'s3_families/neighbor_family_members.parquet',O/'s3_families/matched_center_windows.parquet',O/'s3_families/neighbor_window_relations.parquet'),('v31',V/'families/verified/neighbor_family_members.parquet',V/'delivery/windows_v31.parquet',V/'delivery/neighbors_v31.parquet')]:
  f=d/(ver+'_member.parquet')
  if not f.exists():dump(c,f"""with old as (select family_id as old_id,aa_sha256 from '{oldmembers}' semi join (select old_id from req where ver='{ver}') r on r.old_id=family_id)
    select '{ver}' as ver,old.*,m.family_id as new_id,di.fid from old left join m using(aa_sha256) left join 's2/union/dict.parquet' di on di.family_id=m.family_id""",f)
  e(f"create or replace table family as from '{f}'")
  g=d/(ver+'_loci.parquet')
  if not g.exists():dump(c,f"""with h as (select n.window_id,n.query_id as neighbor_id,n.aa_sha256,n.relative_ORF,n.same_strand,u.center_query_id,u.mag_key,u.is_anchor,u.CA_class as historical_group,
   split_part(u.matched_anchor_locus_id,':',2) matched_target,f.ver,f.old_id,f.new_id,f.fid
   from '{oldn}' n join family f using(aa_sha256) join '{oldwindows}' u using(window_id))
   select h.*,a.CA_class current_group,a.full_window,a.r70,a.paired,a.main70_5,w.wid,
   m.neighbor_id is not null as position_retained,m.aa_sha256=h.aa_sha256 as same_aa,m.relative_ORF=h.relative_ORF and m.same_strand=h.same_strand as same_position,
   k.target is not null as primary_kept,
   case when a.query_id is null then 'center_outside_definition' when not a.r70 then 'outside_70_rep' when not a.full_window then 'short_window'
   when not a.main70_5 then 'unpaired_70' when w.wid is null then 'control_changed' when m.neighbor_id is null then 'neighbor_not_in_window'
   when m.aa_sha256<>h.aa_sha256 then 'changed_sequence' when m.relative_ORF<>h.relative_ORF or m.same_strand<>h.same_strand then 'changed_layout'
   when k.target is null then 'changed_sampling' else 'retained_primary' end as fate
   from h left join a on h.matched_target=a.query_id
   left join w on w.query_id=h.matched_target and w.center_query_id=h.center_query_id
   left join cur m on m.wid=w.wid and m.neighbor_id=h.neighbor_id
   left join kept k on k.wid=w.wid and k.target=w.query_id""",g)
  print(now(),ver,flush=True)
 e(f"create view rel as from '{d}/v*_member.parquet'")
 e(f"create view loc as from '{d}/v*_loci.parquet'")
 dump(c,"""with m as (select ver,old_id,count(*) orig_size,count(new_id) mapped,count(distinct new_id) destinations from rel group by 1,2),
  n as(select ver,old_id,new_id,fid,count(*) members from rel group by 1,2,3,4)
  select n.*,orig_size,mapped,destinations,case when new_id is null then 'no_shared_member' when destinations>1 then 'split' when old_id=new_id then 'representative_retained' else 'changed_representative' end as relation from m join n using(ver,old_id)""",d/'changes.parquet')
 dump(c,f"""select r.* exclude(unmodified_row),j.* exclude(ver,old_id) from req r left join '{d}/changes.parquet' j using(ver,old_id) order by source_file,original_row::int,members desc""",d/'requested_changes.tsv')
 dump(c,"""select ver,old_id,historical_group,current_group,is_anchor,fate,count(*) n_orfs,count(distinct window_id) windows_n,count(distinct mag_key) mags from loc group by all order by 1,2,3,4,5,6""",d/'loci_fate.tsv')
 dump(c,"""with q as (select distinct ver,old_id,new_id,fid from rel)
 select * from q left join sig using(fid) order by 1,2,3,5""",d/'current_single.tsv')
 dump(c,"""with x as(select ver,old_id,count(*) all_members,count(new_id) mapped,count(distinct new_id) dest from rel group by 1,2),
 y as(select ver,old_id,count(distinct window_id) hist_windows,count(distinct window_id)filter(fate='retained_primary') primary_windows,count(distinct window_id)filter(fate='center_outside_definition') outside_windows,count(distinct window_id)filter(fate='changed_sampling') sampling_windows from loc group by 1,2)
 select r.* exclude(unmodified_row),x.* exclude(ver,old_id),y.* exclude(ver,old_id) from req r left join x using(ver,old_id) left join y using(ver,old_id) order by source_file,original_row::int""",d/'requested_summary.tsv')
 qc=e("select ver,count(*),countif(position_retained and not same_aa),countif(position_retained and not same_position) from loc group by 1").fetchall()
 missing=e("select distinct ver,old_id from req anti join rel using(ver,old_id)").fetchall()
 put(d/'DONE.json',dict(utc=now(),n=len(ids),missing=missing,locus_QA=qc,description='Old records identify families. Full historical family neighborhoods across all strata are kept once per unique family, never summed over requests. Per-stratum original selection preserved in requests.tsv. Join on full AA SHA and genomic position, no short-ID joins.'))
 print(qc,missing)
if __name__=='__main__':main()
