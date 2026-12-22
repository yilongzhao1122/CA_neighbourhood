from core import *
assert Path('state/selectkeys.OK').exists()
d=Path('panel');c=db(12,46);e=c.execute
def save(n,sql):
 p=d/(n+'.parquet')
 if not p.exists():sqlcopy(e,sql,p)
 e(f"create view {n} as from '{p}'")
def val(s):return e(s).fetchone()[0]
e(f"""create temp table layout0 as select p.pid,p.kind,p.rep,p.mask,p.n_windows,[{','.join('p'+str(k)for k in range(20))}] vec from '{B}/s2/union/patterns.parquet'p semi join 'panel/keys_v4.parquet' using(pid) join '{B}/s2/union/matrix.parquet'm on m.wid=p.rep""")
e(f"create temp table famid as from '{B}/s2/union/dict.parquet'")
save('tokens',"""select pid,kind,rep,mask,(if(i<10,i-10,i-9))::smallint rel,vec[i+1] tok,abs(vec[i+1]) fid
 from layout0 cross join range(20) j(i) where mask & (1::bigint<<i)<>0""")
assert val("select count(*) from tokens where fid=0")==0
assert val(f"""select count(*)from (select pid,rel,tok from tokens where kind in (3,4) and pid in (select pid from 'panel/keys_v4.parquet' where key_level='main') except select pid,rel,fid*orientation from '{B}/s5/fixed/tokens.parquet')""")==0
save('layouts',"""select pid,kind,rep,mask,list(tok order by rel) signed_fid,list(rel order by rel) rels,count(*) n_partners,count(*)filter(where rel<0) nl from tokens group by all""")
save('single_map',f"""select p.pid,p.kind,h.fid,if(t.relative_ORF<0,t.relative_ORF,t.relative_ORF)::int rel,t.token,h.ver,h.old_id,h.source_file,h.original_row,h.interpretation from '{B}/s2/union/patterns.parquet'p join '{B}/s2/union/tokens.parquet't on p.rep=t.wid and 1::bigint<<(if(t.relative_ORF<0,t.relative_ORF+10,t.relative_ORF+9))::bigint=p.mask join 'panel/history_keys.parquet'h on abs(t.token)=h.fid where p.kind in (1,2)""")
save('history_all',f"""with u as (select *from '{B}/s3/union/primary/class/single.parquet' union all select *from '{B}/s3/union/primary/class/single_pos.parquet')
 select x.*,u.stratum,u.pos_t,u.pos_b,u.n_t,u.n_b,u.bh,u.by_q from single_map x left join u using(pid)""")
save('man_base',f"""select a.* exclude(selected_because,zero_state,forced,suspected,exclusion_risk,pool_delta_pp),coalesce(nullif(a.selected_because,''),'positive_group_of_selected_pid') selected_because,
 z.reason primary_zero_state,z.exclusion_risk,z.forced,z.suspected,z.pool_delta_pp,if(a.key_level='branch','separate_branch_observation','primary') zero_scope,
 n.prior_marker,n.prior_house,n.prior_unlabelled,n.prior_incomplete,n.prior_multi,n.arrangement as primary_display
 from 'panel/keys_v4.parquet' a left join '{B}/s3/resampling/zeros/tested.parquet'z on a.code=z.stratum and a.pid=z.pid
 left join '{B}/s5/primary_names/part_*.parquet'n on a.code=n.stratum and a.pid=n.pid""")
save('membership',f"""select 'main' key_level,* from '{B}/s3/union/primary/class/membership.parquet' union all
 select 'branch',* from '{B}/s3/union/primary/branch/membership.parquet'""")
if not (d/'positive.parquet').exists():
 e("set max_temp_directory_size='3GB'")
 e(f"""create temp table allowed as select pid,wid,mask from '{B}/s2/union/hits.parquet' semi join layouts using(pid)""")
 print('allowed',val('select count(*)from allowed'))
 e("""create temp table subset as select key_level,stratum,pid,wid,mask,target,mag_key,genus,study_id from allowed join membership using(wid)where t=1""")
 print('subset',val('select count(*)from subset'))
save('positive',"""select * from subset semi join man_base using(pid,key_level,stratum)""")
dif=val("select count(*) from (select key_level,stratum,pid,pos_t from man_base except select key_level,stratum,pid,count(distinct wid) from positive group by all)")
assert dif==0,dif
save('source_orfs',f"""with u as(select distinct wid,mask from positive)
select distinct m.wid,m.center_query_id,m.neighbor_id,m.relative_ORF,m.same_strand,m.fid,m.aa_sha256,m.contig,m.mag_key,m.cds_from,m.cds_to,m.strand,m.partial,m.aa_len,m.excluded from '{B}/s5/members/local.parquet'm join u on u.wid=m.wid and (u.mask & (1::bigint<<(if(m.relative_ORF<0,m.relative_ORF+10,m.relative_ORF+9))::bigint))<>0""")
save('focus_flanks',f"""with ids as (select distinct target from positive where pid in (select pid from read_csv_auto('inputs/02_curated_fixed.tsv',delim='\t'))
 union select center_query_ids from read_csv_auto('inputs/v4_queue.tsv',delim='\t') union select unnest(['__CA_LOCUS_002__','__CA_LOCUS_003__','__CA_LOCUS_004__','__CA_LOCUS_041__']))
 select m.* from '{B}/s5/members/local.parquet' m semi join ids on ids.target=m.center_query_id""")
save('source_ids',"""select fid,bool_or(main) is_key,bool_or(focal) focal,bool_or(extra) supplementary from (
select distinct fid,true as main,false as focal,false as extra from tokens
union all select distinct fid,false,true,true from focus_flanks
union all select f1,false,true,true from 'panel/sbt_variants.parquet'
union all select f2,false,true,true from 'panel/sbt_variants.parquet'
union all select fid,false,true,true from 'panel/history_keys.parquet' where fid is not null)group by fid""")
save('family_map',f"""select t.*,i.family_id,f.n_member,f.n_assigned,f.n_house,f.n_known,f.n_arch,f.n_multi_ko,f.unanimous,f.evidence from source_ids t join famid i using(fid) join '{B}/s5/members/families.parquet' f using(fid)""")
assert val("select count(*) from source_ids")==val("select count(*) from family_map")
save('candidate_manifest',"""with t as (select pid,sum(if(n_house>0,1,0)) household,sum(if(n_known>0,1,0)) markers,sum(if(n_assigned=0,1,0)) unknowns,
 string_agg(concat(if(kind=1,'*',if(kind=5,'pair',if(kind in (2,3,4),cast(rel as varchar),if(rel<0,'up','down')))),if(kind in(1,5,6),'?',if(tok>0,'+','-')),':',coalesce(unanimous,if(n_assigned=0,'未注释家族','未一致命名家族')),'[',family_id,']'),' / ' order by rel) partner_hashes from tokens join family_map using(fid) group by pid)
 select m.*,l.n_partners,l.nl,l.rels,l.signed_fid,t.household,t.markers,t.unknowns,t.partner_hashes from man_base m join layouts l using(pid,kind) join t using(pid)""")
save('components',f"""select m.aa_sha256, m.fid,m.profiles,m.tags,m.house,m.known,m.ko_pass,m.ko_conflict,m.pfam_domains,m.member_label, f.focal,f.family_id=m.aa_sha256 as representative,x.aa_sha256 is not null source_member,y.aa_sha256 is not null near_primary
from '{B}/s5/members/ledger.parquet'm join family_map f using(fid)
left join (select distinct aa_sha256 from source_orfs)x using(aa_sha256) left join(select distinct aa_sha256 from focus_flanks)y using(aa_sha256)""")
assert val('select sum(n_member)from family_map')==val('select count(*)from components')
j={k:val('select count(*)from '+k)for k in ['candidate_manifest','tokens','layouts','positive','source_orfs','focus_flanks','components','family_map','single_map','history_all']}
j.update(utc=now(),signed=val("select count(*)from components where source_member"),main=val("select count(*)from man_base where key_level='main'"),source_positive_errors=dif,pids=val('select count(distinct pid)from man_base'),no_assignment=val("select count(*)from man_base where key_level='main'and primary_display is null"),files={str(p):sha(p) for p in sorted(d.glob('*.parquet'))})
assert j['pids']==j['layouts'] and j['candidate_manifest']==1117778
put(d/'EXTRACT.json',j);print(j)
