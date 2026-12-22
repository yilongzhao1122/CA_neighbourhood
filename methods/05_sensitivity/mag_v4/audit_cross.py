from common import *
z=Path('s6/guide')
c=db(3,7);e=c.execute
pids=(__CA_PATTERN_011__,__CA_PATTERN_006__,__CA_PATTERN_005__,__CA_PATTERN_012__,5342264,__CA_PATTERN_013__,__CA_PATTERN_014__,__CA_PATTERN_015__,__CA_PATTERN_009__,__CA_PATTERN_004__,__CA_PATTERN_001__,__CA_PATTERN_002__,__CA_PATTERN_003__,__CA_PATTERN_008__,__CA_PATTERN_016__,__CA_PATTERN_017__,__CA_PATTERN_018__,__CA_PATTERN_019__,__CA_PATTERN_020__,__CA_PATTERN_021__)
e(f"create table h as select pid,wid,mask from 's2/union/hits.parquet'where pid in {pids}")
e("create temp table split98 as select * from 's4/sisters/design.parquet' where contrast=98")
e("""create table raw as select x.query_id,x.CA_class,x.mag_key,x.wid,x.branch,x.full_window,x.r70,x.paired,
 d.target is not null paired70,x.genus,x.study_id,x.GUNC_status,x.CA_subgroup,
 p.target is not null main70,p.m as main_m,
 b.target is not null in_branch,b.m as branch_m,
 sg.target is not null in_subgroup,mg.target is not null pooled,
 r.target is not null as main90,v.a as side98,v.sha_pick
 from 's4/atlas/loci.parquet'x left join 's1/design70.parquet'd on x.query_id=d.target
 left join 's3/union/primary/class/membership.parquet'p on x.query_id=p.target and p.t=1
 left join 's3/union/primary/branch/membership.parquet'b on x.query_id=b.target and b.t=1
 left join 's3/union/primary/subgroup/membership.parquet'sg on x.query_id=sg.target and sg.t=1
 left join 's3/union/primary/pooled/membership.parquet'mg on x.query_id=mg.target and mg.t=1
 left join 's3/union/quality90/class/membership.parquet'r on x.query_id=r.target and r.t=1
 left join split98 v on x.query_id=v.query_id""")
r=e("select count(*),count(distinct query_id),countif(paired70),countif(main70),countif(in_branch),countif(in_subgroup),countif(pooled),countif(main90),sum(side98),sum(1-side98)from raw").fetchone()
print(r,flush=True);assert r==(110679,110679,23826,21528,4262,23330,19223,19056,160,15013)
dump(c,"from raw order by query_id",z/'roles.parquet')
dump(c,"select h.pid,h.mask,q.*exclude(CA_subgroup),q.CA_subgroup from h join raw q using(wid)order by pid,query_id",z/'key_occurrences.tsv')
dump(c,"""select x.*exclude(CA_subgroup),v.query_id as side98_other_site,v.a as side98_other_side,w.target main_same_mag_beta,
 h.pid is not null has___CA_PATTERN_008__,t.pid is not null has___CA_PATTERN_016__
 from raw x left join split98 v on x.mag_key=v.mag_key and x.query_id<>v.query_id
 left join 's3/union/primary/class/membership.parquet'w on w.stratum='beta'and w.t=1 and x.mag_key=w.mag_key
 left join(from h where pid=__CA_PATTERN_008__)h on h.wid=x.wid left join(from h where pid=__CA_PATTERN_016__)t on t.wid=x.wid
 where x.branch='beta_0b3813ba2a8a65fb' or x.side98=1 or h.pid is not null or t.pid is not null order by x.query_id""",z/'beta_detail.tsv')
e("create view vals as from read_csv('s6/guide/beta_detail.tsv',header=true,delim='\t',nullstr='NA',sample_size=-1)")
dump(c,"""select branch,full_window,paired70,main70,in_branch,side98,count(*) as n,
 countif(has___CA_PATTERN_008__) as hit___CA_PATTERN_008__,countif(has___CA_PATTERN_016__)as hit___CA_PATTERN_016__,countif(side98_other_site is not null)other_in_98,
 countif(main_same_mag_beta<>query_id) other_in_primary from vals group by all order by 1,2,3,4,5,6""",z/'beta_differences.tsv')
dump(c,"""with a as (select distinct pid,CA_class from h join raw using(wid)), p as (select pid,CA_class,count(*) visible_hit,
 countif(full_window)hit_full,countif(paired70)hit_paired,countif(main70)hit_main,countif(in_branch)hit_branch,countif(in_subgroup)hit_subgroup,countif(pooled)hit_pooled,countif(main90)hit_main90,
 countif(side98=1) hit_side98,countif(side98=0)hit_opposite98 from h join raw using(wid) group by all)
 select * from p order by 1,2""",z/'role_counts.tsv')
q=e("""select count(*),countif(hit_main<>b.pos_t) from read_csv('s6/guide/role_counts.tsv',header=true,delim='\t')a join 's5/fixed/book.parquet'b on a.pid=b.pid and a.CA_class=b.stratum""").fetchone();assert q[1]==0
u=e("""select count(*)filter(where in_branch),countif(in_branch and has___CA_PATTERN_008__),countif(side98=1 and has___CA_PATTERN_008__),countif(in_branch and has___CA_PATTERN_016__)
 from vals where branch='beta_0b3813ba2a8a65fb'""").fetchone()
print('n',q,u,flush=True);assert u==(217,161,120,9)
six=e("""select countif(side98=1),countif(side98=0) from raw semi join (select wid from h where pid in (__CA_PATTERN_017__,__CA_PATTERN_018__,__CA_PATTERN_019__,__CA_PATTERN_020__,__CA_PATTERN_021__,__CA_PATTERN_008__))g using(wid)""").fetchone()
assert six==(126,52),six
assert not e("""select 1 from read_csv('s6/guide/role_counts.tsv',header=true,delim='\t') r join read_csv('s5/nar/six.tsv',header=true,delim='\t') s on r.pid=s.pid and r.CA_class=s.stratum where s.x_a<>r.hit_side98 or s.x_b<>r.hit_opposite98 """).fetchall()
expr=' union all '.join(f"select '{k}' as scale,* from 's4/hosts/{k}_sensitivity.parquet'"for k in ['tight','broad'])
e('create view hf as '+expr)
dump(c,f"select *from hf where pid in {pids} order by 1,2,3",z/'host_cases.tsv')
dump(c,"""select scale,a.stratum,count(*) tests,any_value(g) units,min(nt)nt,countif(delta_pp>0) positives,
 countif(lo_pp>0)pos_lo,countif(delta_pp>0 and min_including_unaffected>0) all_loo_pos,
 countif(b.bh<=.05) bh05,countif(b.bh<=.05 and lo_pp>0) bh_pos_lo,countif(b.bh<=.05 and min_including_unaffected>0)bh_loo_pos
 from hf a join (select pid,stratum,bh from 's5/fixed/book.parquet')b using(pid,stratum)group by 1,2 order by 1,2""",z/'host_summary.tsv')
dump(c,"""select a.contrast,a.pid,'beta' as stratum,b.x_a,b.n_a,b.x_b,b.n_b,b.pp,b.joint_effective,a.tight_effective,a.broad_effective,a.both_effective,
 a.raw_q,a.genus_q,a.study_q,a.joint_q,a.tight_q,a.broad_q,a.both_q,a.dedup_q,b.raw_by from read_csv('s4/sisters/joint_host.tsv',header=true,delim='\t')a join 's4/sisters/main.parquet'b using(contrast,sid)order by a.pid""",z/'sister_six.tsv')
put(z/'ROLES.json',dict(utc=now(),roles=r,compared=q,beta=u,union_of_six=six,meaning='Roles at the same exact ORF. Lost means not the chosen target, including competing copies. The 98 design chooses one per MAG across two sides before testing. All visible within-key matches are preserved, with no use of neighborhood for selecting the tree.'))
