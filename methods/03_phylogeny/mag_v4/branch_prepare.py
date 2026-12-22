from common import *
from post import waitstage
out=Path('s4/comparison');out.mkdir(exist_ok=True)
groups='CsoSCA alpha_HHQ beta delta gamma iota_LCIP iota_MICAH zeta theta'.split()
def compute(g):
 dest=out/g;dest.mkdir(exist_ok=True)
 if (dest/'DONE.json').exists():return
 d=Path('s4')/g/'branch_core50'
 c=db(3,6);e=c.execute
 e(f"""create table loc as select k.*,a.genus,a.phylum,a.study_id,a.mag_key,a.full_window,a.paired,a.r70,a.r90,a.species_cluster,a.GUNC_status,a.contig,
 count(*)over(partition by k.query_id) copies
 from '{d}/loci.parquet' k join 's1/anchors.parquet' a using(query_id)""")
 # Define terminal partition exactly once from sequence support. Integrate over alternative placement edges; no context-based reassignment.
 e(f"create table term as select * from read_csv('{d}/splits.tsv',header=true,delim='\t') where terminal_strong=1")
 e(f"""create table sides as select l.*,s.branch split_id,s.side,s.mass,s.unassigned from loc l join '{d}/sister_members.parquet' s using(leaf) semi join term t on t.branch=s.branch""")
 dum=f"""select * from sides"""
 dump(c,dum,dest/'sides.parquet')
 e("""create table assignments as select query_id,any_value(tree) tree,any_value(CA_class) CA_class,any_value(mag_key)mag_key,max(copies) domains,any_value(full_sha)full_sha,
 count(branch) n_placed,count(distinct branch)n_assigned,
 case when count(branch)=count(*) and count(distinct branch)=1 then min(branch) else null end branch,
 case when count(distinct branch)>1 then 'discordant_domain' when count(branch)<count(*) then 'insufficient_inside_mass' when count(*)>1 then 'multi_domain_concordant' else 'single_domain' end reason
 from loc group by 1""")
 dump(c,"from assignments",dest/'terminal.parquet')
 # Sister contrasts use complete domains with the same assignment. Full biological locus counts are separate.
 dump(c,"""with ok as (select split_id,query_id,min(side) side from sides group by 1,2 having count(*)=max(copies) and min(side)=max(side))
 select distinct s.tree,s.split_id,s.side,s.query_id,s.full_sha,s.mag_key,s.genus,s.phylum,s.study_id,s.CA_class,s.full_window,s.r70,s.r90,s.paired,s.species_cluster
 from sides s join ok using(split_id,query_id,side)""",dest/'sister_loci.parquet')
 cmp=e(f"""select count(*),count(branch),countif(domains>1),countif(reason='discordant_domain'),count(distinct branch) from assignments""").fetchone()
 assert cmp[0]==load(d/'DONE.json')['counts'][1]
 put(dest/'DONE.json',dict(utc=now(),counts=cmp))
 print(now(),g,cmp,flush=True)
def summary():
 c=db(3,6);e=c.execute
 for k in ('terminal','sister_loci'):
  dump(c,f"from '{out}/*/{k}.parquet'",out/(k+'.parquet'))
 a=e(f"select count(*),count(distinct query_id),count(branch) from '{out}/terminal.parquet'").fetchone()
 assert a[0]==a[1] and a[0]<=110679
 dump(c,f"""select a.query_id,a.CA_class,a.mag_key,a.contig,a.aa_sha256,a.full_window,a.r70,a.paired,t.tree,t.branch,t.domains,coalesce(t.reason,'no_comparable_domain') as assignment_status
 from 's1/anchors.parquet' a left join '{out}/terminal.parquet' t using(query_id)""",out/'all_loci.parquet')
 dump(c,f"""select CA_class,assignment_status,count(*)n,count(branch)assigned,countif(full_window)full_window,countif(r70 and paired) paired70,countif(r70 and paired and branch is not null)paired_assigned from '{out}/all_loci.parquet' group by 1,2 order by 1,2""",out/'coverage.tsv')
 put(out/'DONE.json',dict(utc=now(),terminal=a,groups=groups,rule='terminal strong split; use single domain or all domains agreeing, boundary edges excluded. Other loci retained with reason.'))
if __name__=='__main__':
 for g in groups:
  if g=='theta':waitstage('branch_theta')
  compute(g)
 summary()
