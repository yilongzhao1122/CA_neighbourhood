from base import *
from stats import exact_tail,fulltext
from fractions import Fraction
from collections import Counter,defaultdict
import math,random,fcntl
d=J/'controls';N=J/'families/verified';a=J/'exact'
lk=open(d/'lock','a');fcntl.flock(lk,fcntl.LOCK_EX|fcntl.LOCK_NB)
assert not(d/'GATE.json').exists() and (a/'EXACT_DONE.json').exists() and (d/'sulfur/DONE.json').exists()
c=db(9);e=c.execute
e(f"create view fp as from '{N}/window_family_presence.parquet'")
e(f"create view pl as from read_csv_auto('{a}/denominators.tsv',delim='\t')")
e("create view w as from 'exact/membership.parquet'")
e("""create table refs as select sid,cohort,stratum_level,stratum_value,na from pl where stratum_level in ('class','pooled','complex','special','subtype','control','hydrolase_negative')or stratum_value in ('beta_ordinary','MICAH_TY','LCIP_TYHS','MICAH_exclusive','iota_any')""")
e("create table keep as select *from w join refs using(sid)")
e("""create table marks as select distinct n.window_id,r.family_tag marker from 'results/window_neighbors.parquet'n join 'families/AA_family_tags.parquet'r using(aa_sha256)where paired and role='known_carbon_metal_marker'""")
e(f"""insert into marks select distinct n.window_id, 'family_'||t.family_tag from fp n join '{N}/family_marker_tags.parquet't using(family_id)where family_tag_accepted and role='known_carbon_metal_marker'""")
e(f"""create table s as select distinct window_id,ko from 'results/window_neighbors.parquet'join {tsv(d/'sulfur/hits.tsv')}using(aa_sha256)where paired""")
e("""insert into marks select *from s union select distinct window_id,'sulfur_panel' from s union select distinct window_id,'sulfate_activation'from s where ko in ('K00955','K00956','K00957','K00958','K00860') union select distinct window_id,'sulfur_reduction'from s where ko in ('K00380','K00381','K00390','K00394','K00395') union select distinct window_id,'sulfate_transport'from s where ko like 'K0204%'""")
e("""insert into marks select distinct window_id,'carboxysome_proxy'from marks where marker in ('CsoS2','BMC_shell','BMC_vertex','CcmM','RbcL')""")
assert not e("select window_id,marker from marks group by all having count(*)>1 limit 1").fetchall()
dump(c,"from marks",'controls/window_markers.parquet')
counts={(i,g):(n,h)for i,g,n,h in e("select sid,genus,count(*),sum(is_anchor)::int from keep group by 1,2").fetchall()}
cells=defaultdict(list)
for i,k,g,r,h in e("select sid,marker,genus,count(*),sum(is_anchor)::int from keep join marks using(window_id)group by 1,2,3").fetchall():cells[i,k].append((*counts[i,g],r,h))
keys=[x[0]for x in e('select distinct marker from marks order by 1').fetchall()]
out=[]
for i,co,lev,val,n in e('from refs order by sid').fetchall():
 for k in keys:
  z=cells[i,k];ap=sum(x[3]for x in z);bp=sum(x[2]for x in z)-ap
  p=exact_tail(tuple(sorted(x[:3]for x in z)),ap) if ap else Fraction(1)
  out.append(dict(sid=i,cohort=co,level=lev,stratum=val,marker=k,anchor_positive=ap,anchor_windows=n,background_positive=bp,background_windows=n*5,difference=ap/n-bp/(n*5),one_sided_P=fulltext(p),kind='descriptive prespecified marker pool, not family discovery q'))
tab(d/'combined_markers.tsv',out)
# Published S5 hydro comparison protocol. No post hoc pass threshold.
e("""create temp table spectra as select cohort,stratum_level='hydrolase_negative' as alt,family_id,sum(is_anchor)::bigint ap,count(*)-sum(is_anchor)bp,any_value(na)as n from keep join fp using(window_id)where stratum_level='hydrolase_negative'or (stratum_level='class'and stratum_value='beta')group by 1,2,3""")
dump(c,"""with g as(select cohort,family_id,sum(if(alt,ap/n,0))x,sum(if(not alt,ap/n,0))y,sum(if(alt,bp/(5*n),0))bx,sum(if(not alt,bp/(5*n),0))by0 from spectra group by 1,2)
 select cohort,sum(abs(x-y))/sum(x+y) bray_curtis_anchor,countif(x>0 and y>0)/countif(x+y>0) jaccard_anchor,sum(abs(bx-by0))/sum(bx+by0) bray_curtis_bg,countif(bx>0 and by0>0)/countif(bx+by0>0) jaccard_bg from g group by 1""",'controls/hydro_comparison.tsv')
dump(c,"""select sid,cohort,stratum_level,stratum_value,housekeeping,house_alerts,house_joint,house_alerts>0 control_warning from pl order by sid""",'controls/strata.tsv')
dump(c,"""select h.sid,h.family_id,h.accepted_family_tags,k.phylum,k.genus,countif(k.is_anchor=1)as ap,countif(k.is_anchor=0)as bp,count(distinct k.study_id) as studies from w k join fp using(window_id)join (select *from 'exact/housekeeping.parquet'where house_alarm)h on h.sid=k.sid and h.family_id=fp.family_id group by all""",'controls/alert_taxa.tsv')
# Independent S5 window audit: reconstruct tags from the raw accession table and compare window presence.
pop=[q for q, in e('select distinct window_id from keep order by 1').fetchall()]
sample=d/'QA_fixed.tsv'
if not sample.exists():tab(sample,({'window_id':k}for k in sorted(random.Random(2026121505).sample(pop,max(200,math.ceil(len(pop)/100))))))
e(f"create view picked as from {tsv(sample)}")
e(f"""create table rec as select distinct n.window_id,m.family_tag as marker from 'windows/current_neighbors.parquet'n semi join picked using(window_id)join 'families/AA_profile_hits.parquet' a using(aa_sha256)join {tsv(J/'families/markers/models.tsv')}m using(accession)where m.role='known_carbon_metal_marker'""")
bad=e(f"""with observed as (select *from marks semi join picked using(window_id)where marker in (select family_tag from {tsv(J/'families/markers/models.tsv')}where role='known_carbon_metal_marker'))
select count(*)from ((from observed except from rec)union all(from rec except from observed))""").fetchone()[0]
put(d/'QA.json',dict(utc=now(),population=len(pop),sample=sum(1 for _ in rows(sample)),mismatches=bad,scope='fixed direct marker ORF/window reconstruction'))
assert bad==0
gates={}
for r in rows(a/'markers.tsv'):
 key=r['cohort']+'_'+r['marker'];gates.setdefault(key,False);gates[key]|=r['passed']=='true'
assert all(gates.get('70_'+z)for z in ('CynS','CsoS2','BMC_shell','RbcL'))
alerts=json.load(open(a/'EXACT_DONE.json'))['house']
obj=dict(utc=now(),positive=gates,house=alerts,house_pass=alerts[1]==0,hydro=list(rows(d/'hydro_comparison.tsv')),decision='No blanket control pass. Keep each alert stratum exploratory. Screen only under user v3.1 authorization. Sensitivity layers are never a primary discovery criterion.',qa=True)
print(obj);put(d/'GATE.json',obj)

