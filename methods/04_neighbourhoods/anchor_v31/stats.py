"""Exact conditional one-sided tests. No permutation reruns. One BH family per stratum."""
from base import *
import sys,math,fcntl,concurrent.futures as ft
from fractions import Fraction
from collections import Counter,defaultdict
from math import log10
src=C/'s4_enrichment/methods/exact.py'
source=src.read_text()
body=source[source.index('from fractions import Fraction'):source.index('import fcntl')]
exec(compile(body,str(src),'exec'))
def sel(c,d,centers,special=None):
 e=c.execute
 e(f"create view w as select * from '{centers}' where resolved and nullif(trim(genus),'') is not null and nullif(trim(study_id),'') is not null")
 entries=[]
 for code,k in [('70','main70_5'),('90','sensitivity90_5')]:
  for level,val,cond in [('control','CsoSCA','CsoSCA_control_stratum=1'),('class','beta',"CA_class='beta'"),('pooled','alpha_beta_gamma','true'),('class','alpha',"CA_class='alpha'"),('class','gamma',"CA_class='gamma'"),('hydrolase_negative','alternative','true'),('sensitivity','beta_ordinary_supported',"CA_model_subclass='beta' and diagnostic_support"),('sensitivity','gamma_stable','gamma_robust'),('sensitivity','gamma_multi','gamma_multiblock'),('sensitivity','gamma_joint','gamma_multiblock and gamma_robust'),('sensitivity','beta_ordinary',"CA_model_subclass='beta'")]:
   lay="analysis_layer='hydrolase_negative'" if level=='hydrolase_negative' else "analysis_layer='strict_CA'"
   entries.append(f"select '{code}' cohort,'{level}' as stratum_level,'{val}' as stratum_value,window_id from w where {lay} and {k}=1 and {cond}")
  entries.append(f"select '{code}','subgroup',CA_subgroup,window_id from w where {k}=1 and analysis_layer='strict_CA' and CA_subgroup is not null")
 if special:entries.extend(special)
 e("create table temp0 as "+" union all ".join(entries))
 e("create table sets as select dense_rank()over(order by cohort,stratum_level,stratum_value)::integer sid,*from temp0")
 e("""create table plan as select sid,cohort,stratum_level,stratum_value,count(*)::bigint n,sum(is_anchor)::bigint na,count(distinct genus) ng,count(distinct study_id) ns,count(distinct mag_key) nm, count(distinct matched_anchor_locus_id) ngr from sets join w using(window_id)group by all""")
 assert not e("select *from plan where na*6<>n or na<>ngr").fetchall()
 assert not e("select sid,window_id from sets group by all having count(*)<>1 limit 1").fetchall()
 dump(c,"select *from plan order by sid",str(d/'plan.tsv'))
 dump(c,"""select sid,window_id,matched_anchor_locus_id,mag_key,is_anchor,genus,phylum,study_id from sets join w using(window_id)""",str(d/'membership.parquet'))
def job(params):
 d,name,ids,fb,fc,old=params
 done=d/(name+'.json');result=d/(name+'.parquet')
 if done.exists():return json.load(open(done))
 c=db(4);e=c.execute
 WID=str(d/'membership.parquet')
 e(f"""create table w as select *,count(*)over(partition by sid,genus)::int nn,sum(is_anchor)over(partition by sid,genus)::int aa from '{WID}' where sid in ({','.join(map(str,ids))})""")
 e(f"create view pl as select * from read_csv_auto('{d}/plan.tsv',delim='\t',header=true)")
 e(f"create view pres as select * from '{fb}'")
 e(f"create view cat as select * from '{fc}'")
 e("""create table detail as select sid,family_id,genus,any_value(nn) nn,any_value(aa) aa,count(*)::int t,sum(is_anchor)::int z from w join pres using(window_id) group by all""")
 e("""create table counts as select sid,family_id,sum(t)::int npos,sum(z)::int ap,countif(z>0)::int ag from detail group by all""")
 e("""create table rad as select sid,family_id,count(distinct phylum)::int ph,count(distinct study_id)::int studies,count(distinct mag_key)::int mags from w join pres using(window_id) where is_anchor=1 group by all""")
 mass=defaultdict(Counter);probs=defaultdict(dict)
 for sid,n in e("select sid,count(*) from counts where ap=0 group by all").fetchall():
  mass[sid][Fraction(1)]+=n
 q=e("""select d.sid,d.family_id,any_value(k.ap),list([d.nn,d.aa,d.t])from detail d join (select *from counts where ap>0) k using(sid,family_id)group by d.sid,d.family_id""")
 while True:
  batch=q.fetchmany(4000)
  if not batch:break
  for sid,fid,obs,parts in batch:
   v=exact_tail(tuple(sorted(map(tuple,parts))),obs)
   mass[sid][v]+=1;probs[sid][fid]=v
 assert set(ids)==set(mass)
 e("create table lut(sid int,p_group int,P_precise varchar,q_precise varchar,log10_P double,log10_q double,pass_q boolean,house_alarm boolean,multiplicity int)")
 e('create table map(sid int,family_id varchar,p_group int)')
 def insert(tab0,l):
  if l:e('insert into '+tab0+' select '+','.join('unnest(?)'for _ in l[0]),[list(v)for v in zip(*l)])
 vals=[];m=[]
 for s,h in mass.items():
  bh=bh_probs(h)
  for p,(idx,q) in bh.items():
   vals.append((s,idx,fulltext(p),fulltext(q),log10(p.numerator)-log10(p.denominator),log10(q.numerator)-log10(q.denominator),q<Fraction(1,100),q<=Fraction(1,10),h[p]))
  for fid,v in probs[s].items():
   m.append((s,fid,bh[v][0]))
   if len(m)==50000:insert('map',m);m=[]
 insert('map',m);insert('lut',vals)
 e("create table final as select a.*,coalesce(b.p_group,sum(1)over(partition by sid))::integer as p_group from counts a left join map b using(sid,family_id)")
 assert e("select count(*)from final where ap>0").fetchone()[0]==e("select count(*)from map").fetchone()[0]
 dump(c,"select *from lut order by sid,p_group",str(d/(name+'.prob.parquet')))
 e("""create temp view scored as select a.sid,family_id,ap anchor_positive,npos-ap control_positive,na anchor_windows,n-na control_windows,ap::double/na-(npos-ap)::double/(n-na) prevalence_difference,ag anchor_genera,coalesce(ph,0) anchor_phyla,coalesce(studies,0) anchor_studies,coalesce(mags,0) anchor_mags,unique_AA_members,is_known_marker,is_housekeeping_control,accepted_family_tags,p_group,log10_P,log10_q,pass_q,house_alarm,
 row_number()over(partition by a.sid order by p_group,ap*6-npos desc,family_id)enrichment_rank,count(*)over(partition by a.sid) tested_families
 from final a join lut using(sid,p_group) join pl using(sid) join cat using(family_id)left join rad using(sid,family_id)""")
 dump(c,"select *,enrichment_rank::double/tested_families enrichment_rank_fraction from scored order by sid,enrichment_rank",str(result))
 n=e("select count(*)from counts").fetchone()[0]
 assert n==sum(sum(z.values())for z in mass.values())==e(f"select count(*)from '{result}'").fetchone()[0]
 if old:
  ck=e(f"""select count(*),countif(anchor_positive<>oldap or control_positive<>oldcp or abs(log10_q-oldq)>1e-7 or enrichment_rank<>oldrank) from '{result}' join (select family_id,log10_q oldq,anchor_positive oldap,control_positive oldcp,enrichment_rank oldrank from '{old}')using(family_id)""").fetchone()
  assert ck==(n,0),ck
 r=dict(utc=now(),chunk=name,rows=n,ids=ids,probabilities=len(vals),crosscheck=old)
 put(done,r);c.close();print(now(),name,n,len(ids),flush=True);return r
def batches(d,fb,fc,reuse=None):
 jobs=[];sm=[];k=0
 def add(v):
  name='chunk_%04d'%len(jobs)
  jobs.append((d,name,v,fb,fc,None))
 for x in sorted(rows(d/'plan.tsv'),key=lambda v:-int(v['na'])):
  sid=int(x['sid']);n=int(x['na'])
  if reuse and reuse(x):continue
  if n>=1100:add([sid]);continue
  sm.append(sid);k+=n
  if k>=1600:add(sm);sm=[];k=0
 if sm:add(sm)
 return jobs
def report(c,d):
 e=c.execute
 paths=sorted(str(p)for p in d.glob('chunk_*.parquet')if '.prob.'not in p.name)
 lp=sorted(str(p) for p in d.glob('chunk_*.prob.parquet'))
 c.read_parquet(paths).create_view('tests');c.read_parquet(lp).create_view('prob')
 e(f"create table pl as select * from read_csv_auto('{d}/plan.tsv',delim='\t',header=true)")
 e("create view fullt as select *from tests join pl using(sid) join prob using(sid,p_group,log10_P,log10_q,pass_q,house_alarm)")
 assert e("select count(*) from tests").fetchone()==e("select count(*)from fullt").fetchone()==e("select sum(multiplicity)from prob").fetchone()
 assert e("select count(distinct sid) from tests").fetchone()==e("select count(*)from pl").fetchone()
 dump(c,"""select sid,cohort,stratum_level,stratum_value,na,ng,ns,nm,count(*) tested,countif(is_housekeeping_control) housekeeping,countif(is_housekeeping_control and house_alarm) house_alerts,countif(is_housekeeping_control and pass_q and anchor_genera>=5 and anchor_phyla>=3) house_joint from fullt group by all order by sid""",str(d/'denominators.tsv'))
 dump(c,"select *from fullt where is_housekeeping_control order by sid,enrichment_rank",str(d/'housekeeping.parquet'))
 dump(c,"""select *from fullt where is_housekeeping_control and house_alarm order by sid,enrichment_rank""",str(d/'house_alerts.tsv'))
 dump(c,"""select sid,cohort,stratum_value,marker,family_id,anchor_positive,control_positive,anchor_windows,control_windows,anchor_genera,anchor_phyla,P_precise,q_precise,enrichment_rank,tested_families,prevalence_difference>0 and (case when marker='CynS'then pass_q else enrichment_rank_fraction<=0.01 end)passed from (select *,unnest(string_split(accepted_family_tags,';'))marker from fullt where stratum_value in ('CsoSCA','beta'))where (marker in ('CsoS2','BMC_shell','RbcL')and stratum_value='CsoSCA')or(marker='CynS'and stratum_value='beta')order by cohort,marker,enrichment_rank""",str(d/'markers.tsv'))
 pos={}
 for r in rows(d/'markers.tsv'):
  if r['cohort']=='70':pos.setdefault(r['marker'],r)
 print([(k,v['anchor_positive'],v['control_positive'],v['q_precise'],v['enrichment_rank'])for k,v in pos.items()])
 put(d/'EXACT_DONE.json',dict(utc=now(),method_sha=sha(body),family_rows=e("select count(*)from tests").fetchone()[0],strata=e("select count(*)from pl").fetchone()[0],markers=pos,house=e("select count(*),countif(house_alarm),count(distinct family_id)filter(where house_alarm),count(distinct sid) filter(where house_alarm)from tests where is_housekeeping_control").fetchone(),masked_unknowns=True))
def hist():
 assert (Y/'DONE.json').exists()
 d=Y/'exact';d.mkdir(exist_ok=True)
 lock=open(d/'queue.lock','a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
 if (d/'EXACT_DONE.json').exists():return
 c=db(5)
 if not (d/'membership.parquet').exists():sel(c,d,Y/'retained.parquet')
 def reuse(x):
  if not(x['stratum_value']=='CsoSCA' and x['cohort']=='70'):return False
  sid=int(x['sid']);o=C/'s4_enrichment/exact/strata/3a2174b3081c2c260812bb0b'
  if (d/'chunk_reuse.json').exists():return True
  oldw=C/'s4_enrichment/strata'/o.name/'analyzed_windows.parquet'
  assert c.execute(f"select count(*) from '{d}/membership.parquet' w join '{oldw}' using(window_id,matched_anchor_locus_id,mag_key,genus,study_id,is_anchor)where sid={sid}").fetchone()[0]==2238
  dump(c,f"""select {sid}::int sid,ind::int p_group,P_precise,q_precise,log10_P,log10_q,pass_q,q_exact<=.1 house_alarm,multiplicity from '{o}/discrete_p.parquet'""",str(d/'chunk_reuse.prob.parquet'))
  dump(c,f"""with rad as(select family_id,count(distinct study_id)::int studies,count(distinct mag_key)::int mags from '{F}/window_family_presence.parquet' join '{oldw}' using(window_id)where is_anchor=1 group by 1)
  select {sid}::int sid,family_id,anchor_positive,control_positive,anchor_windows,control_windows,prevalence_difference,anchor_genera,anchor_phyla,coalesce(studies,0) anchor_studies,coalesce(mags,0) anchor_mags,unique_AA_members,is_known_marker,is_housekeeping_control,accepted_family_tags,p_group,log10_P,log10_q,pass_q,q<=.1 house_alarm,enrichment_rank,25163 tested_families,enrichment_rank_fraction from '{o}/exact.parquet'left join rad using(family_id)""",str(d/'chunk_reuse.parquet'))
  put(d/'chunk_reuse.json',dict(ids=[sid],rows=25163,source=o));return True
 jobs=batches(d,F/'window_family_presence.parquet',F/'family_catalog.parquet',reuse)
 print(now(),len(jobs))
 with ft.ProcessPoolExecutor(max_workers=4)as pool:list(pool.map(job,jobs))
 report(c,d);print('history exact OK',now())
if __name__=='__main__':hist()
