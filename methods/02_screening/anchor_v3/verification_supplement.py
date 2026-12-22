from base import *
import psutil,fcntl
j=B/'independent_checks_20261215'
lock=open(j/'verification.lock','a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
assert not (j/'VERIFIED.json').exists()
def hash_file(p):
 h=hashlib.sha256()
 with open(p,'rb')as f:
  for b in iter(lambda:f.read(2**20),b''):h.update(b)
 return h.hexdigest()
for k in ['GAMMA','GEOMETRY','BETA']:assert (j/(k+'_DONE.json')).exists()
pr=[]
for p in [B/'logs/member_jk_live.json',*sorted(j.glob('*/EPA.json'))]:
 r=json.load(open(p))
 try:
  proc=psutil.Process(r['pid']);live=proc.create_time()==r['born']and proc.username()==r['owner']and proc.cmdline()==r['cmd']
 except psutil.NoSuchProcess:live=False
 assert not live
 if p.name=='EPA.json':assert r['exit']==0 and r['cmd']==r['submitted']and r['n']+r['reuse']==61646
 pr.append(dict(name=p.parent.name,pid=r['pid'],owner=r['owner'],born=r['born'],cmd=r['cmd'],live=live,exit=r.get('exit','controller done receipt')))
assert len(pr)==11
put(j/'handles.json',pr)
c=db(4);e=c.execute
e(f"create table b as select * from '{j}/beta_members_jk.parquet'")
e(f"create table g as select * from '{j}/gamma_members.parquet'")
e(f"create table s as select * from '{j}/gamma_geometry_loci.parquet'")
e(f"create view v as select *,regexp_extract(filename,'/([^/]+)/calls.tsv$',1) tag from read_csv_auto('{j}/*/calls.tsv',delim='\t',header=true,filename=true)")
e("""create table counts as select aln,count(distinct tag) nt,countif(hydro)nf,countif(hydro and weight>=0.70) nh,countif(not hydro and weight>=0.70) nc,min(margin) mn,countif((hydro and margin>0) or (not hydro and margin<0))errs from v group by 1""")
assert e("select count(*),min(nt),max(nt),sum(errs) from counts").fetchone()==(61646,10,10,0)
assert e("select count(*),countif(nf<>jk_flips or nh<>jk_high or nc<>jk_alt or abs(mn-min_delta)>1e-6) from b join counts using(aln)").fetchone()==(96441,0)
assert e("select count(*),countif(positive_after*10<comp_after*11 or flip_block is null)from g where flip_both").fetchone()==(4187,0)
assert e("select count(*),countif(g.flip_block<>s.flip_block or g.clear_other_flags<>s.clear_other_flags)from g join s using(shard,query_id) where g.flip_both").fetchone()==(4187,0)
assert e("select count(*) from g join b using(shard,query_id)").fetchone()[0]==0
e("create view originalanchors as select * from 'deliverables/anchors_v3.parquet'")
for name,n in [('b',96441),('g',129902),('s',7623)]:
 assert e(f"select count(*) from {name} x join originalanchors v using(shard,query_id,aa_sha256,mag_key)where v.lane='"+('beta' if name=='b' else 'gamma')+"'").fetchone()[0]==n
dump(c,"""select strict_context,model,count(*) loci,count(distinct aa_sha256) aa,count(distinct domain) domains,countif(jk_flips>0) flipped,countif(jk_high>0) high,countif(diagnostic_support) supported,countif(jk_flips>0 and r70 and full_window) flip70,countif(jk_flips>0 and r90 and full_window) flip90,countif(jk_flips>0 and member_call='unresolved_both') unresolved_flip,countif(member_call='unresolved_both'and jk_flips=0 and min_delta>=ln(100)) unresolved_margin,countif(diagnostic_support and r70 and full_window) support70,countif(diagnostic_support and r90 and full_window) support90 from b group by all order by 1 desc,2""",str(j/'beta_models.tsv'))
dump(c,"""select b.shard,b.query_id,b.aa_sha256,b.model,b.strict_context,b.member_call,b.block_flips,b.block_high,b.max_hyd_lwr,b.min_delta,b.t10_LWR,b.t14_LWR,b.r70,b.r90,b.full_window from b where jk_flips>0 or member_call='direct_veto' order by b.strict_context desc,b.max_hyd_lwr desc,b.shard,b.query_id""",str(j/'beta_disagreement.tsv'))
dump(c,"""select s.strict_context,s.flip_block,s.robust,s.min_support_blocks,s.clear_other_flags,count(*) loci,count(distinct s.aa_sha256) aa,count(distinct s.mag_key) mags,countif(s.r70 and s.full_window) w70,countif(s.r90 and s.full_window) w90 from s group by all order by 1 desc,2,3 desc,4 desc,5 desc""",str(j/'gamma_joint.tsv'))
dump(c,"""select b.shard,b.query_id,b.mag_key,b.aa_sha256,b.flip_block,b.flip_source,b.rivals,b.positive_after,b.comp_after,s.min_support_blocks,s.min_template_votes,b.r70,b.r90,b.full_window from g b join s using(shard,query_id)where s.robust and s.clear_other_flags and s.min_support_blocks>=2 order by b.shard,b.query_id""",str(j/'gamma_review.tsv'))
dump(c,"""select d.block_n,s.stable_geo,s.stable_margin,s.robust,count(*) loci,count(distinct s.aa_sha256) aa,count(distinct s.mag_key) mags,countif(s.r70 and s.full_window) w70,countif(s.r90 and s.full_window) w90 from s join read_csv_auto('deliverables/dependence_gamma.tsv',delim='\t',header=true) d using(aa_sha256) where s.strict_context group by all order by 1,4 desc""",str(j/'gamma_core_comparison.tsv'))
est=['context/s4_enrichment/PRIMARY_THREE.json','context/s5_controls/CONTROL_STOP.json','deliverables/anchors_v3.parquet','deliverables/beta_members.parquet']
hist={r.split('\t')[0]:r.strip().split('\t')[2]for r in open('deliverables/server_files.tsv')}
frozen={p:hash_file(p)for p in est}
assert all(frozen[p]==hist[p]for p in est)
codes=[B/'code'/n for n in ['base.py','member_jk.py','gamma_negative.py','gamma_geometry.py','verification_supplement.py']]
entries=[x for x in j.rglob('*') if x.is_file()and x.suffix in ['.tsv','.parquet','.jplace','.json','.afa','.log','.md']]+codes+[B/'logs/member_jk_live.json',B/'logs/member_jk.out',*sorted((B/'logs').glob('gamma_negative_*.log')),*sorted((B/'logs').glob('gamma_geometry_*.log'))]
receipt=[dict(path=str(p.relative_to(B)),bytes=p.stat().st_size,sha256=hash_file(p)) for p in sorted(entries)]
tab(j/'checks_files.tsv',receipt)
put(j/'VERIFIED.json',dict(utc=now(),complete=True,supplement_files=len(receipt),bytes=sum(x['bytes']for x in receipt),immutable_S5_and_anchor_checks=frozen,original_qa_reused=True,new_qa_sample=False,beta_rows=96441,gamma_rows=129902,geometry_rows=7623,placement_observations=616460,individual_call_aggregation_discrepancies=0,live_handles=0))
print((j/'VERIFIED.json').read_text());print((j/'geometry_summary.tsv').read_text())
