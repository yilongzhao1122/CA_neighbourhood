from base import *
import concurrent.futures as cf
d=J/'s6/models';c=db(6);e=c.execute
sql="""select sid,left(family_id,12)fid,family_id from 'screen/full.parquet' where status0='test'and cohort=70 and discovery_layer and not is_housekeeping_control and not is_known_marker and screening_result<>'eligible'"""
jobs=[]
for sid,fid,f in e(sql).fetchall():
 p=d/f'{sid}_{fid}_late';p.mkdir(exist_ok=True)
 e(f"""create or replace table z as select 'r'||row_number()over(order by w.window_id)cell_id,w.genus,w.study_id study,w.is_anchor,r.species_cluster_size as size,1 n,(h.window_id is not null)::int y from 'exact/membership.parquet'w join (select window_id,species_cluster_size from 'results/matched.parquet')r using(window_id)left join(select window_id from 'screen/hits.parquet'where sid={sid} and family_id='{f}')h using(window_id)where w.sid={sid}""")
 dump(c,"select *exclude(y)from z order by substring(cell_id,2)::int",str(p/'base.tsv'));dump(c,f"select '{fid}'pattern_id,cell_id,y successes from z where y=1",str(p/'events.tsv'));jobs.append((p,'binary','res'))
for t in ['binary','check']:
 code=(d/(t+'.R')).read_text().replace('optimizer="bobyqa",optCtrl=list(maxfun=100000,rhoend=1e-9)','optimizer="nloptwrap",optCtrl=list(maxeval=100000,xtol_abs=1e-10,ftol_abs=1e-10)').replace('method="Richardson"','method="Richardson",method.args=list(d=0.02,r=5)')
 (d/('alt_'+t+'.R')).write_text(code)
 ids=['588_ae957ffee5c2','2_1bff5c91d34f','5_ef155c8bff7f','588_7c7c29bfaba1','2_d815a9628a67']if t=='binary'else ['588_d815a9628a67']
 jobs +=[(d/(id+'_'+t),'alt_'+t,'alt')for id in ids]
def run(job):
 p,t,o=job;file=p/(o+'.tsv')
 if not file.exists():
  with (p/(o+'.log')).open('a')as log:subprocess.run(['Rscript','--vanilla',d/(t+'.R'),'base.tsv','events.tsv',file],cwd=p,stdout=log,stderr=log,check=True,env=dict(os.environ,OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1'))
 return dict(dataset=p.name,method=t,**next(rows(file)))
with cf.ThreadPoolExecutor(9)as pool:tab(d/'audit.tsv',pool.map(run,jobs))
put(d/'AUDIT_DONE.json',dict(utc=now(),jobs=len(jobs)))

