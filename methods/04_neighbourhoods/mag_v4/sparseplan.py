from common import *
import numpy as np,pandas as pd
dest=Path('s3/resampling');dest.mkdir(exist_ok=True,parents=True)
def main():
 c=db(5,11);e=c.execute
 design=load('s1/arms/design.json');arms=design['arms'];narm=len(arms)
 assert narm==18 and design['nested']==[1,3,5,10,20]
 e("create table w as select * from read_csv('replay/design70.tsv.gz',delim='\t',header=true) where one_per_class_MAG=1")
 e("""create table t as select a.query_id target_id,a.mag_key,CA_class stratum,study_id,genus,phylum,main70_5,
 w.target is not null original,coalesce(n_pool,0) as n0,coalesce(n_max,0) max_nonoverlap
 from 's1/anchors.parquet' a join 's1/data/p*/pairs.parquet' p on p.target_id=a.query_id left join w on w.target=a.query_id""".replace('a.mag_key,CA_class','a.mag_key,a.CA_class').replace('stratum,study_id,genus,phylum','stratum,a.study_id,a.genus,a.phylum'))
 e("""create table u as select *,row_number()over(order by stratum,mag_key,original desc,sha256('CAv4.1|group|MAGdb_v1.0.0:'||target_id))::int-1 tid,
 dense_rank()over(order by stratum,mag_key)::int-1 magset,dense_rank()over(order by stratum)::int-1 cls from t""")
 ng,nt,ns=e("select count(*),countif(original),count(distinct cls) from u").fetchone();assert (ng,nt,ns)==(25169,21528,9)
 e("""create table keys0 as select k.*,u.tid,row_number()over(order by u.tid,local_idx)::int-1 ix
 from 's1/arms/p*/key.parquet' k join u using(target_id)""")
 e("""create table groups0 as select u.*,coalesce(first_control,-1) first_control,coalesce(pool,0) pool
 from u left join (select tid,min(ix) first_control,count(*) pool from keys0 group by 1) b using(tid)""")
 dump(c,'from groups0 order by tid',dest/'groups.parquet')
 dump(c,'from keys0 order by ix',dest/'controls.parquet')
 dump(c,'select distinct cls,stratum from u order by cls',dest/'classes.tsv')
 dump(c,"select * from (values "+','.join(f"({i},'{a}')"for i,a in enumerate(arms))+") b(arm_id,arm)",dest/'arms.tsv')
 n=e('select count(*) from keys0').fetchone()[0]
 assert n==2113676 and not e("select * from keys0 join groups0 using(tid) where ix<>first_control+local_idx limit 1").fetchall()
 dims=30*narm;pick=np.zeros((n,dims),dtype=np.uint8);m=np.zeros((ng,dims),dtype=np.uint8);has=np.zeros_like(m)
 e("create table designs as select * from read_csv('s3/resampling/arms.tsv',delim='\t',header=true)")
 total=0
 for p in sorted(Path('s1/arms').glob('p*')):
  f=p/'sampling.parquet'
  if not f.exists():continue
  e(f"""create or replace table work as select tid,first_control,arm_id*30+rep-1 arm_rep,indices from '{f}' join groups0 using(target_id) join designs using(arm)""")
  g=e("select tid,arm_rep,len(indices) n from work").fetchnumpy()
  m[g['tid'],g['arm_rep']]=g['n'];has[g['tid'],g['arm_rep']]+=1
  y=e("select first_control+unnest(indices) as ix,arm_rep,generate_subscripts(indices,1) as rk from work").fetchnumpy()
  pick[y['ix'],y['arm_rep']]=y['rk'];total+=len(y['ix'])
  print(now(),p,total,flush=True)
 assert total==198900590 and np.all(has==1) and m.sum()==total and np.count_nonzero(pick)==total
 groups=e("select * from groups0 order by tid").fetchnumpy()
 assert np.all(m[:,:30]==np.minimum(groups['n0'][:,None],20))
 # Original m>0; expanded chooses one eligible MAG-class center for each arm regardless of old pairing success.
 # Common-k attains requested k in base and alternative; common-20 is identical across the five k choices.
 chosen=np.zeros_like(m);prev=-1
 for i,j in enumerate(groups['magset']):
  if j!=prev:seen=np.zeros(dims,dtype=bool);prev=j
  if not groups['main70_5'][i]:continue
  eligible=m[i]>0
  chosen[i]=eligible&~seen;seen|=eligible
 orig=groups['original'].astype(bool)[:,None]
 assert np.all(chosen[orig[:,0]]==(m[orig[:,0]]>0))
 geo=groups['cls'].astype('i')
 for fname,data in [('pick',pick),('m',m),('expanded',chosen),('orig',orig.astype('u1')),('cls',geo),('tid',e("select tid from keys0 order by ix").fetchnumpy()['tid'].astype('i'))]:
  data.tofile(dest/(fname+'.partial'));(dest/(fname+'.partial')).replace(dest/(fname+'.bin'))
 def rows():
  base=np.tile(m[:,:30],(1,narm))
  for k in design['nested']:
   for panel,ok in enumerate([orig&(m>0),orig&(m>=k)&(base>=k),chosen>0,orig&(m>=20)&(base>=20)]):
    for cl in range(ns):
     select=(geo==cl);a=ok[select];mb=np.minimum(m[select],k)
     totals=[x.sum(0)for x in (a,mb*a,(mb==k)&a)]
     for j in range(dims):
      yield dict(panel=panel,cls=cl,arm_id=j//30,rep=j%30+1,k=k,nt=int(totals[0][j]),nb=int(totals[1][j]),full=int(totals[2][j]))
 write(dest/'denominators.tsv',rows())
 dump(c,"from read_csv('s3/resampling/denominators.tsv',delim='\t',header=true)",dest/'denominators.parquet')
 put(dest/'DESIGN.json',dict(utc=now(),n_groups=ng,n_cls=ns,n_control=n,rank_entries=total,shape=[n,dims],type='row-major uint8, 30*arm_id+rep-1, 0 absent, 1 to 20 selection order',panels=['main70 actual m>0','original targets attaining k in original conditions and comparison arm','all available 70/5 incl additional targets, primary first then SHA one per MAG/class','same core attaining 20 for both arm and original over all k'],files={f.name:digest(f) for f in dest.iterdir() if f.suffix in ['.bin','.parquet']}))
if __name__=='__main__':main()
