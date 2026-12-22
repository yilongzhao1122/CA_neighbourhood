from armread import *
f=d/'six';f.mkdir(exist_ok=True)
arms=[r['arm']for r in csv.DictReader((d/'arms.tsv').open(),delimiter='\t')]
rows=[]
for p in csv.DictReader((d/'zeros/six.tsv').open(),delimiter='\t'):
 label=p['pid']+'_'+p['stratum']
 export(p['shard'],int(p['eid']),f/(label+'.tsv'))
 print(label,flush=True)
c=db(2,3);e=c.execute
e(f"""create table a as select regexp_extract(filename,'/([0-9]+)_',1)::bigint pid,regexp_extract(filename,'/[0-9]+_(.+)\\.tsv',1) stratum,* exclude(filename) from read_csv('{f}/[0-9]*.tsv',delim='\t',header=true,filename=true)""")
assert e("select count(*),count(distinct (pid,stratum,panel,arm,k,rep))from a").fetchone()==(118800,118800)
dump(c,'from a',f/'matrix.parquet')
dump(c,"""select pid,stratum,panel,arm,k,min(nt)nt_min,max(nt) nt_max,min(nb)nb_min,max(nb)nb_max,min(pos_t) t_min,max(pos_t)t_max,min(pos_b)b_min,max(pos_b)b_max,
 min(info)i_min,max(info)i_max,countif(nt>0) actual_reps,countif(nt>0 and pos_b=0) zero_reps,countif(nt>0 and delta_pp>1e-10) pos_reps,countif(nt>0 and delta_pp< -1e-10)neg_reps,
 countif(nt>1 and lower_pp>0) interval_pos_reps,min(delta_pp)filter(where nt>0)min_pp,median(delta_pp)filter(where nt>0)median_pp,max(delta_pp)filter(where nt>0)max_pp
 from a group by all order by 1,2,3,4,5""",f/'summary.tsv')
dump(c,f"""select * from read_csv('{f}/summary.tsv',delim='\t',header=true,nullstr='NA') where panel=0 and k=5 order by 1,2,4""",f/'k5.tsv')
put(f/'DONE.json',dict(utc=now(),unique_cells=118800,panel=load(d/'DESIGN.json')['panels'],valid='nt>0, CI requires nt>1; no aggregate p-value over seeds'))
