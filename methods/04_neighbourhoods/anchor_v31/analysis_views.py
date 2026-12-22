from base import *
def setup(c):
 e=c.execute
 a=J/'exact';N=J/'families/verified';G=O/'exploratory_36_20261214'
 c.read_parquet(sorted(str(x)for x in a.glob('chunk_*.parquet')if '.prob.'not in x.name)).create_view('tests')
 c.read_parquet(sorted(str(x)for x in a.glob('chunk_*.prob.parquet'))).create_view('prob')
 e(f"create view pl as from read_csv_auto('{a}/denominators.tsv',delim='\t')")
 e("create view fx as select *from tests join pl using(sid)join prob using(sid,p_group,log10_P,log10_q,pass_q,house_alarm)")
 e("create view w as from 'exact/membership.parquet'")
 e("create view fp as from 'families/verified/window_family_presence.parquet'")
 

