from common import *
import numpy as np,pandas as pd
d=Path('s3/resampling/zeros');d.mkdir(exist_ok=True)
c=db(5,13);e=c.execute
def reg(n,q):
 path=d/(n+'.parquet')
 if not path.exists():dump(c,q,path)
 e(f"create view {n} as from '{path}'");print(now(),n,e(f"select count(*) from {n}").fetchone(),flush=True)
reg('family',"""with x as (select fid,aa_sha256,count(*) n_orf,countif(excluded=1) n_excl from 's5/members/orf_map.parquet' where fid is not null group by 1,2)
 select fid,count(*) n_member_observed,sum(n_orf)::bigint n_orf,sum(n_excl)::bigint n_excl,countif(n_excl=n_orf) n_exclusive from x group by 1""")
reg('risk',"""select f.*,s.n_member,f.n_excl>0 as some_excluded,f.n_excl=f.n_orf and f.n_member_observed=s.n_member as all_excluded
 from family f join 's5/members/families.parquet' s using(fid) where f.n_excl>0""")
if not (d/'mask.parquet').exists():
 x=e("from 's2/union/matrix.parquet' order by wid").fetchnumpy()
 assert list(x.keys())==['wid']+['p'+str(i)for i in range(20)]
 w=x['wid'];mat=np.abs(np.column_stack([x['p'+str(i)]for i in range(20)]))
 bits=1<<np.arange(20,dtype=np.uint32)
 def pick(where):
  ids=e("select fid from risk where "+where).fetchnumpy()['fid']
  return (np.isin(mat,ids).astype(np.uint32)@bits)
 df=pd.DataFrame(dict(rep=w,strict_mask=pick('all_excluded'),possible_mask=pick('some_excluded')))
 c.register('fmask',df);dump(c,'from fmask',d/'mask.parquet')
e(f"create table m0 as from '{d}/mask.parquet'")
reg('support',"""select a.*,regexp_extract(filename,'(k[1-7]_[0-9]+)_results',1) as shard
 from read_parquet('s3/resampling/audit/k*_results.parquet',filename=true) a""".replace('select a.*','select a.* exclude(filename)'))
reg('tested',"""with r as (select pid,kind,rep,mask,strict_mask&mask as forced,possible_mask&mask as suspected from 's2/union/patterns.parquet' join m0 using(rep) semi join support using(pid,kind))
 select u.*,rep,mask,forced,suspected,bit_count(forced) fixed_exclusion_count,
 case when pos_b>0 then 'observed' when pool_events>0 then 'zero_in_sample_only' when info=0 then 'uninformative'
 when forced>0 then 'required_family_all_registered_copies_excluded'
 when only_excl=pos_t and pos_t>0 then 'excluded_positive_mixed_dictionary'
 when exclusion_risk then 'possible_exclusion_design_risk' else 'no_event_in_eligible_pool' end reason
 from support u join r using(pid,kind)""")
qa=e("""select count(*),countif(forced>0 and pool_events>0),countif(forced>0 and only_excl<pos_t),countif(not exclusion_risk and forced>0 and pos_t>0),countif(shard='') from tested""").fetchone()
assert qa==(8257759,0,0,0,0),qa
dump(c,"""select kind,stratum,reason,count(*) n,countif(bh<=.05)bh05,countif(by_q<=.05)by05,countif(direction_reversed) reversed,countif(only_excl>0) with_exclusion,countif(pos_t>=2) two_target from tested group by all order by kind,stratum,reason""",d/'summary.tsv')
dump(c,"""select reason,count(*) n,countif(bh<=.05)bh05,countif(by_q<=.05)by05,countif(direction_reversed) reversed,countif(pos_t>=2)two_target from tested where kind in (3,4) group by 1 order by 1""",d/'fixed.tsv')
dump(c,"from tested where pid in (__CA_PATTERN_001__,__CA_PATTERN_002__,__CA_PATTERN_003__,__CA_PATTERN_004__,__CA_PATTERN_006__,__CA_PATTERN_005__) order by pid,stratum",d/'six.tsv')
put(d/'DONE.json',dict(utc=now(),checks=qa,rule='Rule-induced within the observed dictionary and registered ORFs when one required family has every recorded member, each at excluded loci only. Original radius 20 and ±10 positions then cannot observe this signature. Mixed or incomplete membership is not labelled structurally forced. No inference of biological absence.'))
