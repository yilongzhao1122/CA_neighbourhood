"""Independent, row-wise check against the two frozen source tables. Uses the standard library."""
from pathlib import Path
import csv,gzip
from collections import defaultdict
P=Path(__file__).resolve().parent
def rows(f):
    with gzip.open(next((P/'input').glob(f+'*.tsv.gz')),'rt',encoding='utf-8-sig') as h:
        yield from csv.DictReader(h,delimiter='\t')
gap={x['mag_key']:x for x in rows('01_')}
metrics=['5S','16S','23S','All']
counter=defaultdict(lambda:[0,0,0])
def vector(row,prefix=''):
    hits=[int(int(row[prefix+'rRNA_'+gene+'_copies'])>0) for gene in metrics[:3]]
    return (*hits,int(all(hits)))
for r in rows('03_'):
    k=r['mag_key']
    if k=='__CA_MAG_001__':
        calls=[(0,0,0,0),(1,1,1,1)]
    elif r['result_source']=='dual_pending_domain':
        calls=[vector(gap[k],p) for p in ('bac_','arc_')]
    else:
        calls=[vector(r)]
    n=int(r['n50'])
    quart='Q'+str(1+sum(int(n>cut) for cut in (20891,42816,101606)))
    assert quart==r['n50_all_quartile']
    for j,metric in enumerate(metrics):
        groups=[('Total','All')]
        if j==3:groups.extend([('Pooled',quart),(r['habitat4'],quart)])
        for group,q in groups:
            target=counter[group,q,metric]
            target[0]+=1
            target[1]+=min(v[j] for v in calls)
            target[2]+=max(v[j] for v in calls)
for file in ('Fig1d_rRNA','FigS1b_joint_by_N50'):
    with (P/'data'/(file+'.csv')).open(encoding='utf-8-sig') as h:
        for rec in csv.DictReader(h):
            lookup=(rec.get('group','Total'),rec.get('quartile','All'),rec['metric'])
            assert counter.pop(lookup)==[int(rec[x]) for x in ['n','min_hits','max_hits']]
assert not counter
print('Independent row-by-row check passed for all four Fig. 1d rRNA outcomes and all 24 Supplementary Fig. 1b cells.')
