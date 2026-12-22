"""Gene neighbourhoods. MAG-only additional analyses and independent checks of support.
The two historical tables in MAG_windows contain the original MAG records. No isolate observations enter here.
"""
from pathlib import Path
import json,re,gzip,hashlib,itertools
from collections import defaultdict,Counter
import pandas as pd
import numpy as np
import duckdb
root=Path(__file__).resolve().parents[1]
d=root/'source_data'
i=root/'inputs'
r=i/'Reader'
def read(name): return pd.read_table(d/(name+'.tsv'))
def save(f,name): f.to_csv(d/(name+'.tsv'),index=False,sep='\t',na_rep='NA')
def pq(path):return duckdb.read_parquet(str(path)).df()
def pct(n,N):return 100*n/N if N>0 else np.nan
def join(x):return ';'.join(sorted(set(str(a)for a in x)))
group=read('TableS20_group_counts')
by=read('TableS21_enriched_arrangements')
alltests=pd.read_table(d/'all_fixed_tests.tsv.gz')
assert not by.duplicated(['group','id']).any()
# Use explicit signed family indices for family sharing, and compare with numeric pattern IDs.
sig='signed_positions_family_SHA256_orientation'
def split(s):
    return [(int(x.split(':')[0]),x.split(':')[1][:-1],x[-1])for x in s.split(',')]
assert by.groupby('id')[sig].nunique().max()==1
assert by.groupby(sig).id.nunique().max()==1
# Dictionary entries can split at slashes in protein names. Parse after concatenating,
# then cross-check every position, family and strand against the earlier extraction.
idx=json.loads((r/'s6/browser/INDEX.json').read_text())
compiled=re.compile(r'(?:^| / )([+-]\d+) (.*?) \[([0-9a-f]{64})\] ([→←])(?= / |$)')
def label(name):
    if name=='未注释家族':return 'neither'
    if name=='匿名家族（成员注释不完整或不一致）':return 'mixed_or_incomplete'
    if name.endswith(' 同源注释'):return 'uniform_KO'
    if name.endswith(' 域架构'):return 'uniform_Pfam'
    raise ValueError(name)
ledger=[];tested_families=defaultdict(set)
for g,b in idx.items():
    path=r/'s6/browser'/(g+'.jsonl.gz')
    assert hashlib.sha256(path.read_bytes()).hexdigest()==b['sha']
    with gzip.open(path,'rt') as fh:
        for _ in range(b['tests']):next(fh)
        dic=json.loads(next(fh))
    dd=[re.findall(r'\[([a-f0-9]{64})\]',k) for k in dic]
    signed=dict(zip(by[by.group==g].id,by[by.group==g][sig]))
    with gzip.open(path,'rt') as fh:
        for _ in range(b['tests']):
            v=json.loads(next(fh))
            inds=v[24] or v[25]
            hashes=[dd[j][-1] for j in inds if dd[j]]
            assert len(hashes)==v[15]
            tested_families[g].update(hashes)
            if v[8]>.05:continue
            assert v[24] and v[1]>0
            names=compiled.findall(' / '.join(dic[k] for k in v[24]))
            assert [(int(p),h,w)for p,txt,h,w in names]==split(signed[v[0]]),(g,v[0],names)
            for p,txt,h,w in names:
                cat=label(txt)
                annotation=txt.removesuffix(' 同源注释').removesuffix(' 域架构') if cat.startswith('uniform_') else None
                ledger.append([g,v[0],int(p),w=='→',h,cat,annotation,v[1]])
mem=pd.DataFrame(ledger,columns='group id offset same_strand family evidence uniform_annotation anchor_windows'.split())
assert len(mem)==by.partners.sum()
save(mem,'TableS31_partner_positions')
fam=mem.groupby('family').agg(groups=('group',join),n_groups=('group','nunique'),positions=('id','size'),evidence=('evidence',join),all_unannotated=('evidence',lambda g:g.eq('neither').all()),any_unannotated=('evidence',lambda g:g.eq('neither').any())).reset_index()
save(fam,'families_across_groups')
# Define a position-free family multiset by sorting family identifiers, retaining multiplicity. Distinct from a locus count.
cases=by[['group','id','partners','genera','projects','BY','anchors_with_pattern']].copy()
terms=by[sig].map(split)
cases['families']=terms.apply(lambda l:';'.join(sorted(t[1] for t in l)))
cases['all_codirectional']=terms.apply(lambda l:all(t[2]=='→' for t in l))
cases['all_opposite']=terms.apply(lambda l:all(t[2]=='←' for t in l))
cases['adjacent_same_side']=terms.apply(lambda l:len(l)==2 and abs(l[0][0]-l[1][0])==1)
cases['any_neither']=mem.groupby(['group','id']).evidence.agg(lambda g:'neither' in g.values).reindex(pd.MultiIndex.from_frame(by[['group','id']])).values
cases['both_sides']=by.leftmost.lt(0)&by.rightmost.gt(0)
save(cases,'arrangement_composition')
def summ(g,q,m):
    n=m.groupby('family').evidence.agg(set)
    return [g,len(q),q.families.nunique(),q.drop_duplicates(['group','families']).shape[0],int(q.all_codirectional.sum()),int(q.all_opposite.sum()),int(q.any_neither.sum()),len(m),m.evidence.eq('neither').sum(),len(n),sum(s=={'neither'} for s in n),sum('neither' in s for s in n),int(q.genera.ge(2).sum()),int(q.projects.ge(2).sum())]
rows=[summ('All',cases,mem)]
for g in group.stratum:
    rows.append(summ(g,cases[cases.group==g],mem[mem.group==g]))
tot=pd.DataFrame(rows,columns='group arrangements unique_multisets unique_group_multisets all_codirectional all_opposite any_neither partner_positions neither_positions unique_families neither_throughout neither_in_at_least_one_position two_named_genera two_named_studies'.split())
save(tot,'TableS32_composition')
print(tot.to_string(index=False))
def overlap(u): return u[u['group'].duplicated(keep=False)]
gs={g:set(mem.loc[mem.group==g,'family'])for g in group.stratum}
data=[]
for g,h in itertools.combinations(group.stratum,2):
    A,B=gs[g],gs[h]
    e1,e2=[cases[cases.group==k]for k in (g,h)]
    I=set(e1.id)&set(e2.id)
    M=set(e1.families)&set(e2.families)
    both=set(alltests.loc[alltests['group']==g,'id']) & set(alltests.loc[alltests['group']==h,'id'])
    repeated=set(alltests.loc[(alltests['group']==g)&(alltests.anchors_with_pattern>=2),'id']) & set(alltests.loc[(alltests['group']==h)&(alltests.anchors_with_pattern>=2),'id'])
    data.append([g,h,len(A),len(B),len(A&B),len(A|B),len(tested_families[g]&tested_families[h]),len(M),len(both),len(repeated),len(I)])
cross=pd.DataFrame(data,columns='group_1 group_2 families_1 families_2 shared_families union_families families_tested_in_both shared_multisets layouts_tested_in_both recurrent_in_both enriched_in_both'.split())
save(cross,'TableS33_cross_group_comparisons')
print('family multiplicity',fam.n_groups.value_counts().to_dict(),'sets',cases.groupby('families').group.nunique().value_counts().to_dict(),'exact',cases.groupby('id').group.nunique().value_counts().to_dict())
print('tested across group counts',alltests.groupby('id').group.nunique().value_counts().to_dict(),'positive in 2+',alltests.query('anchors_with_pattern>=2').groupby('id').group.nunique().value_counts().to_dict())
print('shared',cross.query('shared_families>0').to_string(index=False))
print('annotations',mem.evidence.value_counts().to_dict())
assert by.id.duplicated().sum()==11
shared=by[by.id.duplicated(False)].sort_values(['id','group'])
save(shared,'shared_fixed_arrangements')
print('positions',cases[cases.partners==2].groupby(['adjacent_same_side','both_sides']).size())

