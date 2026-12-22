"""Compare nested positional hypotheses in the same matched neighbourhoods."""
from pathlib import Path
import gzip, json, hashlib, re,sys
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

out=Path(__file__).resolve().parents[1]/'source_data'
out.mkdir(exist_ok=True)
folder=Path(sys.argv[1])/'s6/browser'
labels={'alpha':'α-CA','beta':'β-CA','gamma':'γ-CA','delta':'δ-like','zeta':'ζ-like','theta_LCIB':'θ/LCIB-like','iota_MICAH':'ι-like (PF27546)','iota_LCIP':'ι-like (LCIP63)','HHQ':'α-like (HHQ)'}
def save(df,name):
    df.to_csv(out/(name+'.tsv'),index=False,sep='\t',na_rep='NA')
def parse(group,index):
    src=folder/(group+'.jsonl.gz')
    assert hashlib.sha256(src.read_bytes()).hexdigest()==index['sha']
    with gzip.open(src,'rt') as f:
        for _ in range(index['tests']):next(f)
        tokens=json.loads(next(f))
    pos=[]; sig=[]
    for word in tokens:
        m=re.match(r'^([+-]\d+)\s',word)
        pos.append(int(m.group(1)) if m else 0)
        sha=re.findall(r'\[([0-9a-f]{64})\]',word)
        sig.append(sha[-1]+word[-1] if sha else '')
    a=[]; important=[]
    with gzip.open(src,'rt') as f:
        for _ in range(index['tests']):
            v=json.loads(next(f))
            keys=v[24] or v[25]
            offsets=tuple(pos[i] for i in keys if pos[i])
            assert len(offsets)==v[15] and len(offsets)==len(set(offsets))
            if v[24] and v[25]:assert offsets==tuple(pos[i] for i in v[25] if pos[i])
            assert len(offsets)==2 or max(offsets+(0,))-min(offsets+(0,))==len(offsets)
            a.append((group,v[0],v[1],v[2],v[4],v[7],v[8],index['reasons'][v[9]],v[10],v[11],v[12],v[13],v[15],v[16],v[17],v[18],v[20],v[21],v[22],max(map(abs,offsets)),min(offsets),max(offsets)))
            if v[8]<=0.05:
                # Names of multi-function proteins can span several tokens.
                # Each neighbour has one position prefix and one hash suffix.
                hashes=[sig[i] for i in keys if sig[i]]
                assert len(hashes)==len(offsets) and all(h[-1] in '←→' for h in hashes)
                important.append([group,v[0],','.join('%+d'%x+':'+h for x,h in zip(offsets,hashes))])
    df=pd.DataFrame(a,columns=['group','id','anchors_with_pattern','controls_with_pattern','difference_pp','BH','BY','control_status','eligible_hits','eligible_controls','pool_pp','positive_draws','partners','genera','projects','p','OR_low','OR_high','OR','radius','leftmost','rightmost'])
    return df,important
meta=json.loads((folder/'INDEX.json').read_text())
frames=[]; ids=[]
for g in labels:
    f,x=parse(g,meta[g]);frames.append(f);ids.extend(x)
df=pd.concat(frames,ignore_index=True)
assert len(df)==544136 and (df.BY<=.05).sum()==27999
assert not df.duplicated(['id','group']).any()
assert df.p.min()>0
classes=pd.DataFrame(ids,columns=['group','id','signed_positions_family_SHA256_orientation'])
by=df[df.BY<=.05].copy().merge(classes,validate='1:1')
save(by,'TableS21_enriched_arrangements')
df.to_csv(out/'all_fixed_tests.tsv.gz',sep='\t',index=False,compression={'method':'gzip','mtime':0})
radii=[]; results=[]; selections=[]
for w in range(1,11):
    sub=df.loc[df.radius<=w].copy()
    p=sub.p.to_numpy()
    q=false_discovery_control(p,method='by')
    sub['recalculated']=q
    # At most 7 significant digits are printed in the archived export.
    # Repeat the cutoff with a conservative simultaneous relative perturbation.
    for factor in (1-1e-6,1+1e-6):
        perturbed=false_discovery_control(np.minimum(1,p*factor),method='by')
        assert np.all((perturbed<=.05)==(q<=.05))
    if w==10:
        assert (sub.BY.le(.05)==(q<=.05)).all()
        assert np.array_equal(false_discovery_control(p,method='bh')<=.05,sub.BH<=.05)
    for g,fr in [('All',sub),*list(sub.groupby('group'))]:
        rec=fr.recalculated<=.05
        keep=fr.BY<=.05
        short=fr.partners==2
        radii.append([g,w,len(fr),sum(short),sum(keep),sum(short&keep),sum(rec),sum(short&rec),sum(rec&keep),sum(~keep&rec),sum(keep&~rec)])
    selections.append(sub[(sub.group=='beta') & sub.id.isin([__CA_PATTERN_005__,__CA_PATTERN_007__,__CA_PATTERN_006__,__CA_PATTERN_008__])][['group','id','BY','recalculated']].assign(radius_tested=w))
rad=pd.DataFrame(radii,columns=['group','radius','tested','two_partners','retained_primary','retained_pairs','recalculated_significant','recalculated_pairs','intersection','only_narrower','only_primary_among_eligible'])
save(rad,'TableS22_nested_windows')
save(pd.concat(selections),'examples_nested')
print(rad[rad.group=='All'].to_string(index=False))
short=df[df.partners==2]
heat=short.groupby(['leftmost','rightmost']).agg(tested=('id','size'),enriched=('BY',lambda x:(x<=.05).sum())).reset_index()
assert len(heat)==190
save(heat,'positions')
zero=by.groupby('control_status').agg(n=('id','size'),positive30=('positive_draws',lambda x:(x==30).sum()),positive_pool=('pool_pp',lambda x:(x>0).sum())).reset_index()
print(zero.to_string(index=False))
save(zero,'control_status')
print(by.sort_values('p').head(10)[['id','anchors_with_pattern','p','BY','OR_low']])
car=by[(by.group=='beta')&by.signed_positions_family_SHA256_orientation.str.contains('f28d2e52e2006bb')&by.signed_positions_family_SHA256_orientation.str.contains('6c391b0bbbe40df')&(by.partners==2)]
print(car[['id','anchors_with_pattern','leftmost','rightmost']].head(20))
print('width distribution',by.groupby(['radius',by.partners==2]).size().unstack())

