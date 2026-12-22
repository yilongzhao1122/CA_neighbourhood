from features import *
import panel
from scipy.stats import beta as bt
d=B/'deliverables'
def ci(x,n):return '%.4f–%.4f'%(bt.ppf(.025,x,n-x+1)if x else 0,bt.ppf(.975,x+1,n-x)if x<n else 1)
recs=list(rows(d/'blocked_component.tsv'));panel.prep('beta')
hc={'CAref_HnCsoSCA','CAref_CyCsoSCA'}
fix=[]
for r in recs:
 k=r['id']
 if k in hc:
  u=panel.assess((k,b[k]));z=classify('beta',json.loads(u[2]),json.loads(u[3]),hc,set())
  assert not r['removed_templates']
  fix.append(dict(id=k,old_positive=r['best_positive'],new_positive=z['best_positive'],old_call=r['retained'],new_call=z['support'],study='PMC11086599'))
  r.update(z);r.update(source='PMC11086599',held_block=min(hc),removed='|'.join(sorted(hc)),retained=str(z['support']))
 r['endpoint_detail']=r['endpoint']
 if k=='PCC6803':r['endpoint_detail']='exchange_near_blank'
 if k=='test_Tcr0841':r['endpoint_detail']='extract_activity'
 if k in hc:r['endpoint_detail']='multiple_assay_sources'
 if k=='YrdA':r['endpoint_detail']='literature_nd_with_structure'
 if k in ('CAref_CcaA','CAref_PSCA'):r['endpoint_detail']='kinetic_or_structural_parent'
 if k in ('CrCA','TtCA','ToCA'):r['endpoint_detail']='hydration_same_study'
tab(d/'source_amendment.tsv',fix)
tab(d/'source_blocked.tsv',recs)
su=[]
for x in rows(d/'block_summary.tsv'):
 a=[r for r in recs if r['lane']==x['lane']and r['endpoint']==x['endpoint']]
 n=len(a);m=sum(i['retained']=='True'for i in a)
 x.update(blocks=len({r['held_block'] for r in a}),pass_filter=m,undecided=n-m,frac=m/n,descriptive_parent_ci=ci(m,n))
 su.append(x)
tab(d/'source_block_summary.tsv',su)
print(fix,su[0])
put('controls/SOURCE_AMENDED.json',dict(utc=now(),prior='deliverables/blocked_component.tsv',current='deliverables/source_blocked.tsv',reason='link shared evidence source PMID/PMC11086599 for 2 CsoSCA controls. No change to deployment references or MAG data. Only both affected omissions re-evaluated.',updated=fix))
