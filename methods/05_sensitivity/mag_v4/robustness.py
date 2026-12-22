from common import *
from post import waitstage
def data(f):return list(csv.DictReader(Path(f).open(),delimiter='\t'))
waitstage('stable_last')
out=[];detail=[];main=[]
for x in data('s4/tree_input.tsv'):
 d=Path('s4',x['tree']);base=data(d/'branch_core50/splits.tsv')
 st=data(d/'stability.tsv')
 q=data(d/'composition.tsv')
 v={j['branch']:j for j in base if j['strong']=='1'}
 assert len(v)==load(d/'branch_core50/DONE.json')['strong']
 z=sorted({a['alt']for a in st})
 assert len(st)==len(base)*len(z)
 for a in z:
  snap=[b for b in st if b['alt']==a and b['main_strong']=='True']
  assert set(b['branch']for b in snap)==v.keys()
  r=[b for b in snap if b['testable']=='True'];keep=[b for b in r if b['alt_strong']=='True'];exists=[b for b in r if b['present']=='True']
  out.append(dict(tree=x['tree'],alt=a,main_strong=len(v),testable=len(r),present=len(exists),supported=len(keep),long=sum(int(k['long']) for k in q),composition_fail=sum(int(k['composition_failed']) for k in q)))
 for bi,m in v.items():
  r=[j for j in st if j['branch']==bi and j['testable']=='True']
  detail.append(dict(tree=x['tree'],branch=bi,sh=m['sh'],uf=m['uf'],scf=m['scf'],terminal=m['terminal_strong'],alternatives=len(z),testable=len(r),supported=sum(i['alt_strong']=='True' for i in r),absent=','.join(i['alt']for i in r if i['present']!='True')or'NA',strong_all_four=all(any(j['alt']==k and j['alt_strong']=='True'for j in r)for k in ('newseed','occup80','allcolumns','altmodel'))))
key={i['branch']:i for i in detail}
for r in data('s6/guide/branch_summary.tsv'):
 a=key[r['branch']];assert a['terminal']=='1'
 main.append(dict(**r,strong_all_four=a['strong_all_four'],testable=a['testable'],supported=a['supported']))
assert len(main)==65 and sum(int(x['tests'])for x in main)==108958
p=Path('s6/guide')
write(p/'robustness.tsv',out);write(p/'split_check.tsv',detail);write(p/'branch_stability.tsv',main)
res=dict(utc=now(),strong=len(detail),terminal=sum(a['terminal']=='1'for a in detail),all_four=sum(a['strong_all_four']for a in detail),analytical_strata=len(main),robust_strata=sum(a['strong_all_four']for a in main),tests_in_robust_strata=sum(int(a['tests'])for a in main if a['strong_all_four']),checks=len(out),meaning='Fixed four alternatives: different seed, 80% occupancy, all columns, alternative model. Does not rerun placements outside the alpha mask check. Historical IDs retained, no new threshold or reanalysis.')
print(res);put(p/'ROBUSTNESS.json',res)
