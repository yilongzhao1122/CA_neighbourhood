from pathlib import Path
import pandas as pd, numpy as np
from scipy.stats import hypergeom,binomtest
from scipy.special import gammaln
D=Path(__file__).resolve().parent
out=D/'tables';out.mkdir(exist_ok=True)
d=pd.read_csv(D/'observations.csv.gz',low_memory=False)
names=['alpha','beta','gamma','HHQ','delta','zeta','theta_LCIB','iota_MICAH','iota_LCIP']
lab=dict(zip(names,['α-CA','β-CA','γ-CA','η motif','δ-CA','ζ-CA','θ-CA','ι-CA (PF27546)','ι-CA (LCIP63)']))
def save(rows,n):
 a=pd.DataFrame(rows);a.to_csv(out/(n+'.csv'),index=False,encoding='utf-8-sig',float_format='%.10g');return a
def E(N,k,n):return (-np.expm1(hypergeom.logpmf(0,N,np.array(k),n))).sum()
hab={'Marine':37433,'Inland water':46649,'Soil':62972,'Engineered':21358}
hd=[]
for h,N in hab.items():
 g=d[d.habitat4==h]
 hh=[]
 for ca in names+['Any','Without PF27546','Both iota screens combined']:
  a=(g[g.CA_class==ca] if ca in names else g if ca=='Any' else g[g.CA_class.str.startswith('iota')] if ca.startswith('Both') else g[g.CA_class!='iota_MICAH'])
  car=a.mag_key.nunique();k=a.groupby('PC').mag_key.nunique();e=E(N,k,21358)
  hd.append([h,lab.get(ca,ca),N,len(a),car,car*100/N,len(k),e]);hh.append(e)
 assert np.isclose(sum(hh[:9]),hh[9]) and np.isclose(hh[9]-hh[7],hh[10])
b=save(pd.DataFrame(hd,columns=['habitat','group','MAGs screened','loci','MAGs with hits','detection_percent','observed_PCs','expected_PCs_21358_MAGs']),'Habitat')
print(b[b.group.isin(['Any','Without PF27546'])].round(3).to_string(index=False))
print(b.pivot(index='group',columns='habitat',values='expected_PCs_21358_MAGs').round(1))
cols=['All','quality_70_5','quality_90_5','representative_main70_5','representative_sensitivity90_5']
d['All']=True
full=[];mw=[];pr=[];detail=[];ab=[]
for col in cols:
 g=d[d[col]]
 C=g[g.CA_class.isin(['alpha','beta'])]
 v=C.groupby(['mag_key','CA_class']).size().unstack(fill_value=0)
 both=v.index[(v.alpha==1)&(v.beta==1)]
 c=C[C.mag_key.isin(both)]
 for code in names:
  a=g[g.CA_class==code];k=a.groupby('PC').mag_key.nunique()
  full.append([col,lab[code],len(a),a.mag_key.nunique(),len(k),(k>=2).sum(),(k>=5).sum()])
 for st,u in [('All paired',c),('Paired with study ID',c.dropna(subset=['study_id']))]+[(h,c[c.habitat4==h]) for h in list(hab)+['Unclassified']]:
  n=u.mag_key.nunique();assert len(u)==2*n
  sums=[]
  for x in ['alpha','beta']:
   vc=u[u.CA_class==x].PC.value_counts();sums.extend([len(vc),(vc>=2).sum(),(vc>=5).sum(),vc.max()])
  mw.append([col,st,n,*sums])
 p=c.dropna(subset=['study_id']).groupby(['study_id','CA_class']).agg(n=('mag_key','size'),PCs=('PC','nunique')).unstack()
 assert (p.n.alpha==p.n.beta).all()
 t=pd.DataFrame({'cohort':col,'paired_MAGs':p.n.alpha,'alpha_PCs':p.PCs.alpha,'beta_PCs':p.PCs.beta}).reset_index()
 detail.append(t)
 for cutoff in [2,5,10]:
  h=t[t.paired_MAGs>=cutoff];pos=(h.alpha_PCs>h.beta_PCs).sum();neg=(h.alpha_PCs<h.beta_PCs).sum()
  z=binomtest(pos,pos+neg,alternative='two-sided');ci=z.proportion_ci()
  pr.append([col,cutoff,len(h),h.paired_MAGs.sum(),pos,len(h)-pos-neg,neg,pos/(pos+neg),ci.low,ci.high,z.pvalue])
 for h in ['All',*hab.keys()]:
  a=C if h=='All' else C[C.habitat4==h];n=a.groupby('CA_class').mag_key.nunique().min()
  for ca,g1 in a.groupby('CA_class'):
   k=g1.groupby('PC').mag_key.nunique();N=g1.mag_key.nunique();ab.append([col,h,ca,N,n,len(k),E(N,k,n)])
F=save(pd.DataFrame(full,columns=['cohort','group','loci','carriers','PCs','PCs_2plus_MAGs','PCs_5plus_MAGs']),'PC_richness')
M=save(pd.DataFrame(mw,columns=['cohort','subset','paired_MAGs','alpha_PCs','alpha_2plus','alpha_5plus','alpha_max','beta_PCs','beta_2plus','beta_5plus','beta_max']),'Paired')
P=save(pd.DataFrame(pr,columns=['cohort','min_pairs','studies','paired_MAGs','alpha_richer','tied','beta_richer','alpha_win_fraction_untied','lower','upper','two_sided_sign_p']),'Sign')
save(pd.concat(detail),'By_project')
A=save(pd.DataFrame(ab,columns=['cohort','habitat','group','carrier_MAGs','depth','PCs','expected_PCs']),'Carrier_rarefaction')
print(M[M.subset.str.contains('paired')|M.cohort.str.endswith('90_5')&M.cohort.str.startswith('rep')].to_string(index=False));print(P[P.cohort.str.startswith('rep')].to_string(index=False))
print(F[F.group.isin(['α-CA','β-CA'])].to_string(index=False))
print(A[A.habitat=='All'].round(2).to_string(index=False))
check=[]
for col in cols:
 g=d[d[col]&d.CA_class.isin(['alpha','beta'])]
 v=g.groupby(['mag_key','CA_class']).size().unstack(fill_value=0)
 both=v.index[(v.alpha==1)&(v.beta==1)]
 p=g[g.mag_key.isin(both)]
 for code,ss in [('Paired',p),('Paired without alpha_31 identifiers',p[~p.mag_key.isin(p[p.added_label].mag_key)]),('Paired with PF00484',p[~p.mag_key.isin(p[p.tree=='CsoSCA'].mag_key)]),('All carriers',g)]:
  for x in ['alpha','beta']:
   q=ss[ss.CA_class==x]
   k=q.groupby('PC').mag_key.nunique()
   check.append([col,code,x,len(q),q.mag_key.nunique(),q.seq.nunique(),len(k),*(int((k>=j).sum()) for j in [2,3,5,10]),k.max(),(q.groupby('PC').seq.nunique()>=3).sum()])
B=save(pd.DataFrame(check,columns=['cohort','comparison','group','loci','MAGs','distinct_proteins','PCs','MAG2','MAG3','MAG5','MAG10','largest_PC_MAGs','at_least_three_proteins']),'Recurrence')
assert (d.PC.nunique(),d.seq.nunique(),len(d),d.mag_key.nunique())==(3080,82237,110679,83583)
print(B.loc[B.cohort=='representative_main70_5'].to_string(index=False))
import itertools
fr=b.pivot(index='habitat',columns='group',values='detection_percent')
diff=[]
for a1,b1 in itertools.combinations(fr.index,2):
 a2=fr.loc[a1]-fr.loc[b1]
 diff.append([a1,b1,a2['β-CA'],a2['Any'],a2['Without PF27546'],a2['β-CA']*a2['Any']<0])
assert sum(r[-1] for r in diff)==1 and diff[-1][-1]
save(pd.DataFrame(diff,columns=['first','second','beta_pp','all_pp','without_27546_pp','opposite_order_beta_all']),'Habitat_pairs')
