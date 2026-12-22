from core import *
from Bio import Phylo
b=rd('S7_groups');ref=rd('S7_reference');spl=protein('Split_tests');loc=rd('S6_loci')
x=rd('genomes').set_index('mag_key')
def tips(s):return set(s.split(','))
b['no_reference']=b.ref_tips.isna()
assert ((~b.no_reference)==b.tips.map(lambda t: any(k.startswith('R_') for k in tips(t)))).all()
side=spl[spl.supported & spl.ref_tips.notna()].copy()
side['members']=side.tips.map(tips)
more=[]
for v in b.itertuples():
 q=side[(side.tree==v.tree)&(side.n_tips>v.n_tips)].sort_values(['n_tips','branch'])
 q=q[q.members.map(lambda z:tips(v.tips)<z).astype(bool)]
 more.append([v.branch,len(q),*([q.branch.iat[0],q.n_tips.iat[0],q.ref_tips.iat[0]] if len(q) else [None]*3)])
b=b.merge(pd.DataFrame(more,columns=['branch','larger_sides_with_refs','smallest_larger_side','size','refs_in_larger_side']))
save(b,'S16_splits.tsv')
w=b[b.loci>0];m=w[w.GTDB_phyla>1]
for name,q in [('all',b),('occupied',w),('rec',w[w.recurrent]),('nested',w[w.larger_sides_with_refs>0]),('cross',m),('single',w[w.GTDB_phyla==1])]:
 print(name,len(q),q.loci.sum(),'no_ref',q.no_reference.sum(),q[q.no_reference].loci.sum())
print('effective',m.effective_phyla.quantile([0,.25,.5,.75,1]).values,(m.effective_phyla<=3).sum(),(m.effective_phyla<=2).sum(),(m.top_count/m.GTDB_genomes).median())
v=rd('S6_occurr').merge(loc[['query_id','assigned','domains']],on='query_id',validate='m:1').merge(protein('Edges')[['tree','edge','n']],left_on=['tree','display_edge'],right_on=['tree','edge'],how='left',validate='m:1')
def tally(q):
 return dict(loci=q.query_id.nunique(),occurrences=len(q),single_domain=(q.domains==1).sum(),distinct_domains=q.domain_sha.nunique(),backbone=q.kind.eq('backbone').sum(),placed=q.kind.eq('placed').sum(),internal=q.n.gt(1).sum(),best_70=q.best_lwr.ge(.7).sum(),internal_70=(q.n.gt(1)&q.best_lwr.ge(.7)).sum())
z=v[~v.assigned]
print('outside',tally(z),tally(z[(z.domains==1)&(z.kind=='placed')]))
save(pd.DataFrame([dict(tree=nm,assigned=j,**tally(t)) for (nm,j),t in v.groupby(['tree','assigned'])]),'S16_weight.tsv')
pdrows=[]
for t in trees9:
 g=w[w.tree==t]
 T=Phylo.read(root/'protein/trees'/(t+'_core50.nwk'),'newick')
 re=set(ref[ref.tree==t].leaf); allleaves=set(a.name for a in T.get_terminals())
 assert re=={s for s in allleaves if s.startswith('R_')}
 # Unrooted reference subtree includes edges with reference descendants on both sides.
 rr=sum(c.branch_length or 0 for c in T.find_clades() if 0<len(re&{a.name for a in c.get_terminals()})<len(re))
 tt=T.total_branch_length()
 pdrows.append([t,len(allleaves)-len(re),len(re),rr,tt,tt-rr,100*(1-rr/tt) if rr else None,len(g),g.loci.sum(),g.no_reference.sum(),g[g.no_reference].loci.sum(),(g.GTDB_phyla>1).sum(),g.recurrent.sum(),(g.no_reference & g.recurrent).sum()])
save(pd.DataFrame(pdrows,columns='tree environmental_tips reference_tips ref_subtree_length full_length added_length added_fraction_pct occupied_groups assigned_loci groups_without_reference loci_without_reference multiple_phyla recurring no_reference_recurring'.split()),'S16_backbones.tsv')
d=loc[loc.branch.isin(m.branch)&loc.marker.notna()].copy()
local=rd('local','inputs')
d=d.merge(local,on=['mag_key','query_id','aa_sha256'],validate='1:1').join(x[['domain','species','gtdb_accession','representative','contamination','completeness','quality_90_5','exact_tip']],on='mag_key')
assert len(d)==len(loc[loc.branch.isin(m.branch)&loc.marker.notna()])
d['flanks10']=(d.l>=10)&(d.r>=10)
d['Q']=d.quality_90_5
d['G']=d.GUNC_status.eq('tested_not_flagged')
d['QG']=d.Q & d.G
d['QGF']=d.QG & d.flanks10
d['QGFM']=d.QGF & d.mobile_n.eq(0) & d.partial_n.eq(0)
d['QGFMR']=d.QGFM & d.exact_tip.eq(True)
d['all']=True;d['Q2']=d.Q & (d.contamination<=2.0)
d['R']=d.recurrent
print('coverage',d.GUNC_status.value_counts().to_dict(),len(d),d.mag_key.nunique(),d.mobile_n.notna().sum(),d.partial_n.notna().sum(),(d.flanks10!=d.full_window).sum())
outs=[]
for key in ['all','R','Q','Q2','G','QG','QGF','QGFM','QGFMR']:
 f=d[d[key]]; u=f.groupby('branch')
 z=u.agg(loci=('query_id','size'),genomes=('mag_key','nunique'),species=('representative','nunique'),domains=('marker','nunique'),phyla=('phylum','nunique'),GUNC_flagged=('GUNC_status',lambda v:(v=='flagged').sum()),both_flanks=('flanks10','sum'),with_mobile=('mobile_n',lambda v:(v>0).sum()),missing_mobile=('mobile_n',lambda v:v.isna().sum()))
 z['phyla_replicated']=f.groupby(['branch','phylum']).representative.nunique().ge(2).groupby('branch').sum()
 z=z.reindex(m.branch,fill_value=0).reset_index().merge(m[['branch','column','tree','recurrent']])
 z['subset']=key;outs.append(z)
 print(key,len(f),f.mag_key.nunique(),sum(z.phyla>1),sum(z.phyla_replicated>1),sum(z.domains>1),sum((z.phyla>1)&z.recurrent),z[z.domains>1].column.tolist())
save(pd.concat(outs),'S17_robustness.tsv')
save(d.merge(b[['branch','column']]),'S17_loci.tsv.gz')
c=d[d.branch.isin(d.groupby('branch').marker.nunique().loc[lambda e:e>1].index)]
print(c.groupby(['branch','domain']).agg(n=('mag_key','nunique'),flag=('GUNC_status',lambda x:(x=='flagged').sum()),QG=('QG','sum'),QGFM=('QGFM','sum')).to_string()[:900])
print(c[c.domain=='Archaea'][['contig','gtdb_accession','phylum','GUNC_status','QGFM']].head().to_string(index=False))
