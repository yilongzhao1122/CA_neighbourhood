"""Cross-check counts, post-hoc subsets, trees and the window-specific BY results."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control
from Bio import Phylo
from hashlib import sha256

root=Path(__file__).resolve().parents[1]
s=root/'source_data'
def table(name):
    return pd.read_csv(s/(name+'.tsv'),sep='\t')

for r in table('input_hashes').itertuples():
    f=root/'inputs'/r.file if '/' in r.file else s/r.file
    assert sha256(f.read_bytes()).hexdigest()==r.SHA256,f
f=pd.read_table(s/'all_fixed_tests.tsv.gz')
assert len(f)==544136
assert f.BY.le(.05).sum()==27999 and f.BH.le(.05).sum()==117309
assert len(f[f.partners==2])==439445
t=table('TableS22_nested_windows').query("group=='All'")
for u in t.itertuples():
    sub=f[f.radius<=u.radius]
    q=false_discovery_control(sub.p,method='by')
    assert u.tested==len(sub) and u.recalculated_significant==sum(q<=.05)
    assert u.retained_primary==sub.BY.le(.05).sum() and u.only_primary_among_eligible==0
c=table('TableS23_CsoSCA_loci')
assert len(c)==1841 and c.resolved_pair.isna().sum()==451 and c.resolved_pair.sum()==931
assert c[c.radius.between(3,9)].resolved_pair.sum()==449
v=c[c.main70]
assert len(v)==375 and v.resolved_pair.sum()==258
assert set(v.mag_key)=={n.name for n in Phylo.read(s/'CsoSCA_hosts.nwk','newick').get_terminals()}
a=table('TableS25_anchor_sensitivity')
z=a[(a.domain=='CsoSCA') & (a['subset']=='Domain family')].iloc[0]
p=float(np.exp((-np.log(np.arange(2,7))*z[['m1','m2','m3','m4','m5']].to_numpy(float)).sum()))
assert abs(p/4.236147514016878e-189-1)<1e-10
assert abs(p*len(f)*(1/np.arange(1,len(f)+1)).sum()/3.1773070715643026e-182-1)<1e-9
assert len(table('TableS27_domain_tree_examples'))==90
assert len(Phylo.read(s/'CsoSCA_domains.nwk','newick').get_terminals())==92
u=table('TableS28_control_resampling')
assert u.cso_pos_reps.sum()==u.cso_zero_reps.sum()==2700
assert table('conditional_order').informative_events.sum()==6
assert table('TableS20_group_counts').has_by_split.sum()==17500
assert len(table('TableS30_physical_distances'))==483
bs=pd.read_table(root/'inputs/Reader/s3/union/primary/branch/totals.tsv')
assert len(bs)==110 and bs.n_t.sum()==4262 and bs.n_b.sum()==18828
br=table('branch_checks')
assert len(br)==65 and br.strong_all_four.sum()==56 and br.loc[br.strong_all_four,'by05'].sum()==2790
print('Passed: input hashes, 544136 tests, ten radii, BY threshold, exact leading P and q, anchor subsets, host and protein tree counts, matching, conditional order, domain subdivision and physical distances.')

# Checks of the additional manuscript claims. These compare different tabulations.
t=table("TableS32_composition").iloc[0]
assert (t.arrangements,t.unique_group_multisets,t.all_codirectional,t.unique_families,t.neither_throughout)==(27999,22079,10392,3599,262)
families=table('families_across_groups')
assert families.n_groups.gt(1).sum()==35
assert f.groupby('id').group.nunique().gt(1).sum()==1594
assert f[f.anchors_with_pattern.ge(2)].groupby('id').group.nunique().gt(1).sum()==353
assert f[f.BY<=.05].groupby('id').group.nunique().gt(1).sum()==11
c=table("TableS34_shell_positions")
assert c.query_id.nunique()==len(c)==258 and c.adjacent.sum()==194 and c.triple.sum()==79
assert c.phylum.eq("Unassigned").sum()==12
p=c.query("phylum=='Pseudomonadota'")
y=c.query("phylum=='Cyanobacteriota'")
assert [len(p),p.adjacent.sum(),p.upstream.sum(),len(y),y.upstream.sum(),y.adjacent.sum(),y.outside.sum()]==[210,189,0,29,29,0,28]
assert p.query('jk_flips==0').adjacent.sum()==175 and y.query('jk_flips==0').upstream.sum()==26
q=table("TableS36_shared_loci")
assert len(q)==q.MAG.nunique()==17 and q.genus.notna().sum()==15 and q.genus.eq("g__Gallionella").sum()==14
assert (q.n_pairs==q.n_positions*(q.n_positions-1)/2).all()
d=table("TableS37_selected_distances")
assert len(d)==775 and d.query("id==__CA_PATTERN_006__").both_under_100bp.sum()==177 and d.query("id==__CA_PATTERN_001__").either_over_5000bp.sum()==15
h=table('TableS38_holdout_by_group').query("assignment=='sym_validation' and group=='All'").set_index('restriction')
assert (h.loc['clean',['discovery_BH','informative_discovery_BH','both_BH','discovery_BH_holdout_BY']].values==[66214,28672,3101,1430]).all()
assert (h.loc['center_block',['informative_all','informative_discovery_BH','both_BH']].values==[146,69,0]).all()
u=pd.read_table(root/'inputs/Reader/s3/trace/symmetric/six.tsv')
g=u.query('pid==__CA_PATTERN_005__ and stratum=="beta"')
assert len(g)==15 and g.held_q.min()>.05
ph=u.query('pid==__CA_PATTERN_001__ and stratum=="iota_MICAH"').iloc[0]
assert ph.main_keys==ph.validation_keys==1 and ph.discovery_q<.05 and np.isclose(ph.held_by,.0013477689277971241)
assert [ph.val_t,ph.val_nt,ph.val_b,ph.val_nb]==[11,261,0,901]
assert table('holdout_crosswalk').main_by_unique_strict.sum()==210
assert table('clinker_examples').query('panel=="carboxysome"').exact_match.tolist()==[False,True,True,True,True,True,False]
print("Passed: cross-group hypotheses and annotations, 17 shared loci, 258 CsoSCA windows, 775 distance records, study split, one-to-one links and examples.")

