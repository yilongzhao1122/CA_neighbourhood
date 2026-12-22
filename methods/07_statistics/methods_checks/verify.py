"""Check manuscript denominators from the accompanying tables. Python 3 with pandas, NumPy and SciPy."""
from pathlib import Path
import hashlib, re
import pandas as pd
import numpy as np
from scipy.stats import hypergeom
root=Path(__file__).resolve().parent
def require(ok,what):
    if not ok: raise ValueError(what)
def check(what,x,expected):
    require(x==expected,f'{what}: got {x}, expected {expected}')
    print(f'{what}\t{x}')
def load(prefix):
    path,=root.glob(prefix+'.*')
    return pd.read_csv(path,sep=',' if path.suffix=='.csv' else '\t',low_memory=False)
if (root/'SHA256SUMS.txt').exists():
    for line in (root/'SHA256SUMS.txt').read_text().splitlines():
        digest,name=line.split('  ',1)
        require(hashlib.sha256((root/name).read_bytes()).hexdigest()==digest,name)
a=load('01_source_flow')
check('Input, after QC, after dRep, environmental',a[['input_count','qc','representatives','include']].sum().tolist(),[430279,394758,361940,216744])
b=load('01_dRep_batches')
check('dRep batches',b.groupby('stage').size().tolist(),[40,13])
check('Batch thresholds',b[['primary_ANI','secondary_ANI','min_coverage','coverage_method','engine']].drop_duplicates().values.tolist(),[[.90,.95,.30,'larger','skani']])
x=load('01_catalogue')
check('MAGs, CDSs, mapped, habitat assigned, GTDB', [x.mag_key.nunique(),int(x.total_predicted_proteins.sum()),int(x.mapped.sum()),int(x.habitat4.ne('Unclassified').sum()),int(x.GTDB_subset.sum())],[216744,634368760,188145,168412,97808])
for quality,flag,rflag,exp in [(70,'quality_70_5','representative_main70_5',[162597,111381,324262806]),(90,'quality_90_5','representative_sensitivity90_5',[96886,69882,214079830])]:
    require((x[flag]==((x.completeness>=quality)&(x.contamination<=5))).all(),flag)
    check(f'{quality}/5 MAGs, representatives, representative CDSs',[int(x[flag].sum()),int(x[rflag].sum()),int(x.loc[x[rflag],'total_predicted_proteins'].sum())],exp)
q=x[x.quality_90_5]
check('rRNA raw upper, identity withheld, all three counted',[int(q.All_upper.sum()),int(q.result_source.eq('existing_identity_hold').sum()),int(q.All_upper.where(q.result_source.ne('existing_identity_hold'),0).sum())],[19905,1,19904])
f=load('02_reference_benchmark')
check('Reference block size, retained (beta pos, rival, gamma nd, pos)', f.groupby(['lane','endpoint']).retained.agg(['size','sum']).values.tolist(),[[14,11],[6,0],[7,2],[10,3]])
y=load('02_loci').merge(x[['mag_key','representative_main70_5','habitat4']],on='mag_key',validate='many_to_one')
y['pc']=y.groupby(['CA_class','CA_subgroup']).ngroup()
check('Loci, carrier MAGs, translations, PCs',[y.query_id.nunique(),y.mag_key.nunique(),y.aa_sha256.nunique(),y.pc.nunique()],[110679,83583,82237,3080])
g=y[y.representative_main70_5]
check('70/5 carrier representatives, their loci, complete windows, matched sets',[g.mag_key.nunique(),len(g),int(g.full_window.sum()),int(g.main70.sum())],[46205,62053,24887,21528])
require(g[g.main70].groupby(['CA_class','mag_key']).size().max()==1,'more than one anchor in a MAG/group')
for radius,percent in [(5,57.7),(10,40.1)]:
    check(f'Complete windows at radius {radius} (%)',round(float(((g.l>=radius)&(g.r>=radius)).mean())*100,1),percent)
y=y.drop_duplicates(['mag_key','pc'])
k=y.groupby('pc').size()
# A PC contributes the probability of having been missed at 75% to the increase up to full sampling.
def detect(N,k,n):
    return hypergeom.sf(0,N,k,n)
loss=1-detect(len(x),k.to_numpy(),len(x)*3//4)
check('Single-MAG share of gain (%)',round(float(100*loss[k.to_numpy()==1].sum()/loss.sum()),1),88.3)
size=x[x.habitat4!='Unclassified'].groupby('habitat4').size()
depth=int(size.min())
probs=[]
for habitat,N in size.items():
    k=y[y.habitat4==habitat].groupby('pc').size()
    # Evaluate by distinct frequency, including PCs absent from this habitat.
    counts=k.reindex(sorted(y.pc.unique()),fill_value=0).values
    vals,ix=np.unique(counts,return_inverse=True)
    probs.append(detect(N,vals,depth)[ix])
p=np.vstack(probs)
union=(1-(1-p).prod(axis=0)).sum()
single=sum((p[i]*np.delete(1-p,i,axis=0).prod(axis=0)).sum() for i in range(4))
check('Common depth, shared and total expected PCs',[depth,round(float(union-single),1),round(float(union),1)],[21358,633.7,2110.8])
trees=load('03_tree_models')
tc=load('03_tree_checks')
check('Domain trees, distinct domains, inferred backbone tips excluding references',[len(trees),int(trees.domains.sum()),int(trees.backbone_queries.sum())],[9,79338,889])
require(set(zip(trees.tree,trees.BIC))==set(zip(tc.tree.str.split('/').str[1],tc.model)),'tree models')
require(((tc.alrt==1000)&(tc.ufboot_observed==1000)).all(),'support')
term=load('03_terminal_groups')
check('Occupied groups, assigned loci, groups with GTDB, multiple phyla',[len(term),int(term.loci.sum()),int((term.GTDB_genomes>0).sum()),int((term.GTDB_phyla>1).sum())],[136,18839,122,42])
phy=load('03_phylogenetic_signal')
bact=phy[(phy.marker=='bac120')&(phy.subset=='direct')&phy.trait.isin(y.CA_class.unique())]
check('Bacterial tips, screening groups, significant traits',[int(bact.tips.iloc[0]),len(bact),int((bact.q<=.05).sum())],[67116,9,8])
d=load('04_matched_counts')
check('Matched anchors, control appearances, fixed tests, BY discoveries',d[['n_t','n_b','tests','by05']].sum().tolist(),[21528,95208,544136,27999])
h=load('04_enriched_arrangements')
check('Enriched group-arrangement pairs, repeated in two genera and studies',[len(h.drop_duplicates(['group','id'])),int(((h.genera>=2)&(h.projects>=2)).sum())],[27999,11490])
require(h.BY.max()<=.05,'BY cut-off')
r=load('05_radius_BY')
i=r[(r.group=='All')&(r.radius==5)].iloc[0]
check('Radius five: tests, original still in range, original still significant, all significant',[int(i.tested),int((h.radius<=5).sum()),int(i.intersection),int(i.recalculated_significant)],[185189,10952,10952,11878])
r=load('05_control_resampling')
check('Same-contig positive in all draws',int(r[(r.arm=='same_only')&(r.k==5)].by_positive_all.iloc[0]),27128)
f=load('05_flanking_families')
priority=load('05_unannotated_priority')
require(set(priority.family)<=set(f[f.all_unannotated].family),'unannotated subset')
check('Families, unannotated, prioritised',[f.family.nunique(),int(f.all_unannotated.sum()),priority.family.nunique()],[3599,262,74])
gap=load('05_distances')
check('IVD and AceK gaps (bp)',gap[gap.id==__CA_PATTERN_006__][['gap_1_bp','gap_2_bp']].median().tolist(),[38.5,14.0])
rep=load('05_disjoint_examples')
check('Primary example identifiers with support after discovery BH and held-out BY',sorted(rep[(rep.discovery_q<=.05)&(rep.held_by<=.05)].pid.unique().tolist()),[__CA_PATTERN_001__,__CA_PATTERN_006__])
u=load('06_assembly_accessions')
check('Complete, official, earlier annotations, predicted', [u.accession.nunique()]+u.annotation_type.value_counts()[['official','previous_GBFF','local_prediction']].tolist(),[3862,3827,15,20])
require(u.assembly_level.eq('Complete Genome').all() and u.decision.eq('eligible').all(),'eligibility')
d=load('06_fixed')
check('Carried forward, matched, informative, significant',d.iloc[:,1:5].sum().tolist(),[27999,9076,7882,1567])
ov=load('06_overlap')
check('Neither, informative only, recurred only, both',ov.groupby(['recurred','informative']).arrangements.sum().tolist(),[18891,32,1226,7850])
q=load('06_regions')
check('Regions, assemblies, locally positive',[q.window.nunique(),q.accession.nunique(),int(q.local.sum())],[1129,941,355])
check('By marker: eligible / local in alphabetical order',q.groupby('marker').local.agg(['size','sum']).values.tolist(),[[56,41],[40,35],[746,214],[149,32],[138,33]])
rg=load('06_region_summary').set_index('marker')
require(np.allclose(q.groupby(['marker','genus']).local.mean().groupby(level=0).mean().sort_index()*100,rg.genus_mean.sort_index()),'genus-equal fractions')
both=q[q.marker.isin(['CynS','CsoS2'])&(q.molecule=='Chromosome')].groupby(['accession','seq']).filter(lambda e:e.marker.nunique()==2)
check('Shared chromosomes, CsoS2 and CynS (regions/local)',[both.seq.nunique(),both.groupby('marker').local.agg(['size','sum']).values.tolist()],[18,[[19,19],[20,1]]])
i=load('06_duplicate_identity')
fe=load('06_duplicate_features')
a=fe[fe.accession.isin(i[i.local_windows==1].accession)]
require(a[a.rel.isin([-1,-2])].groupby(['accession','rel']).aa_sha256.nunique().eq(1).all(),'Rubisco mismatch')
check('Asymmetric pairs, downstream pseudogenes',[a.accession.nunique(),int(a[a.rel==1].pseudo.sum())],[4,2])
print('All checks passed.')
