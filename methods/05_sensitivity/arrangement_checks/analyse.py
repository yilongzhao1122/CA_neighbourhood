"""Reconcile archived tests, anchor evidence, observed positions and phylogenies.
Usage: python analyse.py path/to/reader path/to/reference_checks path/to/Figure1_CA_v4
Run radius.py on the reader first. No raw sequence searches or new tree inference.
"""
from pathlib import Path
from collections import Counter
import sys, re, json, shutil, hashlib
import xml.etree.ElementTree as ET
import numpy as np
import pandas as pd
import duckdb
from scipy.optimize import brentq
from scipy.stats import beta
from Bio import Phylo

D,R,F=map(Path,sys.argv[1:4])
out=Path(__file__).resolve().parents[1]/'source_data'
reads={}
def record(f):
    where=next((k+'/'+str(f.relative_to(base)) for k,base in [('Reader',D),('Reference',R),('Figure1',F)] if f.is_relative_to(base)),f.name)
    reads[where]=hashlib.sha256(f.read_bytes()).hexdigest()
    return f
def tab(path):
    p=record(path if isinstance(path,Path) else D/path)
    if p.suffix=='.parquet':return duckdb.read_parquet(str(p)).df()
    return pd.read_csv(p,sep='\t',low_memory=False)
def save(df,name):
    df.to_csv(out/(name+'.tsv'),index=False,sep='\t',na_rep='NA')
def exact_no_controls(ms):
    """Exact upper tail and inverted lower 95% confidence bound when all events are at anchors."""
    ms=np.asarray(ms,dtype=float)
    if not len(ms):return 1.,np.nan
    prob=np.exp(-np.log1p(ms).sum())
    lb=brentq(lambda r: -np.log1p(ms/r).sum()-np.log(.05),1e-10,1e7)
    return prob,lb

L=tab('s6/guide/all_loci.tsv.gz')
K=tab('s6/guide/key_occurrences.tsv')
F1=tab(F/'refs/screen.tsv.gz')
assert len(L)==L.query_id.nunique()==110679
assert not K.duplicated(['pid','query_id']).any()
assert len(F1)==F1.mag_key.nunique()==216744
L=L.merge(F1[['mag_key','completeness','contamination','N50','representative_main70_5']],on='mag_key',validate='m:1')
assert len(L)==110679
L['radius']=L[['l','r']].min(axis=1)
assert (L.full_window==L.radius.ge(10)).all()
for r in [2,5,10]:
    flow=tab('s1/flow.tsv').set_index('CA_class')
    assert (L.groupby('CA_class').radius.apply(lambda s:s.ge(r).sum())==flow['visible'+str(r)]).all()
B=tab(R/'beta_loci.parquet')
B=B[B.strict_context & B.member_call.ne('direct_veto')]
G=tab(R/'gamma_geometry_loci.parquet')
G=G[G.strict_context]
assert set(B.query_id)==set(L[L.CA_class=='beta'].query_id)
assert set(G.query_id)==set(L[L.CA_class=='gamma'].query_id)
L=L.merge(B[['query_id','jk_flips','jk_high','diagnostic_support']],on='query_id',how='left',validate='1:1')
L=L.merge(G[['query_id','robust']],on='query_id',how='left',validate='1:1')
Z=tab('CA_context_v4/baseline/design70.tsv.gz')
Z=Z[Z.one_per_class_MAG==1]
assert len(Z)==21528 and Z.retained_m.sum()==95208
assert set(Z.target)==set(L[L.main70].query_id)
assert (Z.retained_controls.str.split(',').str.len()==Z.retained_m).all()
L=L.merge(Z[['target','retained_m']].rename(columns={'target':'query_id'}),how='left',validate='1:1')
blocks=tab('s4/hosts/blocks.tsv')
L=L.merge(blocks[['mag_key','marker','tight','broad']],how='left',validate='m:1')
M=L[L.main70].copy()
assert M.mag_key.nunique()==19223 and not M.duplicated(['CA_class','mag_key']).any()
assert M.marker.notna().all()
assert M.branch.notna().sum()==3978
L['pair']=L.query_id.isin(K[K.pid==__CA_PATTERN_005__].query_id)
assert L[L.pair].tree.eq('CsoSCA').all()
C=L[L.tree=='CsoSCA'].copy()
C['resolved_pair']=C.pair.astype('Int64').mask(C.radius<3)
C['any_flip']=C.jk_flips.gt(0)
C['phylum']=C.phylum.str.replace('p__','',regex=False).fillna('Unassigned')
T=C[C.main70].copy()
assert (len(T),T.pair.sum(),T.retained_m.sum())==(375,258,1647)
assert T.marker.eq('bac120').all()
save(C[['query_id','mag_key','phylum','genus','study_id','strand','l','r','radius','full_window','paired70','main70','main90','branch','resolved_pair','jk_flips','jk_high','retained_m','N50','completeness','GUNC_status','broad','tight']],'TableS23_CsoSCA_loci')

# A drop in observability and a change of the hypothesis family are different quantities.
rows=[]
for i in range(1,11):
    for label,x in [('All',L),('Representatives',L[L.representative_main70_5]),('CsoSCA',C),*list(L.groupby('CA_class'))]:
        v=x[x.radius>=i]
        rows.append([label,i,len(x),len(v),v.mag_key.nunique(),100*len(v)/len(x),v.pair.sum() if i>=3 else None])
save(pd.DataFrame(rows,columns=['group','radius','loci','observable','MAGs','percent','carboxysome_pattern_observed']),'observability')
grid=[]
for level,sub in [('All',L),('CsoSCA',C)]:
    a=pd.cut(sub.completeness,[-1,70,80,90,np.inf],labels=['<70','70–<80','80–<90','≥90'],right=False)
    b=pd.cut(sub.N50,[-1,10000,20000,50000,100000,np.inf],labels=['<10','10–<20','20–<50','50–<100','≥100'],right=False)
    assert a.notna().all() and b.notna().all()
    for (i,j),f in sub.groupby([a,b],observed=True):
        grid.append([level,i,j,len(f),f.mag_key.nunique(),f.full_window.sum(),100*f.full_window.mean(),f.radius.ge(3).sum(),f.pair.sum()])
save(pd.DataFrame(grid,columns=['scope','completeness_percent','N50_kb','loci','MAGs','full','full_percent','observable_3','pattern']),'assembly_quality')
ordr=['alpha','beta','gamma','delta','zeta','theta_LCIB','iota_MICAH','iota_LCIP','HHQ']
fix=tab('s5/fixed/summary.tsv').set_index('stratum').loc[ordr].reset_index()
counts=tab('s3/union/primary/class/totals.tsv')
arch=tab('s5/architecture/summary.tsv')
fix=fix.merge(counts,validate='1:1').merge(arch[['stratum','has_by_split']],validate='1:1')
assert fix.tests.sum()==544136 and fix.distinct_positive_sets.sum()==49618
save(fix[['stratum','n_t','n_b','tests','recurrent','distinct_positive_sets','bh05','by05','has_by_split']],'TableS20_group_counts')
summary=tab('s3/union/primary/class/summary.tsv')
save(summary,'all_definitions')
assert summary.tested.sum()==8257759
sums=tab('s6/numeric/all_layers.tsv')
save(sums[sums.family=='fixed'],'alternative_designs')
by=tab(out/'TableS21_enriched_arrangements.tsv')
assert (by.groupby('group').size().reindex(ordr,fill_value=0).to_numpy()==fix.by05.to_numpy()).all()
assert len(by)==27999 and not by.signed_positions_family_SHA256_orientation.str.contains(r':,|:$').any()
by=by.sort_values(['p','id'])
assert by.id.iloc[0]==__CA_PATTERN_005__
assert by.id.iloc[9]==__CA_PATTERN_007__
# Source tables for named neighbourhoods and direct member checks.
fc=tab('s6/numeric/focus.tsv')
at=tab('s6/guide/atlas_examples.tsv')
save(fc,'named_effects')
mem=tab('s5/functional/six_members.tsv')
cpos=mem[(mem.pid==__CA_PATTERN_005__)&(mem.t==1)]
assert len(cpos)==516 and set(cpos.target)==set(T[T.pair].query_id)
assert cpos.same_strand.eq(1).all() and not cpos.duplicated(['relative_ORF','target']).any()
assert cpos[cpos.relative_ORF==-3].accepted_ko.eq('K01601').all()
assert cpos[cpos.relative_ORF==3].architecture.eq('PF00936').all()
save(mem.loc[mem.pid.isin([__CA_PATTERN_005__,__CA_PATTERN_001__,__CA_PATTERN_006__]),['stratum','pid','t','target','neighbor_id','mag_key','relative_ORF','same_strand','family_id','aa_sha256','aa_len','center_gap_bp','adjacent_gap_bp','architecture','accepted_ko','accepted_defs']],'TableS24_member_evidence')
sbt=tab('s5/controls/sbtA_link.tsv')
sbt=sbt[sbt.scope0=='primary_70']
assert sbt[sbt.is_anchor==1].marker_windows.sum()==190 and sbt.is_anchor.sum()==26
save(sbt,'SbtA_family_combinations')
save(tab('s5/controls/sbtA_scopes.tsv'),'SbtA_counts')
topair=by[by.signed_positions_family_SHA256_orientation.str.contains('f28d2e52e2006bb') & by.signed_positions_family_SHA256_orientation.str.contains('6c391b0bbbe40df') & by.partners.eq(2)]
save(topair,'alternative_positions')
u=fc.query('pid==__CA_PATTERN_005__ and stratum=="beta"').iloc[0]
positions=topair.set_index(['leftmost','rightmost'])
a3=int(positions.loc[(-3,3),'anchors_with_pattern'])
a4=int(positions.loc[(-3,4),'anchors_with_pattern'])
assert u.directed_t==290 and a3+a4-u.directed_t==181
save(pd.DataFrame([[a3,a4,u.directed_t,a3+a4-u.directed_t,min(a3,a4)]],columns=['minus3_plus3','minus3_plus4','same_order_and_strand','overlap_lower_bound','overlap_upper_bound']),'overlap_bounds')
save(at.loc[at.pid.isin([__CA_PATTERN_001__,__CA_PATTERN_008__,__CA_PATTERN_005__,__CA_PATTERN_006__,__CA_PATTERN_009__,__CA_PATTERN_007__]),['stratum','pid','full_arrangement','all_family_ledger']],'source_annotations')
save(flow.reset_index(),'locus_flow')

# Recalculate one-sided tests when the FULL class control count is zero.
# A stricter anchor subset inherits only its own controls, no replacement of other copies.
cases=[(__CA_PATTERN_005__,'beta','CsoSCA'),(__CA_PATTERN_006__,'beta','beta'),(__CA_PATTERN_008__,'beta','beta'),(__CA_PATTERN_009__,'gamma','gamma')]
effect=[]; detail=[]
for id0,cl,tree in cases:
    A=M[M.CA_class==cl].copy()
    A['hit']=A.query_id.isin(K[K.pid==id0].query_id)
    expected=at[at.pid.eq(id0)&at.stratum.eq(cl)].iloc[0]
    assert A.loc[A.hit,'tree'].eq(tree).all()
    assert expected.pos_b==0 and expected.pos_t==A.hit.sum() and expected.n_b==A.retained_m.sum()
    subset=A[A.tree==tree]
    if tree=='CsoSCA':
        keep=subset.jk_flips.eq(0)
    elif tree=='beta':
        keep=subset.diagnostic_support.eq(True)
    else:
        keep=subset.robust.eq(True)
    for label,x in [('All anchors in group',A),('Domain family',subset),('Restricted family',subset[keep]),('Terminal group assigned',subset[subset.branch.notna()]),('No terminal group',subset[subset.branch.isna()])]:
        s=x[x.hit]
        p,lb=exact_no_controls(s.retained_m)
        if label=='All anchors in group':assert np.isclose(p/expected.p,1.,rtol=1e-9,atol=0)
        effect.append([id0,cl,tree,label,len(x),int(x.retained_m.sum()),len(s),0,100*len(s)/len(x),p,lb,expected.by_q if label=='All anchors in group' else np.nan,*[int((s.retained_m==j).sum()) for j in range(1,6)]])
    detail.append(subset[subset.hit][['query_id','mag_key','study_id','genus','phylum','branch','retained_m']].assign(id=id0,in_restricted=subset[subset.hit].index.isin(subset[keep].index)))
eff=pd.DataFrame(effect,columns=['id','group','domain','subset','anchors','controls','anchor_hits','control_hits','difference_pp','nominal_P','OR_one_sided_95_lower','primary_BY','m1','m2','m3','m4','m5'])
save(eff,'TableS25_anchor_sensitivity')
save(pd.concat(detail),'hit_membership')
print(eff[eff['subset'].isin(['Domain family','Restricted family'])].iloc[:,[0,3,4,5,6,8,9,10]].to_string(index=False))

# Compare taxonomy, strata and a source-block bootstrap. Each block is sampled intact.
rng=np.random.default_rng(20261216)
def boot(x,block):
    grp=x.dropna(subset=[block]).groupby(block).pair.agg(['sum','size']).to_numpy()
    b=len(grp)
    if b<2:return b,int(grp[:,1].sum()),np.nan,np.nan
    estimates=[]
    for _ in range(20):
        s=grp[rng.integers(b,size=(500,b))].sum(axis=1)
        estimates.extend(s[:,0]/s[:,1])
    return b,int(grp[:,1].sum()),*np.percentile(estimates,[2.5,97.5])
tax=[]
for label,x in [('Primary',T),('90/5 representatives',C[C.main90]),('Without placement reversals',T[~T.any_flip]),('Full screen, ±10',C[C.full_window]),('Full screen, ±3',C[C.radius>=3]),('Full screen, ±3 to ±9',C[C.radius.between(3,9)])]:
    for phy,y in [('All',x),*list(x.groupby('phylum'))]:
        tax.append([label,phy,len(y),int(y.pair.sum()),y.pair.mean(),y.genus.nunique(),y.study_id.nunique(),y.broad.nunique()])
tax=pd.DataFrame(tax,columns=['scope','phylum','loci','hits','fraction','known_genera','known_studies','broad_blocks'])
save(tax,'TableS26_host_distribution')
boots=[]
for phy,y in [('All',T),*list(T.groupby('phylum'))]:
    for block in ['broad','tight','study_id']:
        sy=y.dropna(subset=[block])
        boots.append([phy,block,len(sy),sy.pair.sum(),sy.pair.mean(),*boot(sy,block)])
save(pd.DataFrame(boots,columns=['phylum','block_type','n','hits','fraction','blocks','covered','q025','q975']),'block_resampling')
print(tax[tax.phylum.isin(['All','Cyanobacteriota','Pseudomonadota'])].iloc[:,:5].round(3).to_string(index=False))
print('coverage:',len(L[L.radius>=2]),len(L[L.radius>=5]),len(L[L.radius>=10]), 'strict',M[M.tree=='beta'].diagnostic_support.sum())
# Host tree pruned to the complete primary sample of CsoSCA anchors. Sum collapsed branch lengths.
def prune(t,keep):
    if t.is_terminal():return t if t.name in keep else None
    children=[ch for c in t.clades if (ch:=prune(c,keep)) is not None]
    if not children:return None
    if len(children)==1:
        c=children[0]
        c.branch_length=(c.branch_length or 0)+(t.branch_length or 0)
        return c
    t.clades=children
    t.confidence=None
    return t
tree=Phylo.read(record(D/'s4/hosts/bac120.nwk'),'newick')
tree.root=prune(tree.root,set(T.mag_key))
tree.root.branch_length=0
assert {x.name for x in tree.get_terminals()}==set(T.mag_key)
Phylo.write(tree,out/'CsoSCA_hosts.nwk','newick',format_branch_length='%1.10f')

# Read the family and strand records for every displayed domain-tree exemplar.
A=tab('s4/atlas/rows.tsv')
panel='backbone_CsoSCA___CA_PATTERN_005__'
A=A[A.panel==panel][['row','leaf','example','example_hit','all_loci','observable','positive','unseen']].copy()
A=A.merge(C[['query_id','mag_key','phylum','genus','l','r','pair','main70','strand','radius']],left_on='example',right_on='query_id',validate='1:1')
assert len(A)==90
panel_path=record(D/('s4/atlas/svg/'+panel+'.svg'))
flags={}
for item in ET.parse(panel_path).findall('.//{*}title'):
    m=re.fullmatch(r'(M\d+_\d+)\s+([-+]\d+)\s+F(\d+)\s+(同向|反向)',item.text or '')
    if m:
        key=(m[1],int(m[2]))
        assert key not in flags
        flags[key]=int(m[3])*(1 if m[4]=='同向' else -1)
for i in range(-10,11):
    if i==0:continue
    A['orf_%+d'%i]=pd.array([flags.get((q,i)) for q in A.example],dtype='Int64')
for j in list(range(-10,0))+list(range(1,11)):
    assert (A['orf_%+d'%j].notna()==(A.l if j<0 else A.r).ge(abs(j))).all()
assert (A.filter(regex='^orf_').notna().sum(axis=1)==A.l.clip(upper=10)+A.r.clip(upper=10)).all()
assert (A.pair==((A['orf_-3']==__CA_PATTERN_010__)&(A['orf_+3']==__CA_FAMILY_004__)).fillna(False)).all()
A['resolved_pair']=A.pair.astype('Int64').mask(A.radius<3)
A['any_flip']=A.example.isin(set(C[C.any_flip].query_id))
A['genus']=A.genus.str.replace('g__','',regex=False)
cross=[]
for ph,y in A.groupby('phylum'):
    v=y[y.l>=4]
    h=v['orf_-4'].eq(__CA_FAMILY_004__)&v['orf_-3'].eq(__CA_PATTERN_010__)
    cross.append([ph,len(y),len(v),h.sum(),(h & v.resolved_pair.eq(1)).sum()])
save(pd.DataFrame(cross,columns=['phylum','examples','observable_minus4','shell_minus4_RbcL_minus3','also_RbcL_minus3_shell_plus3']),'domain_positions')
save(A.drop(columns=['pair','query_id','example_hit']),'TableS27_domain_tree_examples')
shutil.copy(record(D/'s4/CsoSCA/core50.treefile'),out/'CsoSCA_domains.nwk')
print('illustrated domains',A.resolved_pair.value_counts(dropna=False).to_dict(),len(flags))
branches=tab('s6/guide/branch_stability.tsv')
Q=tab('s6/guide/branch_compact.tsv')
branch=Q[Q.pid==__CA_PATTERN_005__].merge(branches[['stratum','strong_all_four']],on='stratum')
save(branch.drop(columns=['display']),'branch_enrichment')
save(branches.drop(columns=['label']),'branch_checks')
assert branches[branches.strong_all_four].tests.sum()==40055
mapping=tab('s4/beta/branch_core50/assignments.tsv')
cca_group=mapping.loc[mapping.leaf.eq('R_CAref_CcaA'),'branch'].item()
assert (L.branch==cca_group).sum()==148
cca=Q[Q.stratum.eq('beta/'+cca_group)]
assert len(cca)==228 and cca.by_q.le(0.05).sum()==6
save(cca.drop(columns=['display']),'CcaA_branch_tests')
assert len(Q)==108958 and Q.by_q.le(.05).sum()==6486

# Stability, alternative controls, held-out cohorts and null diagnostics.
res=tab('s3/resampling/fixed/overall.tsv')
n=tab('s6/numeric/arm_overview.tsv')
res=res.merge(n[['arm','k','p0_target_min','p0_target_max','p0_background_min','p0_background_max']],how='right',validate='1:1')
cp=tab('s3/resampling/six/summary.tsv')
cp=cp[(cp.panel==0)&(cp.pid==__CA_PATTERN_005__)]
assert len(cp)==90 and (cp.actual_reps==30).all()
assert cp.pos_reps.sum()==2700 and cp.zero_reps.sum()==2700
res=res.merge(cp[['arm','k','nt_min','nt_max','t_min','t_max','b_min','b_max','pos_reps','zero_reps','median_pp']].rename(columns={s:'cso_'+s for s in cp.columns if s not in ['arm','k']}),on=['arm','k'],how='right',validate='1:1')
save(res,'TableS28_control_resampling')
print('Cso positive runs',res.cso_pos_reps.sum(),'zero',res.cso_zero_reps.sum())
save(tab('s3/union/conditional_order/summary.tsv'),'conditional_order')
save(tab('s3/union/conditional_order/null/corrected.tsv'),'order_null')
save(tab('s5/architecture/summary.tsv'),'architecture')
save(tab('s5/architecture/six.tsv'),'architecture_examples')
save(tab('s6/guide/host_cases.tsv'),'host_deletions')
rel=tab('s6/null_check/full_relabel.tsv')
assert len(rel)==1001 and rel.iloc[0].by05==27999 and (rel.iloc[1:].by05==0).all()
save(rel,'relabelled_sets')
save(tab('s3/calibration/ordinary_counts.tsv').query('fam=="fixed"'),'pseudo_centres')
print('two-sided null bound',beta.ppf(.975,1,1000))
held=[]
for method in ['validation','sym_validation']:
    for mode in ['clean','center_block']:
        f=tab('s3/'+method+'/'+mode+'/summary.tsv')
        s=f[f.fam=='fixed']
        rows=s.groupby('result').hypotheses.sum().to_dict()
        held.append([method,mode,s.hypotheses.sum(),rows['no_callable_group'],rows['observable_zero'],rows['tested'],s.selected.sum(),s.both05.sum(),s.confirmed_by.sum()])
save(pd.DataFrame(held,columns=['assignment','restriction','hypotheses','unobservable','observed_zero','tested','selected','both_BH','discovery_BH_holdout_BY']),'TableS29_holdout')
save(tab('s3/differences/combined_to_high.tsv').query('kind in [3,4]'),'quality_overlap')
for pth in ['s3/union/reselect/DONE.json','s1/arms/design.json','s6/null_check/DONE.json','s2/dictionary/union/DONE.json','s6/numeric/INTEGER.json','s3/union/conditional_order/null/CORRECTION.json','s3/union/primary/class/DONE.json','s4/hosts/bac120.log','s4/CsoSCA/core50.result.json','s6/browser/INDEX.json']:
    record(D/pth)
rsel=json.loads((D/'s3/union/reselect/DONE.json').read_text())
(out/'anchor_reselection.json').write_text(json.dumps({k:v for k,v in rsel.items() if k!='utc'},indent=2))
save(pd.DataFrame(list(reads.items()),columns=['file','SHA256']),'input_hashes')

