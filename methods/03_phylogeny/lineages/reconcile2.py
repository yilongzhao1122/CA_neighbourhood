from core import *
import json
d=rd('decisions','inputs')
q=rd('final_counts','inputs');sig=rd('signal_counts','inputs');m=rd('margin_loss','inputs')
assert (d.groupby('lane').loci.sum()==q.groupby('lane').loci.sum()).all()
n=int(json.load(open(root/'inputs/scope.json'))['all_proteins'])
assert n==634368760 and d.loci.sum()==1589102
save(sig[sig.sig.str.fullmatch('PF[0-9]+|COG[0-9]+')],'S13_profiles.tsv')
v=d.set_index(['lane','result']).loci
f=q.set_index(['lane','final_layer']).loci
a=rd('S6_loci')
def flow(branch,parts):
 count=d[d.lane==branch].loci.sum()
 rows=[[branch,'Routed loci',count,0,count]]
 for reason,lose in parts:
  loss=sum(v[branch,k] for k in lose) if isinstance(lose,list) else lose
  rows.append([branch,reason,count,loss,count-loss]);count-=loss
 assert count==sum(a.CA_class==branch)
 return rows
beta=flow('beta',[('Partial ORF',['partial']),('Outside the two Pfam profiles or missing Cys–His–Cys',['outside']),('Prior hydrolase placement',['historical_hydro_veto']),('Asp–Arg pair unresolved',['dyad_unclear']),('No qualifying reference score margin',['no_positive_margin']),('Discordant template positions in PF00484',['nonconcordant_structure']),('Sensitivity to reference choice',['sensitive_to_reference']),('Unresolved placement',['beta_uncertain']),('Conflicting evidence on review',int(f['beta','review_conflict'])),('Individual PF00484 domain placement',int(f['beta','context_core']-sum(a.CA_class=='beta')))])
gamma=flow('gamma',[('Partial ORF',['partial']),('Transferase warning',['transferase_alert']),('Scaffold warning',['scaffold_layer']),('No concordant triad in shared region',['no_shared_geometry']),('No qualifying reference score margin',['no_positive_margin']),('Fusion or conflict on review',int(v['gamma','gamma_extended_region']+v['gamma','gamma_legacy_region']-f['gamma','context_core']))])
alpha=flow('alpha',[('Partial ORF',['partial']),('Outside primary α-CA criteria',['outside'])])
counts=pd.DataFrame(alpha+beta+gamma,columns=['route','first_exclusion','input','excluded','retained'])
save(counts,'S13_filtering.tsv');print(counts[['route','excluded','retained']].T.to_string())
assert all(m.groupby('lane').loci.sum()<=v.xs('no_positive_margin',level=1))
z=m.groupby(['lane','comparison']).loci.sum().unstack()
z['other_or_no_concordant_geometry']=v.xs('no_positive_margin',level=1)-z.sum(axis=1)
save(z.reset_index(),'S13_margins.tsv');print(z.to_string())
# Explicitly separate same-site triads from extra copies of a domain in the same protein.
p=rd('mapped','inputs');o=rd('S6_occurr')
h=o.merge(p,on='query_id',suffixes=('','_screen'))
h=h[h.mapped_residues.notna()].copy()
h['contains_sites']=h.mapped_residues.str.split(',').str[0].astype(int).ge(h.start_aa)&h.mapped_residues.str.split(',').str[2].astype(int).le(h.end_aa)
h['has_another_matching_copy']=h.groupby('query_id').contains_sites.transform('any')
out=h[~h.contains_sites];save(out,'S19_outside.tsv')
mism=out[~out.has_another_matching_copy];assert len(mism)==4 and mism.tree.eq('gamma').all()
l=a[~a.query_id.isin(mism.query_id)]
print('after excluding four',l.mag_key.nunique(),l[l.tree=='gamma'].mag_key.nunique(),mism.full_sha.nunique(),mism.domain_sha.nunique(),mism.kind.unique())
assert l.assigned.sum()==18839 and mism.branch.isna().all()
# Count only reference tips used in tree construction.
r=pd.read_csv(root/'inputs/panel.tsv',sep='\t');t=rd('S7_groups')
e=o[o.domain_sha.isin(r[r.status=='query_overlap'].sha)]
print('identical to a withheld reference',len(e),e.branch.value_counts(dropna=False).to_dict())
s=protein('Split_tests');z=s[s.supported & s.recurrent & s.ref_tips.notna()]
k=t[t.recurrent&t.loci.gt(0)&t.ref_tips.isna()].copy()
k['larger_recurrent_with_ref']=[any(set(v.tips.split(','))<set(b.split(',')) for b in z[z.tree==v.tree].tips) for v in k.itertuples()]
save(k[['tree','branch','loci','larger_recurrent_with_ref']],'S16_repeated.tsv')
# Cross-domain evaluations: all theta-like hosts plus the lone bacterial host on the other split.
c=rd('cases','inputs');j=rd('contig_lengths','inputs')
u=c.merge(j,on='contig',validate='1:1')
assert len(u)==12 and (u.cds_to<=u.length_bp).all()
u['distance_to_nearest_end_bp']=np.minimum(u.cds_from-1,u.length_bp-u.cds_to)
save(u,'S17_contigs.tsv')
# Copy-count histogram with zeros retained.
y=rd('S4_genomes');y['combined']=y[groups].sum(axis=1)
save(y[groups+['combined']].apply(pd.Series.value_counts).fillna(0).astype(int).rename_axis('copies').reset_index(),'S14_frequency.tsv')
print(y.combined.value_counts().to_dict())
