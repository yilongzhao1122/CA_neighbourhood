"""Recalculate descriptive results from exported positions, without genomic sequence searches."""
from pathlib import Path
from itertools import combinations
import pandas as pd
import numpy as np
from check_enrichment import check_correction,check_totals
base=Path(__file__).resolve().parent
def read(n):return pd.read_table(base/'data'/(n+'.tsv'),keep_default_na=False)
def save(d,n):d.to_csv(base/'tables'/(n+'.tsv'),index=False,sep='\t',float_format='%.8g')
def verify_marker(g,marker):
    tags={r.rel:set(r.tags.split(',')) for r in g.itertuples()}
    same={r.rel for r in g.itertuples() if r.same_strand}
    allhits=set.union(*tags.values())
    if marker=='CsoS2':
        return bool(tags[0]&{'PF12288','NF050159','NF050161'} and allhits&{'K01601','PF00016','PF02788'} and allhits&{'PF00936','PF03319'})
    if marker=='CynS':return 'PF02560' in tags[0]
    if marker=='SbtA':return 'PF05982' in tags[0] and 1 in same and 'PF00543' in tags[1]
    if marker=='AceK':return {'K00906','PF06315'}<=tags[0] and any('K00253' in tags[i] for i in same)
    if marker=='NarI':return all(i-5 in same and t in tags[i-5] for i,t in enumerate(['K02575','K02575','K00370','K00371','K00373','K00374']))
    raise ValueError(marker)
order=['CsoS2','AceK','CynS','SbtA','NarI']
m=read('markers').set_index('window',drop=False)
w=read('window_genes')
ca=read('ca_coordinates')
assert len(ca)==5183 and ca.callable.sum()==5181 and ca.loc[ca.callable,'accession'].nunique()==2947
assert not set(ca[~ca.callable].accession)&set(m.accession)
w=w.join(m[['accession','seq','marker']],on='window')
w=w.merge(ca[['accession','seq','position','family']],on=['accession','seq','position'],how='left',validate='m:1')
w['local']=w.family.notna()
w['flag']=w.pseudo.eq(1)|w.partial.eq(1)|~w.is_full.astype(bool)
w['unaccepted_product']=~w.local&w['product'].str.contains('carbonic anhydrase',case=False)
assert w.groupby('window').size().eq(21).all() and len(w)==21*len(m)
for k,g in w.groupby('window'):
    assert set(g.rel)==set(range(-10,11)) and verify_marker(g,m.at[k,'marker'])
    assert g.loc[g.rel==0,'position'].item()==m.at[k,'position']
    assert ((g.strand==m.at[k,'strand'])==g.same_strand).all()
local=w[w.local].copy()
m['n_candidates']=m.accession.map(ca.groupby('accession').size()).fillna(0).astype(int)
m['genome_families']=m.accession.map(ca.groupby('accession').family.agg('|'.join)).fillna('')
m['genome_PF00484']=m.genome_families.str.contains('PF00484')
m['genome_beta']=m.genome_PF00484|m.genome_families.str.contains('CsoSCA')
m['uncertain']=w.groupby('window').uncertain.any()
m['flag']=w.groupby('window').flag.any()
m['unaccepted_product']=w.groupby('window').unaccepted_product.any()
m['n_local']=local.groupby('window').size().reindex(m.index,fill_value=0)
m['local']=m.n_local>0
m['same_strand_local']=m.index.isin(local[local.same_strand].window)
m['local_5']=m.index.isin(local[local.rel.abs()<=5].window)
m['local_PF00484']=m.index.isin(local[local.family.str.contains('PF00484')].window)
m['local_beta']=m.index.isin(local[local.family.str.contains('PF00484|CsoSCA')].window)
m['local_families']=local.groupby('window').family.agg('|'.join).reindex(m.index,fill_value='')
m['offsets']=local.groupby('window').rel.apply(lambda x:'|'.join('%+d'%i for i in x)).reindex(m.index,fill_value='')
m['state']=np.select([m.uncertain,m.local,m.n_candidates.gt(0)],['Unresolved','Local','Elsewhere only'],default='No detection')
save(m,'all_marker_loci')
z=m[~m.uncertain]
ll=local[local.window.isin(z.index)]
assert not ll.duplicated(['seq','position']).any()
save(ll[['marker','window','accession','seq','rel','same_strand','position','lo','hi_lift','protein_id','family']],'local_candidates')
save(ll.groupby(['marker','rel','same_strand','family']).size().reset_index(name='candidates'),'position_counts')
rows=[]
for n in order:
    g=z[z.marker==n]
    strict=g[~g.flag]
    ann=g[(~g.flag)&(~g.unaccepted_product)]
    obs=g.groupby('accession').local
    rows.append(dict(marker=n,all_windows=sum(m.marker==n),unresolved=sum((m.marker==n)&m.uncertain),assessed=len(g),local=g.local.sum(),
        elsewhere=sum(g.state=='Elsewhere only'),undetected=sum(g.n_candidates==0),assemblies=g.accession.nunique(),genera=g.genus.nunique(),
        local_5=g.local_5.sum(),cooriented=g.same_strand_local.sum(),strict_total=len(strict),strict_local=strict.local.sum(),
        strict_with_product_check=len(ann),strict_with_product_local=ann.local.sum(),genus_mean=g.groupby('genus').local.mean().mean(),
        assembly_mean=obs.mean().mean(),with_beta=g.genome_beta.sum(),with_local_beta=g.local_beta.sum(),
        duplicated=(obs.size()>1).sum(),discordant=(obs.nunique()>1).sum(),official=(g.annotation=='official').sum(),
        official_local=g[g.annotation=='official'].local.sum()))
tab=pd.DataFrame(rows)
save(tab,'summary')
save(z.groupby(['marker','genus']).agg(windows=('local','size'),positive=('local','sum'),assemblies=('accession','nunique'),PF00484_anywhere=('genome_PF00484','sum'),PF00484_local=('local_PF00484','sum')).reset_index(),'by_genus')
print(tab.to_string(index=False))
print('Total assessed, assemblies, genera, local windows and distinct local CA calls:',len(z),z.accession.nunique(),z.genus.nunique(),sum(z.local),len(ll))
# Compare identical marker sequences, omitting singletons from concordance counts.
hashes=w[w.rel.eq(0)].set_index('window').aa_sha256
assert hashes.str.fullmatch('[a-fA-F0-9]{64}').all()
proteins=z.assign(marker_sha256=z.index.map(hashes)).groupby(['marker','marker_sha256']).agg(
    loci=('local','size'),local=('local','sum'),assemblies=('accession','nunique'),
    genera=('genus','nunique'),windows=('window',lambda a:'|'.join(a))).reset_index()
proteins['state']=np.select([proteins.loci.eq(1),proteins.local.eq(0),proteins.local.eq(proteins.loci)],
        ['Singleton','None local','All local'],default='Variable')
save(proteins,'identical_marker_sequences')
rep=proteins[proteins.loci.gt(1)]
assert len(rep)==129 and rep.loci.sum()==479 and rep.genera.max()==1
assert rep.state.value_counts().to_dict()=={'None local':76,'All local':52,'Variable':1}
assert set(z.loc[rep[rep.state.eq('Variable')].windows.iloc[0].split('|'),'strain'])=={'GT2'}
print('Repeated markers, loci and groups spanning assemblies',len(rep),rep.loci.sum(),rep.assemblies.gt(1).sum())
print(pd.crosstab(rep.marker,rep.state).to_string())
piv=z.pivot_table(index='accession',columns='marker',values='local',aggfunc='max')
rows=[]
for a,b in combinations(order,2):
    t=piv[[a,b]].dropna().astype(bool)
    rows.append(dict(first=a,second=b,assemblies=len(t),both=(t[a]&t[b]).sum(),first_only=(t[a]&~t[b]).sum(),second_only=(~t[a]&t[b]).sum(),neither=(~t[a]&~t[b]).sum()))
save(pd.DataFrame(rows),'all_paired_comparisons')
v=z[z.marker.isin(['CsoS2','CynS'])&z.accession.isin(piv.dropna(subset=['CsoS2','CynS']).index)]
assert v.groupby('accession').seq.nunique().eq(1).all() and v.molecule.eq('Chromosome').all()
assert not w[w.window.isin(v.index)].duplicated(['seq','position']).any()
pa=v.groupby('accession').agg(chromosome=('seq','first'),species=('species','first'),strain=('strain','first'),genus=('genus','first'),PF00484_anywhere=('genome_PF00484','first'),n_candidates=('n_candidates','first'),genome_families=('genome_families','first'),flag=('flag','max'))
for n in ['CsoS2','CynS']:
    r=v[v.marker==n].groupby('accession')
    pa[n+'_windows']=r.size()
    pa[n+'_local']=r.local.sum()
    pa[n+'_cooriented']=r.same_strand_local.sum()
    pa[n+'_local_families']=r.local_families.apply(lambda f:'|'.join(v for v in f if v))
save(pa.sort_values(['species','strain']).reset_index(),'paired_chromosomes')
print('CsoS2 + CynS pairs',len(pa),pa.genus.nunique(),pa.species.nunique(),pa.groupby(['flag','CynS_local']).size().to_dict(),pa.PF00484_anywhere.sum())
print(pa[pa.CynS_local>0].to_string())
print('Pseudomonas, Bradyrhizobium',z[z.marker.eq('CynS')&z.genus.isin(['Bradyrhizobium','Pseudomonas'])].groupby('genus')[['local','local_PF00484','genome_PF00484','flag']].sum().to_dict())
d=z[z.marker=='CsoS2']
d=d[d.duplicated('accession',keep=False)]
assert d.groupby('accession').seq.nunique().eq(1).all() and d.molecule.eq('Chromosome').all()
assert not w[w.window.isin(d.index)].duplicated(['seq','position']).any()
save(d,'paired_carboxysome_loci')
rows=[]
for ac,group in d.groupby('accession'):
    p=w[w.window.isin(group.index)]
    r=dict(accession=ac,species=group.species.iloc[0],strain=group.strain.iloc[0],local_windows=group.local.sum())
    for i,k in [(-2,'Rubisco_L'),(-1,'Rubisco_S'),(0,'CsoS2')]:
        u=p[p.rel==i]
        r[k+'_identical']=u.aa_sha256.ne('').all() and u.aa_sha256.nunique()==1
    rows.append(r)
save(pd.DataFrame(rows),'paired_protein_identity')
print(pd.DataFrame(rows).to_string(index=False))
r=read('rubisco_shell_check')
assert r.callable.all()
print('Alternative Rubisco + shell',len(r),r.ambiguous.sum(),r[~r.ambiguous].families.value_counts().to_dict())
print('CynS only background',z[(z.marker=='CynS')&~z.local].genome_PF00484.sum())
print('Product audit',z[z.unaccepted_product].groupby('marker').size().to_dict())
if __name__=='__main__':
    check_totals()
    check_correction()
    assert (len(m),len(z),len(ll),len(pa),len(d))==(1144,1129,357,18,12)
    assert tab.local.tolist()==[35,41,214,33,32]
    assert sum(pa.CsoS2_local>0)==18 and sum(pa.CynS_local>0)==1
    assert len(proteins)==779 and rep.assemblies.gt(1).sum()==127
    assert z.accession.nunique()==941 and z.local.sum()==355
    assert tab.strict_total.tolist()==[30,52,585,119,95] and tab.strict_local.tolist()==[28,37,170,30,29]
    assert len(pa[~pa.flag])==12 and pa[~pa.flag].CynS_local.sum()==1
    assert pa.PF00484_anywhere.sum()==10 and pa.CsoS2_windows.sum()==19 and pa.CynS_windows.sum()==20
    assert pa.CsoS2_local.sum()==19 and pa.CynS_local.sum()==1 and pa.CynS_cooriented.sum()==0
    assert r.ambiguous.sum()==1 and r[~r.ambiguous].families.eq('CsoSCA').sum()==44
    assert (r[~r.ambiguous].families=='').sum()==7
    assert z[z.marker.eq('CynS')&~z.local].genome_PF00484.sum()==471
    assert z[z.marker.eq('CsoS2')&z.local].local_families.eq('CsoSCA').all()
    for genus,count,positive in [('Bradyrhizobium',179,0),('Pseudomonas',104,95)]:
        g=z[z.marker.eq('CynS')&z.genus.eq(genus)]
        assert len(g)==count and g.genome_PF00484.all() and g.local_PF00484.sum()==positive
    print('All checks passed.')

# Keep recurrence and informativeness as separate binary variables.
totals=pd.read_table(base/'data'/'BY_inputs.tsv.gz')
fixed=totals[totals.fixed_arrangement].copy()
cross=fixed.assign(recurrent=fixed.isolate_hits.fillna(0).gt(0),
                   informative=fixed.ln_p.notna(),
                   significant=fixed.reported_BY_q.le(.05)).groupby(
                       ['recurrent','informative']).agg(arrangements=('fixed_arrangement','size'),
                                                      significant=('significant','sum')).reset_index()
save(cross,'recurrence_and_informative_comparisons')
only=read('control_only_tests')
assert cross.arrangements.tolist()==[18891,32,1226,7850] and cross.significant.tolist()==[0,0,0,1567]
assert len(only)==32 and only.matched_control_hits.gt(0).all() and only.matched_anchor_hits.eq(0).all()
print(cross.to_string(index=False))

# Figure 5. A region can contain more than one candidate. The family columns count proteins.
families=ll.groupby(['marker','family']).size().unstack(fill_value=0).reindex(order)
assert families.sum().sum()==357 and families['CsoSCA'].sum()==35
assert families['β-CA (PF00484)'].sum()==320 and families['α-CA'].sum()==2
save(families.reset_index(),'local_genes_by_family')
assert ll.same_strand.sum()==354
plus_two=ll.loc[ll.marker.eq('NarI')&ll.rel.eq(2),'window']
spacers=w.loc[w.window.isin(plus_two)&w.rel.eq(1)]
assert len(spacers)==27 and spacers['product'].eq('peptidylprolyl isomerase').all()
save(spacers[['window','accession','seq','protein_id','product','tags','same_strand']],'genes_between_NarI_and_CA')
assert len(ll[ll.marker.eq('NarI')&ll.rel.eq(1)])==2
assert len(z[z.marker.eq('SbtA')])==138 and not len(ll[ll.marker.eq('SbtA')&ll.rel.eq(1)])
bygenus=pd.read_table(base/'tables'/'by_genus.tsv')
cn=bygenus[bygenus.marker.eq('CynS')].sort_values(['windows','genus'],ascending=[False,True])
assert cn.head(4).windows.sum()==395 and cn.head(4).PF00484_local.sum()==179
assert cn.head(4).windows.eq(cn.head(4).PF00484_anywhere).all()
save(cn,'cyanase_genus_rank')

# Use the shorter arc between the lower genomic coordinates on a circular chromosome.
chrom=read('chromosomes').set_index('seq')
def between(x,y,N):
    assert 1<=x<=N and 1<=y<=N
    return min(abs(x-y),N-abs(x-y))
from itertools import product
measure=[]
for ac,g in v.groupby('accession'):
    seq=g.seq.iloc[0]
    bp=chrom.at[seq,'bp']
    pf=ca[ca.accession.eq(ac)&ca.family.str.contains('PF00484')]
    assert pf.seq.eq(seq).all() and len(pf)<=1
    for i,j in product(g[g.marker.eq('CsoS2')].itertuples(),g[g.marker.eq('CynS')].itertuples()):
        measure.append(dict(accession=ac,seq=seq,chromosome_bp=bp,CsoS2_window=i.window,CynS_window=j.window,
                CsoS2_low_bp=i.lo,CynS_low_bp=j.lo,shorter_arc_bp=between(i.lo,j.lo,bp),
                PF00484_copies_on_chromosome=len(pf)))
detail=pd.DataFrame(measure)
save(detail,'all_carboxysome_cyanase_distances')
short=detail.sort_values('shorter_arc_bp').drop_duplicates('accession').set_index('accession')
panel=pa.join(short[['shorter_arc_bp','PF00484_copies_on_chromosome']]).sort_values('shorter_arc_bp').reset_index()
assert len(panel)==18 and panel.PF00484_copies_on_chromosome.sum()==10
assert sum((panel.CsoS2_windows>1)|(panel.CynS_windows>1))==3
save(panel,'paired_chromosomes')
print('Shortest marker separations (bp), range:',panel.shorter_arc_bp.min(),panel.shorter_arc_bp.max())

# Figure 6. Shared family links never use a hit-to-reference percent as pairwise identity.
family_links=read('same_MAG_family')
key=set()
for r in family_links.itertuples():
    key.add((r.window_1,r.rel_1,r.window_2,r.rel_2))
    key.add((r.window_2,r.rel_2,r.window_1,r.rel_1))
segments=[]; links=[]; distances=[]
for ac,group in d.groupby('accession'):
    pair=group.sort_values(['local','lo'],ascending=[False,True])
    p1,p2=list(pair.itertuples())
    length=chrom.at[p1.seq,'bp']
    assert p1.seq==p2.seq and chrom.at[p1.seq,'topology']=='circular'
    distances.append(dict(accession=ac,strain=p1.strain,seq=p1.seq,chromosome_bp=length,upper_low_bp=p1.lo,
                          lower_low_bp=p2.lo,linear_difference_bp=abs(p1.lo-p2.lo),shorter_arc_bp=between(p1.lo,p2.lo,length)))
    twins=[]
    for idx,member in enumerate([p1,p2]):
        curr=w[w.window.eq(member.window)].sort_values('rel').copy()
        curr['strain']=member.strain
        curr['row_in_pair']=idx+1
        curr['shown']=curr.rel.between(-2,10)
        segments.append(curr)
        twins.append(curr)
    for u,h in product(twins[0].itertuples(),twins[1].itertuples()):
        ident=bool(u.aa_sha256) and u.aa_sha256==h.aa_sha256
        common=(u.window,u.rel,h.window,h.rel) in key
        if not (ident or common):continue
        links.append(dict(accession=ac,strain=p1.strain,upper_window=u.window,lower_window=h.window,upper_rel=u.rel,lower_rel=h.rel,
            upper_protein=u.protein_id,lower_protein=h.protein_id,identical_translation=ident,same_MAG_family=common,
            offset_changed=u.rel!=h.rel,shown=u.shown and h.shown))
segments=pd.concat(segments)
save(segments[['accession','seq','strain','row_in_pair','window','rel','shown','strand','same_strand','lo','hi_lift','gene','locus','protein_id','aa_sha256','product','tags','pseudo','partial']],'carboxysome_pair_features')
save(pd.DataFrame(distances),'carboxysome_pair_distances')
links=pd.DataFrame(links)
save(links,'carboxysome_pair_links')
assert len(links[(links.strain=='GT2')&links.identical_translation&links.offset_changed&links.shown])==5
print(pd.DataFrame(distances)[['strain','shorter_arc_bp']].to_string(index=False))
print(links[links.shown].groupby(['identical_translation','offset_changed']).size())
print('Cross-position, family, strand, genus and distance checks passed.')

# Account for all five regions without a local candidate. Keep loci and hosts distinct.
carb = z.loc[z.marker.eq("CsoS2")].copy()
carb["regions_in_assembly"] = carb.groupby("accession").window.transform("size")
carb["regions_with_local_CA"] = carb.groupby("accession").local.transform("sum")
assert carb.groupby("accession").seq.nunique().eq(1).all()
assert carb.groupby("accession").local.any().sum() == 33
by_copy = carb.groupby("regions_in_assembly").local.agg(["size", "sum"])
assert by_copy.to_dict("index") == {1: {"size": 28, "sum": 27}, 2: {"size": 12, "sum": 8}}
exceptions = carb.loc[~carb.local].copy()
assert sum(exceptions.regions_with_local_CA == 1) == 4
solo = exceptions.loc[exceptions.regions_in_assembly == 1].iloc[0]
assert solo.strain == "HaS4" and solo.flag
assert w.loc[(w.window == solo.window) & (w.rel == 9), "pseudo"].item() == 1
columns = ["species","strain","accession","seq","window","regions_in_assembly",
           "regions_with_local_CA","state","flag","genome_families"]
save(carb[columns].reset_index(drop=True).sort_values(["regions_in_assembly","strain","window"]),"carboxysome_loci_by_host")
print("Local CA at carboxysome regions, by number of regions in each isolate:")
print(by_copy.to_string())
print("Four of five regions without a local CA shared a chromosome with a positive region.")
identity_table = pd.read_table(base / "tables" / "paired_protein_identity.tsv")
discordant = identity_table[identity_table.local_windows == 1]
assert len(discordant) == 4
assert discordant[["Rubisco_L_identical", "Rubisco_S_identical"]].all().all()
assert discordant.loc[discordant.CsoS2_identical, "strain"].tolist() == ["GT2"]
print("Both Rubisco subunits match within all four discordant pairs. Only GT2 also matches at CsoS2.")
