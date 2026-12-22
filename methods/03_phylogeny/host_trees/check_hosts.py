"""Join nine candidate groups to existing BiomeMAG genome trees and GTDB R226 tips.
Run python check_hosts.py. Reads local archives only. Does not infer a new tree.
"""
from pathlib import Path
import gzip, hashlib, json, re, sys
import numpy as np
import pandas as pd
P=Path(__file__).resolve().parent
I=P/'input'; O=P/'tables'; K=P/'ids'
for folder in (O,K):folder.mkdir(exist_ok=True)
groups=['alpha','beta','gamma','HHQ','delta','zeta','theta_LCIB','iota_MICAH','iota_LCIP']
names=['α-CA','β-CA','γ-CA','η-like CA','δ-like CA','ζ-like CA','θ-like CA','ι-like CA (PF27546)','ι-like CA (LCIP63)']
def read(f,index='mag_key',columns=None):
    d=pd.read_csv(I/f,sep='\t',low_memory=False,usecols=columns)
    return d.set_index(index,verify_integrity=True) if index else d
def save(d,f,index=False):
    path=O/f
    kwargs={'compression':{'method':'gzip','mtime':0,'compresslevel':3}} if f.endswith('.gz') else {}
    d.to_csv(path,sep='\t',na_rep='NA',index=index,float_format='%.5f',**kwargs)
def tips(f,pattern=r'M[0-9]{6}'):
    raw=(I/f).read_text().strip()
    assert raw.endswith(';') and raw.count('(')==raw.count(')')
    vals=re.findall(r'(?:\(|,)('+pattern+r')(?=:)',raw)
    # These files have no commas within quoted internal labels. This check
    # ensures that the regular expression did not miss any terminal labels.
    assert len(vals)==len(set(vals)),f
    assert len(vals)==len(re.findall('(?:^|[^a-zA-Z0-9_])('+pattern+r')(?=:)',raw)),f
    return set(vals)
catalogue=read('biomemag.tsv.gz')
stats=read('S4_genomes.tsv.gz')
genome=read('genomes.tsv.gz')
assert len(catalogue)==len(genome)==len(stats)==216744
assert set(catalogue.index)==set(genome.index)==set(stats.index)
catalogue=catalogue.reindex(genome.index)
for c in ['genome_id','quality_70_5','quality_90_5']:
    assert catalogue[c].equals(genome[c]),c
u=genome.join(stats).join(catalogue[['habitat4','GTDB_subset']])
assert u.GTDB_subset.equals(u.collection.eq('GTDB'))
# Reconstruct hit set directly from locus IDs. Compare two result archives.
v=read('v4_loci.tsv.gz','query_id')
y=read('S6_loci.tsv.gz','query_id',['query_id','mag_key','CA_class','aa_sha256','CA_subgroup','tree'])
assert len(v)==len(y)==110679 and set(y.index)==set(v.index)
for col in ['mag_key','CA_class','aa_sha256','CA_subgroup']:
    assert y[col].equals(v.loc[y.index,col]),col
assert y.aa_sha256.nunique()==82237 and y.CA_subgroup.nunique()==3080
counts=y.groupby(['mag_key','CA_class']).size().unstack(fill_value=0).reindex(index=u.index,columns=groups,fill_value=0)
assert counts.equals(u[groups])
assert (u.beta==u.PF00484+u.CsoSCA).all()
assert y.index.str.split('_').str[0].to_list()==y.mag_key.to_list()
u['n_loci']=counts.sum(axis=1)
assert u.carrier.equals(u.n_loci.gt(0)) and u.carrier.sum()==83583
u['n_groups']=u[groups].gt(0).sum(axis=1)
u['CA_hit']=u[groups[:3]].sum(axis=1).gt(0)
u['CA_like_hit']=u[groups[3:]].sum(axis=1).gt(0)
for col in ['main70','main90','paired70']:
    u['n_'+col+'_loci']=v.loc[v[col]].mag_key.value_counts().reindex(u.index,fill_value=0)
u['in_main70']=u.n_main70_loci.gt(0)
u['in_main90']=u.n_main90_loci.gt(0)
assert u.in_main70.equals(u.n_paired70_loci.gt(0))
r226=read('GTDB.tsv',None)
for row in r226.itertuples():
    if (I/row.file).exists():assert hashlib.md5((I/row.file).read_bytes()).hexdigest()==row.MD5
hcounts=read('host_counts.tsv',None)
marker_sets={};direct=set();high=set();v4=set();all_species=set()
source=u.GTDB_subset
assert int(source.sum())==97808 and u.loc[source,'link'].eq('direct').all()
assert u.loc[source,'gtdb_accession'].is_unique
mapping=read('v4_mapping.tsv.gz')
for m,domain in [('bac120','Bacteria'),('ar53','Archaea')]:
    official=tips(m+'_r226.tree',r'(?:GB|RS)_GC[AF]_[0-9]+\.[0-9]+')
    taxonomy={}
    with gzip.open(I/(m+'_taxonomy_r226.tsv.gz'),'rt') as f:
        for line in f:
            a,t=line.rstrip('\n').split('\t')
            if a in official:taxonomy[a]=t
    assert set(taxonomy)==official
    all_species.update(official)
    this=u.loc[u.marker.eq(m)]
    assert this.domain.eq(domain).all() and this.representative.isin(official).all()
    for j,field in enumerate(['domain','phylum','class_name','order_name','family','genus','species']):
        labels={a:t.split(';')[j][3:] for a,t in taxonomy.items()}
        assert this.representative.map(labels).fillna('').equals(this[field].fillna('')),field
    assert this.exact_tip.eq(True).equals(this.gtdb_accession.isin(official))
    main=this[this.GTDB_subset]
    order=set(re.findall(r'(?<=[(,])([^(),:;]+)(?=[,)])',(I/(m+'_phyla.nwk')).read_text()))
    assert order==set(main.phylum)
    for label,out in [('direct',direct),('quality90',high)]:
        actual=tips(f'{m}_{label}.nwk')
        saved=read(f'{m}_{label}_tips.tsv.gz')
        expected=main[main.exact_tip.eq(True)]
        if label=='quality90':expected=expected[expected.quality_90_5]
        excluded=expected.index[expected.gtdb_accession.eq('GB___CA_ACCESSION_010__')]
        assert not u.loc[excluded,'carrier'].any()
        assert actual==set(saved.index)==set(expected.index)-set(excluded)
        assert np.array_equal(saved['any'].values,u.loc[saved.index,'carrier'].astype(int).values)
        r=hcounts[hcounts.marker.eq(m)&hcounts.subset.eq(label)].iloc[0]
        assert (r.official_tips,r.source_genomes,r.represented_species,r.analysed_tips,r.carriers)==(len(official),len(main),main.representative.nunique(),len(actual),saved['any'].sum())
        out.update(actual)
    marker_sets[m]=tips(f'v4_{m}.nwk')
    assert marker_sets[m]==set(mapping.index[mapping.marker.eq(m)])
    assert not (marker_sets[m]&v4)
    v4.update(marker_sets[m])
    print(m,'R226 species, all/accessions/carriers, species with carriers, direct carriers, context tips:',len(official),len(main),int(main.carrier.sum()),main[main.carrier].representative.nunique(),int(u.loc[list(tips(m+'_direct.nwk')),'carrier'].sum()),len(marker_sets[m]))
assert high<=direct
assert set(mapping.index)==v4==set(u.index[u.in_main70|u.in_main90])
assert len(v4)==19452
assert u.loc[list(v4),'carrier'].all()
ext=tips('v4_extended.treefile')
focal=tips('v4_focal.treefile')
cso=tips('CsoSCA_hosts.nwk')
assert focal==ext&v4 and cso<=v4 and ext<=set(u.index[u.carrier])
# All validated species links, including records deliberately outside the manuscript comparison.
u['gt_species_link']=u.representative.isin(all_species)
assert u.gt_species_link.equals(u.gtdb_accession.notna())
u['gt_direct']=u.index.isin(direct)
u['gt_quality90']=u.index.isin(high)
u['context_tree']=u.index.isin(v4)
u['context_marker']=mapping.marker.reindex(u.index)
u['local_208']=u.index.isin(ext)
u['local_141']=u.index.isin(focal)
u['CsoSCA_tree']=u.index.isin(cso)
u['sec2_species_link']=u.GTDB_subset & u.gt_species_link
u['sec2_via_species_only']=u.sec2_species_link & ~u.exact_tip.eq(True)
u['sec2_self_tip']=u.sec2_species_link & u.exact_tip.eq(True)
u['R226_extra_link']=~u.GTDB_subset & u.gt_species_link
u['rep_in_sec2_tree']=u.representative.isin(u.loc[u.GTDB_subset,'representative'])
u['record_tip_in_either_analysis']=u.gt_direct|u.context_tree|u.local_208
u['outside_sec2']=~u.sec2_species_link
u['no_sec2_or_context']=~(u.sec2_species_link|u.context_tree)
u['no_project_mapping']=~(u.sec2_species_link|u.context_tree|u.local_208)
u['no_link_even_with_extra']=~(u.gt_species_link|u.context_tree|u.local_208)
u['link_status']=np.select([u.sec2_self_tip,u.sec2_via_species_only,u.R226_extra_link],['GTDB_self','GTDB_via_species','outside_with_link'],'outside_no_link')
u['coverage_status']=np.select([u.sec2_self_tip,u.sec2_via_species_only,u.context_tree,u.local_208,u.R226_extra_link],['sec2_self','sec2_via_species','outside_sec2_in_context','outside_sec2_local_only','extra_R226_only'],'no_evidence')
u['sec2_analysis']=np.select([u.gt_direct,u.sec2_via_species_only,u.sec2_self_tip],['direct_tip','species_proxy','zero_length_removed'],'outside')
# Count units are distinct catalogue MAG keys. Per-group totals may overlap.
x=u[u.carrier].copy().sort_index()
assert x.gt_direct.equals(x.sec2_self_tip)
def keys_of(mask):return x.index[mask]
def ids(file,mask):
    keys=keys_of(mask)
    (K/(file+'.txt')).write_text(''.join(k+'\n' for k in keys))
    return len(keys)
flags={'01_all_CA_CA_like':x.carrier,'02_outside_Section2':x.outside_sec2,
'03_Section2_self_tip':x.gt_direct,'04_Section2_via_species':x.sec2_via_species_only,
'05_Section2_no_self_tip':~x.gt_direct,'06_context_tree':x.context_tree,
'07_no_Section2_or_context':x.no_sec2_or_context,'08_no_project_mapping_incl_local':x.no_project_mapping,
'09_no_evidence_even_after_extra_links':x.no_link_even_with_extra,
'10_no_MAG_key_as_tip_in_any_project_tree':~x.record_tip_in_either_analysis,
'11_R226_links_outside_Section2':x.R226_extra_link,
'12_outside_Section2_but_in_context':x.outside_sec2&x.context_tree,
'13_context_main70':x.in_main70,'14_context_main90':x.in_main90,
'15_local_added_outside_Section2':x.local_208&x.no_sec2_or_context,
'16_R226_no_species_link':~x.gt_species_link,'17_Section2_all_mapped':x.sec2_species_link}
rows=[]
for k,mask in flags.items():
    n=ids(k,mask);rows.append((k,n,n/len(x)*100,int(x.loc[mask,'n_loci'].sum())))
overview=pd.DataFrame(rows,columns=['list','distinct_carrier_MAGs','pct_of_83583','loci_in_these_MAGs'])
save(overview,'counts_by_definition.tsv')
print(overview.to_string(index=False))
columns=['genome_id','collection','habitat4','n_loci','n_groups','CA_hit','CA_like_hit','link_status','sec2_analysis','coverage_status','sec2_species_link','outside_sec2','gt_direct','gt_quality90','in_main70','in_main90','context_tree','context_marker','local_208','local_141','CsoSCA_tree','record_tip_in_either_analysis','no_sec2_or_context','no_project_mapping','R226_extra_link','gt_species_link','no_link_even_with_extra','rep_in_sec2_tree','acc','gtdb_accession','link','representative','marker','domain','phylum','class_name','species','quality_70_5','quality_90_5','representative_main70_5','representative_sensitivity90_5','n_paired70_loci','n_main70_loci','n_main90_loci',*groups,'PF00484','CsoSCA']
save(x[columns],'all_carriers.tsv.gz',True)
save(x.loc[x.R226_extra_link,columns],'additional_58_links.tsv',True)
d=x[['genome_id','collection','habitat4','n_loci','link_status','context_marker','local_208','no_link_even_with_extra','representative',*groups]]
save(d[x.outside_sec2],'outside_section2.tsv.gz',True)
def summary(label,mask):
    z=x[mask]
    return dict(group=label,carriers=len(z),sec2_in=int(z.sec2_species_link.sum()),sec2_self=int(z.gt_direct.sum()),sec2_via_species=int(z.sec2_via_species_only.sum()),sec2_out=int(z.outside_sec2.sum()),pct_outside_sec2=z.outside_sec2.mean()*100,context=int(z.context_tree.sum()),outside_sec2_in_context=int((z.outside_sec2&z.context_tree).sum()),no_sec2_or_context=int(z.no_sec2_or_context.sum()),local_extra=int((z.no_sec2_or_context&z.local_208).sum()),no_project=int(z.no_project_mapping.sum()),no_link_even_with_extra=int(z.no_link_even_with_extra.sum()))
for c in ('collection','habitat4'):
    tab=pd.DataFrame([summary(k,x[c].eq(k)) for k in sorted(x[c].unique())])
    save(tab,'by_'+c+'.tsv')
sets={'All':x.carrier,'CA including dual carriers':x.CA_hit,'CA-like only':~x.CA_hit,'CA only':~x.CA_like_hit,
      'Both CA and CA-like':x.CA_hit&x.CA_like_hit,'70/5 eligible':x.quality_70_5,'90/5 eligible':x.quality_90_5,
      '70/5 representatives':x.representative_main70_5,'90/5 representatives':x.representative_sensitivity90_5,
      'main70':x.in_main70,'main90':x.in_main90,'union_matched':x.context_tree}
save(pd.DataFrame([summary(k,m) for k,m in sets.items()]),'by_cohort.tsv')
tab=pd.DataFrame([summary(n,x[c].gt(0)) for c,n in zip(groups,names)])
tab.insert(1,'code',groups);tab['loci']=[x[c].sum() for c in groups]
tab['loci_outside_sec2']=[x.loc[x.outside_sec2,c].sum() for c in groups]
save(tab,'by_screening_group.tsv')
save(x.groupby(['link_status','context_tree','local_208']).agg(MAGs=('carrier','size'),loci=('n_loci','sum')).reset_index(),'intersections.tsv')
save(x.groupby(['coverage_status']).agg(MAGs=('carrier','size'),loci=('n_loci','sum')).reset_index(),'mutually_exclusive.tsv')
print('nMAG and nLoci in context',[(c,int(v[c].sum()),int(v.loc[v[c],'mag_key'].nunique())) for c in ['paired70','main70','main90']])
print('species in GTDB comparison',x.loc[x.GTDB_subset,'representative'].nunique())
print('extra R226 links',x[x.R226_extra_link].groupby(['link','exact_tip','rep_in_sec2_tree']).size())
