"""Check tip IDs and compare analytic cohorts without reconstructing trees."""
import pandas as pd
import numpy as np
from pathlib import Path
import re
root=Path(__file__).resolve().parent
H=root/'host'
out=root/'trees';out.mkdir(exist_ok=True)
def read(p):return pd.read_csv(p,sep='\t',low_memory=False)
def indexed(p):return read(p).set_index('mag_key',verify_integrity=True)
def save(df,name):df.to_csv(out/(name+'.tsv'),sep='\t',index=False)
def tips(p,pat=r'M[0-9]+'):
    tree=(H/p).read_text().strip()
    assert tree.endswith(';') and tree.count('(')==tree.count(')')
    vals=re.findall(r'[(,]('+pat+r')(?=:)',tree)
    assert len(vals)==len(set(vals)) and len(vals)==tree.count(',')+1,(p,len(vals),tree.count(','))
    return set(vals)
g=indexed(H/'genomes.tsv.gz').join(indexed(H/'S4_genomes.tsv.gz'))
c=indexed(root/'input/catalogue_records.tsv.gz')
assert set(g.index)==set(c.index) and len(g)==216744
g=g.join(c[['GTDB_subset','habitat4']])
gt=g.GTDB_subset
assert gt.equals(g.collection.eq('GTDB')) and gt.sum()==97808
direct=set();hq=set();ct=set()
mapping=indexed(H/'v4_mapping.tsv.gz')
s9=read(H/'S9_signal.tsv')
for k in ['bac120','ar53']:
    official=tips(k+'_r226.tree',r'[A-Z]{2}_GC[AF]_[0-9]+[.][0-9]+')
    z=g[(g.marker==k)&gt]
    assert set(z.representative)<=official
    assert set(z[z.exact_tip.eq(True)].index)==set(z[z.gtdb_accession.isin(official)].index)
    ph=re.findall(r'[(,]([^(),:;]+)(?=[,)])',(H/(k+'_phyla.nwk')).read_text())
    assert set(ph)==set(z.phylum)
    for typ in ['direct','quality90']:
        leaves=tips(f'{k}_{typ}.nwk')
        t=indexed(H/f'{k}_{typ}_tips.tsv.gz')
        exp=z[z.exact_tip.eq(True)&z.gtdb_accession.ne('GB___CA_ACCESSION_010__')]
        if typ=='quality90':exp=exp[exp.quality_90_5]
        assert leaves==set(t.index)==set(exp.index)
        for row in s9[(s9.marker==k)&(s9.subset==typ)].itertuples():
            assert len(leaves)==row.tips and (t[row.trait]>0).sum()==row.carriers
        (direct if typ=='direct' else hq).update(leaves)
        print(k,typ,len(leaves),'carriers',int(t['any'].sum()))
    h=tips('v4_'+k+'.nwk')
    assert h==set(mapping.index[mapping.marker.eq(k)])
    ct.update(h)
    print(k,'reference',len(official),'mapped',len(z),'species',z.representative.nunique(),'phyla',len(ph),'context',len(h))
assert len(gt[gt])==97808 and len(direct)==71727 and len(hq)==38774 and hq<=direct
g['direct']=g.index.isin(direct);g['on_context_tree']=g.index.isin(ct)
l=read(H/'S6_loci.tsv.gz').set_index('query_id',verify_integrity=True)
v=read(H/'v4_loci.tsv.gz').set_index('query_id',verify_integrity=True).loc[l.index]
for col in ['mag_key','CA_class','aa_sha256','CA_subgroup']:assert v[col].equals(l[col])
assert len(l)==110679 and l.CA_subgroup.nunique()==3080 and l.aa_sha256.nunique()==82237
assert set(l.mag_key)==set(g.index[g.carrier])
for k in ['main70','main90']:
    g[k]=g.index.isin(v.mag_key[v[k]])
assert set(g.index[g.main70|g.main90])==ct
assert set(g.index[g.main70])==set(v.mag_key[v.paired70])
assert v.main70.sum()==21528
CS=tips('CsoSCA_hosts.nwk')
table=read(H/'TableS23_CsoSCA_loci.tsv')
assert CS<=ct and len(CS)==375
print('S23',[(k,len(table[table[k]]),table[table[k]].mag_key.nunique(),len(CS-set(table.mag_key[table[k]]))) for k in ['main70','main90']])
g['cso_tree']=g.index.isin(CS)
pairs=read(H/'S10_pairs.tsv')
pairsum=read(H/'S10_correlations.tsv')
assert set(pairs.mag_key)<=direct
for r in pairsum.itertuples():
    z=pairs.loc[pairs.tree==r.tree]
    assert len(z)==z.mag_key.nunique()==z.leaf.nunique()==r.n
print('S10',len(pairs),pairs.mag_key.nunique(),len(pairsum),pairs.groupby('tree').size().to_dict())
src=indexed(H/'Fig2c_carriers_and_rings.tsv.gz')
assert set(src.index)==set(g.index[gt&g.carrier])
cells=read(H/'Fig2c_all_4284_cells.tsv')
den=g[gt].groupby('phylum').size()
assert len(cells)==4284 and cells['match'].all()
for j in range(1,22):
    p=cells[cells.ring==j].set_index('phylum')
    pos=src[(src['mask'].astype(int)&(1<<(j-1)))!=0].groupby('phylum').size()
    assert np.array_equal(den.loc[p.index],p.denominator_MAGs)
    assert np.array_equal(pos.reindex(p.index,fill_value=0),p.positive_MAGs)
print('Fig2c cells',len(cells),'small phyla',(den<10).sum())
print('phyla with hits',g[gt&g.carrier].groupby('marker').phylum.nunique().to_dict())
print('S2 non-carriers',sum(gt&~g.carrier),'GT tips carried',g[gt&g.carrier].representative.nunique())
print('R226 additional links',sum(~gt&g.representative.notna()))
print('Table S10, CsoSCA & delta paired hosts (union)',pairs.loc[pairs.tree.isin(['CsoSCA','delta'])].mag_key.nunique())
def count(description,mask):
    z=g[mask]
    return dict(cohort=description,n=len(z),R226_study=z.GTDB_subset.sum(),non_study=(~z.GTDB_subset).sum(),
                extra_accession_matches=(~z.GTDB_subset&z.representative.notna()).sum(),no_R226_link=z.representative.isna().sum(),
                direct_S2=z.direct.sum(),S3_tips=z.on_context_tree.sum(),positive=z.carrier.sum(),negative=(~z.carrier).sum(),
                union_with_97808=97808+(~z.GTDB_subset).sum())
scopes={'Whole catalogue':g.index.notna(),'70/5 representatives':g.representative_main70_5,
       '90/5 representatives':g.representative_sensitivity90_5,'All carriers':g.carrier,
       '70/5 representative carriers':g.carrier&g.representative_main70_5,
       '90/5 representative carriers':g.carrier&g.representative_sensitivity90_5,
       'Anchor hosts main':g.main70,'Anchor hosts sensitivity':g.main90,
       'Matched union':g.on_context_tree,'CsoSCA 375':g.cso_tree,
       'S10 bacterial host pairs':g.index.isin(pairs.mag_key)}
res=pd.DataFrame(count(k,z) for k,z in scopes.items())
save(res,'cohorts');print(res.to_string(index=False))
L=l.join(g[['GTDB_subset','representative_main70_5','representative_sensitivity90_5','on_context_tree','representative']],on='mag_key')
rows=[]
for label,mask in [('all',L.index.notna()),('GTDB',L.GTDB_subset),('non_GTDB',~L.GTDB_subset),('70rep',L.representative_main70_5),('GTDB+70rep',L.GTDB_subset|L.representative_main70_5),('GTDB+context',L.GTDB_subset|L.on_context_tree),('matched70',v.main70),('matched90',v.main90)]:
    z=L.loc[mask]
    rows.append(dict(group=label,loci=len(z),carriers=z.mag_key.nunique(),PCs=z.CA_subgroup.nunique(),distinct_seq=z.aa_sha256.nunique(),assigned=z.assigned.sum()))
div=pd.DataFrame(rows);save(div,'protein_coverage');print(div.to_string(index=False))
s=[]
for k,z in g.groupby('habitat4'):
    a=z[z.carrier];b=z[z.GTDB_subset]
    s.append([k,len(z),len(b),len(a),sum(a.GTDB_subset),len(a)-sum(a.GTDB_subset),100*a.GTDB_subset.mean(),100*z.carrier.mean(),100*b.carrier.mean(),100*z.loc[~z.GTDB_subset,'carrier'].mean()])
hab=pd.DataFrame(s,columns=['group','full','gtdb','all_hits','gt_hits','hits_outside','GT_share_carriers_pct','full_pct','GT_pct','non_GT_pct'])
save(hab,'habitat');print(hab.round(2).to_string(index=False))
classes=['alpha','beta','gamma','HHQ','delta','zeta','theta_LCIB','iota_MICAH','iota_LCIP']
save(pd.DataFrame([count(k,g[k]>0) for k in classes]),'groups')
# Conditional task lists, all as record IDs. A verified existing match can be reused.
g['has_R226_link']=g.representative.notna()
g['work_priority']=np.select([gt,g.on_context_tree,g.carrier&g.representative_main70_5,g.carrier,g.representative_main70_5],['original','1_matched','2_rep_carrier','3_other_carrier','4_other_rep'],default='5_remaining')
g[['genome_id','habitat4','carrier','quality_90_5','representative_main70_5','GTDB_subset','has_R226_link','direct','main70','main90','on_context_tree','cso_tree','work_priority']].to_csv(out/'decision_list.tsv.gz',sep='\t',compression={'method':'gzip','mtime':0})
for label,mask in [('context',g.on_context_tree),('rep_carriers',g.representative_main70_5 & g.carrier),('all_carriers',g.carrier),('representatives',g.representative_main70_5),('whole_set',g.index.notna())]:
    (out/(label+'_no_R226.txt')).write_text(''.join(k+'\n' for k in g.index[mask & g.representative.isna()]))
print(pd.crosstab(g.work_priority,g.has_R226_link))
print('S3-domain vs R226 domain conflicts',sum(g.loc[mapping.index].marker.notna() & g.loc[mapping.index].marker.ne(mapping.marker)))
print('marker within 353',g.loc[pd.read_csv(root/'data/review_353.csv').mag_key][['GTDB_subset','has_R226_link','on_context_tree']].sum())
print('carrier selection',g.groupby('GTDB_subset').carrier.mean()*100)
print('N. direct host tree and context overlap',len(direct&ct),'net total tips',len(direct|ct))
print('details CsoSCA',len(CS&set(g.index[g.main70])),len(CS&set(g.index[g.main90])),len(CS&set(g.index[gt])))
print('matched loci in study',v[v.main70 & v.mag_key.isin(g.index[gt])].shape[0])
# Check every original completeness by N50 cell using its own absolute cut points.
anno=read(H/'annotations.tsv.gz').set_index('query_id',verify_integrity=True).loc[l.index]
for k in ['main70','main90','mag_key']:assert anno[k].equals(v[k])
anno=anno.join(c[['N50','completeness']],on='mag_key')
anno['binC']=pd.cut(anno.completeness,[-1,70,80,90,np.inf],right=False,labels=['<70','70–<80','80–<90','≥90'])
anno['binN']=pd.cut(anno.N50,[-1,10000,20000,50000,100000,np.inf],right=False,labels=['<10','10–<20','20–<50','50–<100','≥100'])
cross=read(H/'assembly_quality.tsv')
for r in cross.itertuples():
    mask=(anno.binC==r.completeness_percent)&(anno.binN==r.N50_kb)
    if r.scope=='CsoSCA':mask&=l.tree.eq('CsoSCA')
    assert (mask.sum(),anno.loc[mask,'mag_key'].nunique(),anno.loc[mask,'full_window'].sum())==(r.loci,r.MAGs,r.full),r
print('All S13 assembly input cells verified',len(cross))
# Obtain the exact MAG and locus denominators for missing annotations.
for name,sel in [('main70',anno.main70),('main90',anno.main90),('both sets',anno.main70|anno.main90)]:
    z=anno[sel]
    print(name,len(z),z.mag_key.nunique(),'missing phylum, genus, study (MAGs & loci)')
    for col in ['phylum','genus','study_id']:
        miss=z[col].isna()|z[col].isin(['Unassigned','unknown','p__','g__'])
        ids=set(z.loc[miss,'mag_key'])
        print(col,len(ids),miss.sum(),'without R226 link',len(ids-set(g.index[g.has_R226_link])))
        if name=='both sets' and col in ['phylum','genus']:
            (out/('context_missing_'+col+'.txt')).write_text(''.join(t+'\n' for t in sorted(ids)))
ct90=set(table.loc[table.main90,'mag_key'])
for name,ids in [('CsoSCA_main',CS),('CsoSCA_both',CS|ct90)]:
    s=table.loc[table.mag_key.isin(ids)&(table.main70|table.main90)].drop_duplicates('mag_key')
    print(name,count(name,g.index.isin(ids)),'unassigned',(s.phylum=='Unassigned').sum())
    print('CsoSCA GTDB original and outside. denominator,positive,missing phylum')
    for chosen in [gt,~gt]:
        hits=table[table.main70 & table.mag_key.isin(g.index[chosen])]
        print(len(hits),hits.resolved_pair.sum(),hits.phylum.eq('Unassigned').sum())
    u=g.loc[sorted(ids)].join(s.set_index('mag_key')[['phylum','genus','study_id']],rsuffix='_s3')
    save(u.reset_index()[['mag_key','GTDB_subset','has_R226_link','phylum_s3','genus_s3','main70','main90','cso_tree']],name)
    for tag,flags in [('unassigned',u.phylum_s3.eq('Unassigned')),('no_R226',~u.has_R226_link)]:
        (out/(name+'_'+tag+'.txt')).write_text(''.join(t+'\n' for t in u.index[flags]))
ids=pd.read_csv(root/'data/review_353.csv').set_index('mag_key')
pdq=ids.join(mapping[['marker','columns','non_gap']]).join(g[['GTDB_subset','has_R226_link']])
save(pdq[pdq.marker.notna()].reset_index(),'RNA_existing_marker_check')
print('RNA inconsistent genes and tree, joint',pdq.marker.notna().sum(),pdq.loc[pdq.marker.notna(),'joint_disagrees'].sum())
# Retain full phenotype denominators for unbiased comparisons of the two subsets.
pall=[]
for name,z in [('catalogue',g),('70rep',g[g.representative_main70_5])]:
    for kind,mask in [('all',z.index.notna()),('GTDB',z.GTDB_subset),('outside',~z.GTDB_subset)]:
        w=z.loc[mask]
        pall.append(dict(set=name,subset=kind,n=len(w),carriers=w.carrier.sum(),negative=(~w.carrier).sum(),rate_pct=w.carrier.mean()*100))
save(pd.DataFrame(pall),'strata')
print(pd.DataFrame(pall).round(2).to_string(index=False))
print('S2 plus both S3 strata, ID union',len(set(g.index[gt])|ct))
# Conditional sensitivity of the two largest CsoSCA phyla to missing labels.
s=table[table.main70].set_index('mag_key',verify_integrity=True).join(g[['GTDB_subset']])
def compare(ph,p):
    assert p.resolved_pair.isin([0,1]).all()
    n=len(p); hits=int(p.resolved_pair.sum())
    return dict(phylum=ph, n=n, hits=hits, rate_pct=100*hits/n)
checks=[]
for label,part in [('main',s),('GTDB',s[s.GTDB_subset]),('outside',s[~s.GTDB_subset])]:
    for ph,p in part.groupby('phylum'):
        checks.append(dict(scope=label,**compare(ph,p)))
save(pd.DataFrame(checks),'CsoSCA_split')
p=s[s.phylum.eq('Pseudomonadota')].resolved_pair
b=s[s.phylum.eq('Cyanobacteriota')].resolved_pair
u=s[s.phylum.eq('Unassigned')].resolved_pair
assert (p.sum(),len(p),b.sum(),len(b),u.sum(),len(u))==(210,249,29,92,12,22)
# Enumerate all allocations of the missing positive and negative labels, allowing other phyla.
rows=[]
for pa in range(13):
    for na in range(11):
        for pb in range(13-pa):
            for nb in range(11-na):
                ra=100*(210+pa)/(249+pa+na)
                rb=100*(29+pb)/(92+pb+nb)
                rows.append((pa,na,pb,nb,ra,rb,ra-rb))
frame=pd.DataFrame(rows,columns=['positive_to_Pseudo','negative_to_Pseudo','positive_to_Cyano','negative_to_Cyano','pct_Pseudo','pct_Cyano','gap_pp'])
assert len(frame)==6006 and frame.gap_pp.min()>41.65
save(frame.sort_values('gap_pp'),'CsoSCA_label_sensitivity')
print('Minimum gap in 6006 allocations',frame.loc[frame.gap_pp.idxmin()].to_dict())
print('GTDB exact tips, CA-positive exact tips and shared host MAGs',g.loc[gt].exact_tip.sum(), g.loc[gt&g.carrier].exact_tip.sum(),len(set(g.index[g.main70])&set(g.index[g.main90])))
assert CS==set(table.loc[table.main70,'mag_key'])
outside=g[~gt & g.has_R226_link]
assert len(outside)==91
save(outside.reset_index()[['mag_key','genome_id','gtdb_accession','representative','link','exact_tip','on_context_tree','representative_main70_5','main70','main90','carrier']],'extra_links_to_verify')
print('Extra links to verify by type',outside.link.value_counts().to_dict())
