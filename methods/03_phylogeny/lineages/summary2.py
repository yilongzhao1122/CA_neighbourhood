"""Counts with separate genome, locus, domain and sequence-cluster denominators."""
from core import *
x,_=load(); a=rd('S6_loci')
o=rd('S6_occurr').merge(a[['query_id','CA_class','mag_key','assigned','domains']],validate='m:1')
x['classical']=x[groups[:3]].sum(axis=1);x['combined']=x[groups].sum(axis=1)
y=x[x.collection=='GTDB']; keys=groups+['classical','combined','PF00484','CsoSCA']
def choose(t,k):
 if k=='combined':return t
 if k=='classical':return t[t.CA_class.isin(groups[:3])]
 if k in ['PF00484','CsoSCA']:return t[t.tree.eq('beta' if k=='PF00484' else k)]
 return t[t.CA_class.eq(k)]
def summarise(part,subset,level,taxon):
 v=part[keys];w=v.where(v>0)
 z=pd.DataFrame(dict(screened=len(v),loci=v.sum(),carriers=v.gt(0).sum(),pct=v.gt(0).mean()*100,multiple=v.gt(1).sum(),mean_all=v.mean(),sd_all=v.std(),median_all=v.median(),mean_carrier=w.mean(),sd_carrier=w.std(),median_carrier=w.median(),max_copies=v.max()))
 z['subset']=subset;z['rank']=level;z['taxon']=taxon
 return z.rename_axis('group').reset_index()
stats=[summarise(x,'all','MAGdb','all')]
for sub,part in [('GTDB',y),('quality90',y[y.quality_90_5]),('representatives',y[y.exact_tip==True])]:
 for col in ['domain','phylum']:
  for nm,g in part.groupby(col):stats.append(summarise(g,sub,col,nm))
s=pd.concat(stats,ignore_index=True);save(s,'S14_copies.tsv')
tot=s[s.subset=='all'].copy().set_index('group'); extreme=[]
for k in keys:
 l=choose(a,k);d=choose(o,k)
 for c,v in dict(proteins=l.aa_sha256.nunique(),domains=d.domain_sha.nunique(),PCs=l.CA_subgroup.nunique(),bacterial_phyla=l[l.marker=='bac120'].phylum.nunique(),archaeal_phyla=l[l.marker=='ar53'].phylum.nunique(),assigned=l.assigned.sum()).items():tot.loc[k,c]=v
 for m,p in x[x[k]==x[k].max()].iterrows():
  extreme.append([k,m,p.genome_id,p.collection,p.domain,p.phylum,p.species,p[k],p.completeness,p.contamination])
save(pd.DataFrame(extreme,columns='group mag_key assembly source domain phylum species copies completeness contamination'.split()),'S14_maxima.tsv')
for c in tot.columns[-6:]:tot[c]=tot[c].astype(int)
save(tot.reset_index(),'Table1.tsv')
print(tot[['loci','carriers','mean_carrier','sd_carrier','max_copies','domains','PCs','bacterial_phyla','archaeal_phyla']].round(3).to_string())
print(s[s.taxon.isin(['Patescibacteriota','Asgardarchaeota','Thermoplasmatota']) & s.group.isin(['classical','combined','iota_MICAH']) & (s.subset!='representatives')][['taxon','subset','group','screened','carriers','pct']].round(3).to_string(index=False))
print('no detection large',s[(s.group=='combined') & (s.carriers==0)&(s['rank']=='phylum')&(s.subset=='GTDB')].nlargest(6,'screened')[['taxon','screened']].values)
print('max',x[x.combined==x.combined.max()][['genome_id','collection','phylum','completeness','contamination']+groups].head(3))
print('PC',a.CA_subgroup.nunique(),a.CA_subgroup.isna().sum(),o.domain_sha.nunique(),y[['domain','phylum','class_name','order_name','family','genus','species']].isna().sum().to_dict())
# Host conservation for PC on directly matched representatives, excluding singleton and unknown descendant ranks
ranks=['domain','phylum','class_name','order_name','family','genus','species']
detail=[];cons=[]
for sub,frame in [('all_GTDB',y),('direct',y[y.exact_tip==True])]:
 h=a.drop_duplicates(['mag_key','CA_subgroup']).merge(frame[ranks+['representative']],left_on='mag_key',right_index=True,suffixes=('_original',''),validate='m:1')
 for c in ranks:h[c]=h[c].replace(['','unclassified','unknown'],np.nan)
 g=h.groupby(['CA_class','CA_subgroup']);r=g[ranks].nunique()
 r['MAGs']=g.size();r['GTDB_species_tips']=g.representative.nunique();r['subset']=sub
 ok=pd.Series(True,index=r.index);r['last_shared_rank']='none';r['resolved_to']='none'
 for c in ranks:
  ok &= g[c].count()==r.MAGs
  r.loc[ok,'resolved_to']=c
  r.loc[ok&(r[c]==1), 'last_shared_rank']=c
  for nm in groups+['combined']:
   q=ok & (r.MAGs>=2) & ((r.index.get_level_values(0)==nm) if nm!='combined' else True)
   cons.append([sub,nm,c,q.sum(),(r.loc[q,c]==1).sum(),(r.loc[q,c]>1).sum(),((r.loc[q,c]==1).mean()*100 if q.sum() else np.nan)])
 detail.append(r.reset_index())
cs=pd.DataFrame(cons,columns='subset group rank eligible_PCs one_taxon_PCs multiple_taxa_PCs single_taxon_percent'.split())
save(cs,'S15_conservation.tsv');save(pd.concat(detail),'S15_PC_hosts.tsv.gz')
print(cs[(cs.subset=='direct')&(cs.group=='combined')].round(2).to_string(index=False))
# sensitivity to SMAG name collisions
sm=x[x.collection=='SMAG'].join(rd('screen_minimal').set_index('mag_key')[['N50','contigs']]).copy()
sm['name']=sm.genome_id.str.split('__').str[1]
h=a[a.mag_key.isin(sm.index)].copy()
for fields,name in [(['aa_sha256'],'protein_set'),(['CA_class','aa_sha256','contig','cds_from','cds_to','strand'],'locus_set')]:
 sm[name]=h[fields].astype(str).agg('|'.join,axis=1).groupby(h.mag_key).apply(lambda q:';'.join(sorted(q))).reindex(sm.index,fill_value='')
du=sm[sm.name.duplicated(keep=False)]
check=du.groupby('name')[groups+['completeness','contamination','N50','contigs','protein_set','locus_set']].nunique(dropna=False)
print('SMAG',len(sm),len(du),du.carrier.sum(),check.max().to_dict(),(check>1).sum().to_dict())
save(check.reset_index(),'S13_SMAG_checks.tsv')
one=x.drop(sm[sm.name.duplicated()].index)
print('once',len(one),one.carrier.sum(),one.combined.sum(),one[groups].gt(0).sum().to_dict(),a[a.mag_key.isin(one.index)].CA_subgroup.nunique())
save(pd.concat([summarise(one,'one_per_name','MAGdb','all'),summarise(x,'original','MAGdb','all')]),'S13_SMAG_sensitivity.tsv')
