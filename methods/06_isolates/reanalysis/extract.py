"""Optional extraction from the isolate review archive. Run with the source data directory as argument."""
from pathlib import Path
import re, json, sys
import pandas as pd
import duckdb
from collections import Counter
base=Path(__file__).resolve().parent
out=base/'data'
root=Path(sys.argv[1])
def read(p):return pd.read_table(root/p,low_memory=False)
def parq(p,where=''):
    return duckdb.sql("select * from read_parquet('"+str(root/(p+'.parquet')).replace("'","''")+"') "+where).df()
def save(df,stem):
    df.to_csv(out/(stem+'.tsv'),sep='\t',index=False)
def filter_tags(s):
    return ','.join(t for t in str(s or '').split(',') if re.fullmatch(r'(?:NF|PF|K|COG|cd)\d+',t))
manifest=read('assembly_coverage.tsv')[['aid','accession','annotation_type']]
rep=read('replicons.tsv').set_index('rid')
hh=parq('hubs','where mode=1').set_index('oid')
cc=read('centers.tsv')
cc=cc[cc.code!='DabA'].copy()
ca_class={'beta':'β-CA (PF00484)','alpha':'α-CA','CsoSCA':'CsoSCA','delta':'δ-like','gamma':'γ-CA','theta_family':'θ/LCIB-like','iota_MICAH':'ι-like (PF27546)','zeta':'ζ-like'}
cc['family']=cc.subtype.map(ca_class)
assert cc.family.notna().all() and cc.oid.is_unique
cc=cc.join(hh[['seq','lo','hi_lift','protein_id','locus']],on='oid')
cc['position']=cc.ord0+1
assert cc.seq.notna().all()
save(cc[['accession','seq','position','lo','hi_lift','strand','protein_id','locus','family','callable']].sort_values(['accession','seq','position']),'ca_coordinates')
# Marker selection uses only the marker annotations and orientation.
s=parq('systems')
selected={}; alt=[]
for r in s.itertuples():
    m=set(r.marks.split(','))
    if not m.intersection({'CsoS2','PF02560','PF05982','K00374','PF06315','RbcL'}):continue
    tags={i:(o,d,typ,set(t)) for i,o,d,typ,t in json.loads(r.local_tags)}
    def same(i,mark):
        return i in tags and tags[i][1] and mark in tags[i][3]
    def anyhit(mark):
        return any(mark in v[3] for v in tags.values())
    if 'RbcL' in m and anyhit('Shell'):
        alt.append({'aid':r.aid,'callable':r.callable,'ambiguous':any(v[2]=='uncertain' for v in tags.values()),
                    'CsoS2_marker':anyhit('CsoS2'),'candidate_ids':[v[0] for v in tags.values()]})
    tests={'CsoS2':'CsoS2' in m and anyhit('RbcL') and anyhit('Shell'),
           'CynS':'PF02560' in m,
           'SbtA':'PF05982' in m and same(1,'PF00543'),
           'AceK':{'PF06315','K00906'}<=m and any(same(i,'K00253') for i in tags),
           'NarI':'K00374' in m and all(same(i-5,t) for i,t in enumerate(['K02575','K02575','K00370','K00371','K00373','K00374']))}
    if any(tests.values()):
        assert sum(tests.values())==1 and r.callable
        selected[r.oid]=next(k for k,v in tests.items() if v)
ac=cc.set_index('oid').family.to_dict()
alt=pd.DataFrame(alt).merge(manifest,on='aid')
alt['families']=alt.candidate_ids.map(lambda ids:'|'.join(ac[i] for i in ids if i in ac))
save(alt.drop(columns=['aid','candidate_ids']).sort_values(['accession','families']),'rubisco_shell_check')
m=hh.loc[list(selected)].copy()
m['marker']=m.index.map(selected)
m['position']=m.ord0+1
m['window']=m.seq+'#'+m.position.astype(str)
m['molecule']=m.rid.map(rep.molecule)
m['annotation']=m.aid.map(manifest.set_index('aid').annotation_type)
m['species']=m.named_species.str.capitalize()
m['genus']=m.genus.str.capitalize()
assert m.window.is_unique
save(m[['window','accession','seq','molecule','position','lo','hi_lift','strand','protein_id','locus','marker','organism','species','strain','genus','project','annotation','topology']].sort_values(['marker','accession','lo']),'markers')
w=parq('windows','where mode=1 and hub in ('+','.join(map(str,selected))+')')
w['window']=w.hub.map(m.window)
w['position']=w.ord0+1
w['tags']=w.tags.map(filter_tags)
w['uncertain']=w.central.isin(['unknown','uncertain'])
assert (w.oid.isin(cc.oid)==w.central.isin(['beta','alpha'])).all()
save(w[['window','rel','position','lo','hi_lift','lifted_lo','lifted_hi','strand','same_strand','gene','locus','protein_id','product','aa_sha256','tags','partial','pseudo','is_full','uncertain']].sort_values(['window','rel']),'window_genes')
print('Source assemblies, marker windows, features, candidate loci',len(manifest),len(m),len(w),len(cc))
# Additional data needed for the within-chromosome and cross-position comparisons.
# Store the public protein accessions and the matched intervals, not internal family numbers.
from itertools import combinations
clean=m.loc[~m.index.isin(w[w.uncertain].hub)]
joint=set(clean[clean.marker=='CsoS2'].accession)&set(clean[clean.marker=='CynS'].accession)
cs=clean[clean.marker=='CsoS2']
cs=cs[cs.accession.duplicated(keep=False)]
seqs=set(clean[(clean.accession.isin(joint))&clean.marker.isin(['CsoS2','CynS'])].seq)|set(cs.seq)
chrom=rep[rep.seq.isin(seqs)][['accession','seq','molecule','bp','topology']].sort_values('seq')
assert len(chrom)==23 and chrom.topology.eq('circular').all() and chrom.molecule.eq('Chromosome').all()
save(chrom,'chromosomes')
shared=[]
for a,g in cs.groupby('accession'):
    assert len(g)==2
    r1,r2=g.sort_values('lo').window
    u=w[(w.window==r1)&w.tier.isin(['exact','homolog'])&w.fid.notna()]
    v=w[(w.window==r2)&w.tier.isin(['exact','homolog'])&w.fid.notna()]
    for p in u.itertuples():
        for q in v[v.fid.eq(p.fid)].itertuples():
            shared.append([a,r1,p.rel,p.protein_id,p.tier,r2,q.rel,q.protein_id,q.tier])
save(pd.DataFrame(shared,columns='accession window_1 rel_1 protein_1 transfer_1 window_2 rel_2 protein_2 transfer_2'.split()).sort_values(['accession','rel_1','rel_2']),'same_MAG_family')
# Zero CA-centred occurrences and an informative comparison can coincide if controls carry the arrangement.
tests=parq('per_pattern',"where mult_group='main' and kind in (3,4)")
assert len(tests)==27999
tested=tests[tests.log_p.notna() & tests.ty_sites.eq(0)]
assert len(tested)==32 and tested.paired_ty.eq(0).all() and tested.paired_by0.gt(0).all()
assert tested.comparable_ty.eq(0).all() and tested.comparable_by0.gt(0).all()
save(tested[['paired_ty','paired_by0','comparable_ty','comparable_by0','log_p','isolate_by']].rename(columns={'paired_ty':'matched_anchor_hits','paired_by0':'matched_control_hits','comparable_ty':'eligible_anchor_hits','comparable_by0':'eligible_control_hits','isolate_by':'BY_q'}).sort_values('matched_control_hits'),'control_only_tests')
