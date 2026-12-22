"""Build publication tracks from the archived clinker output. No alignments are imputed."""
from pathlib import Path
import pandas as pd, numpy as np
import json,hashlib,itertools
root=Path(__file__).resolve().parents[1]
raw=root/'inputs'/'Reader';out=root/'source_data'
source=raw/'s5'/'regions'/'clinker'
physical=raw/'s6'/'four_hosts'
def read(folder,f):return pd.read_table(folder/(f+'.tsv'))
a=read(source,'features')
d=read(source,'details')
qa=read(source,'qa')
sm=read(source,'summary')
lt=read(physical,'loci')
p=read(physical,'positions')
e=read(physical,'pair_links')
nd=json.loads((physical/'native.json').read_text())
for fn in ['session.json','alignments.tsv']:
    assert hashlib.sha256((physical/fn).read_bytes()).hexdigest()==nd['sha'][fn]
assert nd['version']=='0.0.31' and float(nd['cmd'][nd['cmd'].index('-i')+1])==.3
assert (len(qa),len(a),len(sm),len(d))==(44,909,141,1486)
assert (len(lt),len(p),len(e))==(4,84,105)
# Recover all four native clinker tracks, compare every edge and orientation to the original CDS.
j=json.loads((physical/'session.json').read_text())
for block in j['loci'].values():
    seg=p[p.anchor==block['name']].set_index('query_id')
    assert len(seg)==len(block['genes'])==21
    for k in block['genes']:
        z=j['genes'][k];r=seg.loc[z['label']]
        assert (z['start'],z['end'],z['strand'])==(r.cds_from-seg.cds_from.min(),r.cds_to-seg.cds_from.min()+1,1 if r.strand=='+' else -1)
alignment={}
for ln in (physical/'alignments.tsv').read_text().splitlines():
    if ' vs ' in ln:q,t=ln.split(' vs ')
    elif '\t' in ln and not ln.startswith('Query'):
        a1,b1,i1,s1=ln.split('\t')
        alignment[q,t,a1,b1]=float(i1)
assert len(alignment)==len(e) and all(alignment[r.a,r.b,r.x,r.y]==r.identity for r in e.itertuples())
for pid in [__CA_PATTERN_005__,__CA_PATTERN_006__]:
    cfg=next(l for l in (raw/'logs'/'clinker_20261215T175727Z.log').read_text().splitlines() if ' '+str(pid)+' [' in l)
    assert "'-i', '0.3'" in cfg
    assert len(a.query("pid==@pid"))==147
    for r in sm.query("pid==@pid").itertuples():
        assert len(d[(d.a==r.a)&(d.b==r.b)&(d.pid==pid)])==r.links
l=pd.read_table(raw/'s6'/'guide'/'all_loci.tsv.gz').set_index('query_id')
hits=read(raw/'s6'/'guide','key_occurrences')
lookup=read(out,'TableS23_CsoSCA_loci').set_index('query_id')
cases={
'carboxysome':('__CA_LOCUS_007__ __CA_LOCUS_008__ __CA_LOCUS_009__ __CA_LOCUS_010__ __CA_LOCUS_011__ __CA_LOCUS_012__ __CA_LOCUS_013__',__CA_PATTERN_005__),
'metabolism':('__CA_LOCUS_014__ __CA_LOCUS_015__ __CA_LOCUS_016__ __CA_LOCUS_017__ __CA_LOCUS_018__ __CA_LOCUS_019__',__CA_PATTERN_006__),
'transport':('__CA_LOCUS_002__ __CA_LOCUS_003__ __CA_LOCUS_005__ __CA_LOCUS_004__',__CA_PATTERN_001__)}
tracks=[];cds=[];links=[]
for case,(qs,pid) in cases.items():
    ids=qs.split()
    assert all(l.loc[q].main70 and l.loc[q].full_window for q in ids)
    if case!='transport':
        assert set(ids)=={q for q in a[a.pid==pid].window_center if l.loc[q].main70}
    else:assert set(ids)==set(lt.query_id)
    for idx,q in enumerate(ids):
        r=l.loc[q]
        host=r.genus.replace('g__','')
        match=q in set(hits[hits.pid==pid].query_id)
        if case=='transport':
            v=p[p.anchor==q].copy()
            c=v[v.is_center].iloc[0]
            assert c.query_id==q and c.contig==r.contig
            assert c.cds_from==r.cds_from and c.cds_to==r.cds_to
            assert c.aa_sha256==r.aa_sha256 and r.study_id=='__CA_ACCESSION_011__'
            mid=(c.cds_from+c.cds_to)/2
            # Physical coordinates are bp boundaries relative to the CA coding sequence midpoint.
            for u in v.sort_values('rel').itertuples():
                assert u.forward==(u.strand==c.strand)
                ss=(u.cds_from-.5-mid,u.cds_to+.5-mid)
                if c.strand=='-':ss=(-ss[1],-ss[0])
                assert ss[1]-ss[0]==u.cds_to-u.cds_from+1
                kind={-1:'other'}.get(u.rel,'other')
                if u.rel==0:kind='alpha' if r.CA_class=='alpha' else 'iota'
                elif u.accepted_ko in ['K02037','K02038','K02036']:kind=u.accepted_ko
                cds.append([case,idx+1,q,u.query_id,u.rel,int(u.forward),u.fid,u.aa_sha256,kind,*ss,u.cds_from,u.cds_to,u.strand,u.accepted_ko])
            tagged=[int(v.loc[v.accepted_ko==ko,'rel'].item())for ko in ['K02037','K02038','K02036']]
            assert match==(tagged==[-9,-8,-7])
            assert (r.CA_class=='alpha')==(idx==0)
            label='α-CA' if idx==0 else 'ι-like (PF27546)'
        else:
            v=a[(a.window_center==q)&(a.pid==pid)].sort_values('rel')
            assert v.query_id.nunique()==21 and list(v.rel)==list(range(-10,11))
            assert v.loc[v.rel==0,'aa_sha256'].item()==r.aa_sha256
            assert match==(v.member.sum()==2)
            if case=='carboxysome':
                assert r.tree=='CsoSCA' and bool(lookup.loc[q].resolved_pair)==match
                code={__CA_PATTERN_010__:'rbcL',__CA_FAMILY_004__:'shell'}
            else:
                assert r.tree=='beta'
                code={__CA_FAMILY_005__:'dehydrogenase',__CA_FAMILY_006__:'AceK'}
            for u in v.itertuples():
                kind='CsoSCA' if case=='carboxysome' else 'beta'
                if u.rel!=0:kind=code.get(u.fid,'other')
                cds.append([case,idx+1,q,u.query_id,u.rel,int(u.same_direction),u.fid,u.aa_sha256,kind,None,None,None,None,None,None])
            tagged=list(v.loc[v.fid==__CA_FAMILY_004__,'rel']) if case=='carboxysome' else list(v[v.fid.isin(code)].rel)
            label=host
        tracks.append([case,idx+1,q,r.mag_key,host,r.phylum.replace('p__',''),r.contig,r.study_id,r.strand,r.CA_class,label,match,','.join('%+d'%int(k) for k in tagged)])
    vd=e.rename(columns={'x':'g','y':'h','p':'rel1','q':'rel2'}) if case=='transport' else d[d.pid==pid]
    vd=vd[vd.a.isin(ids)&vd.b.isin(ids)]
    assert len(vd.groupby(['a','b']))==len(ids)*(len(ids)-1)//2
    for r in vd.itertuples():
        i=ids.index(r.a);k=ids.index(r.b)
        if i<k:targ=[i+1,k+1,r.a,r.b,r.g,r.h,r.rel1,r.rel2]
        else:targ=[k+1,i+1,r.b,r.a,r.h,r.g,r.rel2,r.rel1]
        links.append([case,*targ,r.identity,r.similarity])
T=pd.DataFrame(tracks,columns='panel row_no anchor MAG genus phylum contig study anchor_strand group label exact_match marked_offsets'.split())
F=pd.DataFrame(cds,columns='panel row_no anchor gene offset same_direction family aa_sha256 colour_group left_bp right_bp cds_start cds_end strand KO'.split())
for key in ['family','cds_start','cds_end']:F[key]=F[key].astype('Int64')
P=pd.DataFrame(links,columns='panel row_1 row_2 anchor_1 anchor_2 gene_1 gene_2 offset_1 offset_2 identity similarity'.split())
P=P.sort_values(['panel','row_1','row_2','offset_1','offset_2']).reset_index(drop=True)
assert P.identity.between(.3,1).all()
assert not P.duplicated(['panel','gene_1','gene_2']).any()
rows=F.set_index(['panel','anchor','gene']).sort_index()
assert F.shape[0]==357 and len(T)==17
for r in P.itertuples():
    assert rows.loc[r.panel,r.anchor_1,r.gene_1].offset==r.offset_1
    assert rows.loc[r.panel,r.anchor_2,r.gene_2].offset==r.offset_2
P['adjacent']=P.row_2-P.row_1==1
# Every printed ribbon is in the archived clinker output. Retain ties in both directions.
keys=['panel','row_1','row_2']
P['mutual_top']=(P.identity==P.groupby(keys+['gene_1']).identity.transform('max'))&(P.identity==P.groupby(keys+['gene_2']).identity.transform('max'))
P['print']=P.adjacent & (P.mutual_top | (P.panel=='transport')) & ((P.panel=='transport')|(P.offset_1.abs().le(6)&P.offset_2.abs().le(6)))
for df,file in [(T,'clinker_examples'),(F,'clinker_ORFs'),(P,'clinker_links')]:
    df.to_csv(out/(file+'.tsv'),index=False,sep='\t',na_rep='NA')
print(T[['panel','label','exact_match','marked_offsets']].to_string(index=False))
print(P.groupby('panel')[['identity','adjacent','print']].agg({'identity':'size','adjacent':'sum','print':'sum'}))
print('Selected genes',len(F),'full linkage set',len(P),'shown',int(P['print'].sum()))

