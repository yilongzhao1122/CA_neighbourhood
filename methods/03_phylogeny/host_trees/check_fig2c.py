"""Audit every coloured sector against the user's Fig. 2c and locus/host assignments.
The PDF contains 204 x 21 vector sectors. Their sequence follows linked_figures.py.
"""
from pathlib import Path
import re, json, hashlib, gzip, base64
import fitz
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parent
I=ROOT/'input'
D=ROOT/'tables'
def tab(f,cols=None):return pd.read_csv(I/f,sep='\t',usecols=cols,low_memory=False)
order=tab('phylum_order.tsv')
terms=tab('S7_groups.tsv')
values=tab('S5_phylum.tsv').query("subset=='all'").set_index(['phylum','group'])
matrix=tab('S8_phylum_by_group.tsv').set_index('phylum')
phy=order.phylum.to_list()
assert len(set(phy))==len(phy)==204
for marker in ('bac120','ar53'):
    order2=re.findall(r'(?<=[(,])([^(),:;]+)(?=[,)])',(I/(marker+'_phyla.nwk')).read_text())
    assert order2==order.loc[order.marker.eq(marker),'phylum'].tolist()
groups=['alpha','beta','gamma','HHQ','delta','zeta','theta_LCIB','iota_MICAH','iota_LCIP']
trees=['alpha_HHQ','beta','CsoSCA','gamma','delta','zeta','theta','iota_MICAH','iota_LCIP']
labels=['α-CA','β-CA','γ-CA','α-like HHQ','δ-like','ζ-like','θ/LCIB-like','ι-like (PF27546)','ι-like (LCIP63)','α / HHQ','β (PF00484), CAS2','β (CsoSCA)','γ','δ-like','ζ-like','θ/LCIB-like','ι-like (PF27546)','ι-like (LCIP63)','β, CcaA','γ, Cam','γ, CamH']
selected=terms.sort_values(['GTDB_genomes','column'],ascending=[False,True]).drop_duplicates('tree').set_index('tree').loc[trees].column.tolist()+[27,65,68]
branches=terms.set_index('column').loc[selected,'branch'].to_list()
print('Selected S8 columns',selected)
g=tab('genomes.tsv.gz',['mag_key','phylum','carrier','marker','representative','gtdb_accession']).set_index('mag_key')
s=tab('S4_genomes.tsv.gz').set_index('mag_key')
x=g.join(s).query("collection=='GTDB'")
y=tab('S6_loci.tsv.gz',['query_id','mag_key','CA_class','assigned','branch'])
y=y[y.mag_key.isin(x.index)].copy()
assert len(y)==54801 and y.mag_key.nunique()==40867 and x.carrier.sum()==40867
z=y[y.assigned].drop_duplicates(['mag_key','branch']).copy()
# Number of unique carriers per screening group and terminal group, not number of hits.
cn=x[groups].gt(0).groupby(x.phylum).sum()
sizes=x.groupby('phylum').size()
any_hit=x.groupby('phylum').carrier.sum()
assert (any_hit>0).sum()==121 and (any_hit==0).sum()==83
com=x[['marker','phylum']].copy()
com['species']=x.representative
com['carriers']=x.carrier.astype(int)
com['self_carriers']=(x.carrier & x.gtdb_accession.eq(x.representative)).astype(int)
phylum=com.groupby(['marker','phylum']).agg(screened=('species','size'),represented_species=('species','nunique'),carriers=('carriers','sum'),self_tip_carriers=('self_carriers','sum')).reset_index()
phylum['proxy_carriers']=phylum.carriers-phylum.self_tip_carriers
phylum['pc_all']=phylum.carriers/phylum.screened*100
phylum['order']=phylum.phylum.map({a:j+1 for j,a in enumerate(phy)})
phylum.sort_values('order',inplace=True)
phylum.to_csv(D/'Fig2c_phyla.tsv',sep='\t',index=False)
z['phylum']=z.mag_key.map(x.phylum)
allterms=z.groupby(['phylum','branch']).size().unstack(fill_value=0).reindex(index=phy,columns=terms.branch,fill_value=0)
assert len(terms)==154
assert np.array_equal(allterms.values,matrix.loc[phy,terms.column.astype(str)].values)
assert np.array_equal(sizes.loc[phy].values,matrix.loc[phy,'screened'].values)
pal=[['#f1f3f5','#c8e8dd','#86cfc1','#3aa9a1','#157979','#0b4658'],['#f1f3f5','#e2dcf1','#b6b4e3','#8983c5','#6756a4','#392368']]
pdf=fitz.open(I/'Fig2_original_page.pdf')
pg=pdf[0]
patches=[a for a in pg.get_drawings() if a['fill'] and a['rect'].y0>200 and a['rect'].y1<551 and a['rect'].x1<441]
assert len(patches)==204*21
rows=[];rx=[]
for pos,ph in enumerate(phy):
    n=int(sizes.loc[ph])
    assert n==values.loc[(ph,'any'),'screened']
    assert any_hit.loc[ph]==values.loc[(ph,'any'),'genomes']
    for j,label in enumerate(labels):
        if j<9:
            group=groups[j];idx=None
            count=int(cn.loc[ph,group]);v=values.loc[(ph,group)]
            assert count==v.genomes and n==v.screened and abs(count*100/n-v.percent)<1e-7
        else:
            group=branches[j-9]
            idx=int(selected[j-9])
            count=int(allterms.loc[ph,group])
            assert matrix.loc[ph,str(idx)]==count
        val=count/n*100
        expect=pal[int(j>=9)][np.digitize(val,[0,.1,1,10,50],right=True)]
        patch=patches[pos*21+j]
        color='#'+''.join(f'{round(255*c):02x}' for c in patch['fill'])
        box=patch['rect']
        px,py=(box.x0+box.x1)/2,(box.y0+box.y1)/2
        rows.append((pos+1,ph,j+1,label,group,idx if idx else '',n,count,val,expect,color,expect==color,px,py))
        rx.append([count,round(px,3),round(py,3),color])
cells=pd.DataFrame(rows,columns=['tree_order','phylum','ring','label_in_PDF','screening_or_branch','S8_column','denominator_MAGs','positive_MAGs','percent','expected_colour','PDF_colour','match','pdf_x','pdf_y'])
cells.to_csv(D/'Fig2c_all_4284_cells.tsv',sep='\t',index=False)
print('colour checks',cells.match.value_counts().to_dict())
if not cells.match.all():print(cells[~cells.match].head())
assert cells.match.all()
assert cells.positive_MAGs.gt(0).sum()==351
# Membership vector encodes the exact union for each of the 21 rings.
keys=x.index[x.carrier]
masks=np.zeros(len(keys),dtype='int64')
for j,k in enumerate(groups+branches):
    if j<9: positive=x.loc[keys,k].gt(0).values
    else:positive=keys.isin(z.loc[z.branch.eq(k),'mag_key'])
    masks+=np.int64(1<<j)*positive
    h=x.loc[keys[positive]].groupby('phylum').size().reindex(phy,fill_value=0)
    assert np.array_equal(h.values,cells.loc[cells.ring.eq(j+1),'positive_MAGs'].values)
pd.DataFrame({'mag_key':keys,'mask':masks,'phylum':x.loc[keys,'phylum']}).to_csv(D/'Fig2c_carriers_and_rings.tsv.gz',sep='\t',index=False,compression={'method':'gzip','mtime':0})
print('Phyla with carriers, total genomes, zero-hit phyla, small phyla (<10)',(any_hit>0).sum(),sizes.sum(),(any_hit==0).sum(),(sizes<10).sum())
print(cells.query("phylum=='Pseudomonadota' and ring in [2,11]").iloc[:,:12].to_string(index=False))
print('Positive cells',cells.positive_MAGs.gt(0).sum(),'unassigned to 12 displayed groups',sum(masks<512))
