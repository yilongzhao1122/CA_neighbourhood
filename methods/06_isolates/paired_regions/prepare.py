"""Rebuild figure data from the frozen project exports; offline after the deposited FASTA is present."""
import os,hashlib
from pathlib import Path
import numpy as np,pandas as pd
from Bio import SeqIO,Align
from Bio.Align import substitution_matrices
root=Path(__file__).resolve().parent
os.chdir(root)
def read(name):
 return pd.read_table('input/'+name+'.tsv',keep_default_na=False)
def save(d,name):
 d.to_csv('source_data/'+name+'.tsv',sep='\t',index=False)
order=['CsoS2','AceK','CynS','SbtA','NarI']
names=['α-Carboxysome','IVD-like / AceK-like','Cyanase-like','SbtA-like / PII-like','Nitrate reduction']
states=['local','same_replicon_distal','other_replicon_only','undetected']
if __name__=='__main__':
 Path('source_data').mkdir(exist_ok=True)
 a=read('fixed_arrangements').iloc[[0,1,3,2,4,5,6]].copy()
 assert a.iloc[:,1:].sum().tolist()==[27999,9076,7882,1567]
 a['percent_enriched']=a.BY_significant/a.informative_tests*100
 save(a,'5a')
 c=read('region_census')
 assert len(c)==1129 and c.accession.nunique()==941
 c['nearest']=pd.to_numeric(c.nearest,errors='coerce')
 c['pf_nearest']=pd.to_numeric(c.pf_nearest,errors='coerce')
 assert (c.nearest.le(10)==c.local).all()
 counts=[];curves=[]
 for k,label in zip(order,names):
  d=c[c.marker==k];n=len(d)
  counts.append([k,label,n]+[int(d.state.eq(g).sum()) for g in states]+[100*d.local.mean(),100*d.groupby('genus').local.mean().mean()])
  x=(d.nearest.dropna().astype(int)-1).value_counts().sort_index()
  for gap,num in x.items():
   curves.append([k,label,gap,gap+1,num,int(x.loc[:gap].sum()),n,len(d.nearest.dropna()),100*x.loc[:gap].sum()/n])
 b=pd.DataFrame(counts,columns=['marker','region','n']+states+['percent','genus_mean'])
 assert b.local.tolist()==[35,41,214,33,32] and round(b.genus_mean.iloc[2],1)==11.
 save(b,'5b')
 df=pd.DataFrame(curves,columns=['marker','region','gap','rank_distance','count','cumulative','all_regions','same_replicon','percentage'])
 assert b.local.sum()==355 and df.query('gap<=1')['count'].sum()==344
 assert list(b.local+b.same_replicon_distal)==[40,56,685,117,140]
 save(df,'S12a')
 y=c[c.marker=='CynS'].copy()
 assert y.genus.nunique()==158 and y.pf_local.sum()==213
 assert y.query('local and not pf_local').strain.item()=='sp2'
 assert y.query('not local and state!="undetected"').shape[0]==483
 genera=y.groupby('genus').agg(n=('window','size'),genomes=('accession','nunique'),any_local=('local','sum'),PF00484_local=('pf_local','sum')).reset_index().sort_values(['n','genus'],ascending=[False,True])
 for v in states:
  for kind,column in [('any','state'),('PF00484','pf_state')]:
   genera[kind+'_'+v]=genera.genus.map(y[column].eq(v).groupby(y.genus).sum())
 genera['any_local_pct']=100*genera.any_local/genera.n
 genera['PF00484_local_pct']=100*genera.PF00484_local/genera.n
 save(genera,'Table8_genera')
 large=genera.query('n>=10').genus.tolist()
 assert len(large)==10
 y['group']=y.genus.where(y.genus.isin(large),'Other 148 genera')
 y['gap']=y.pf_nearest-1
 sums=pd.crosstab(y.group,y.pf_state).reindex(index=large+['Other 148 genera'],columns=states)
 sums['n']=sums.sum(axis=1)
 assert sums.iloc[-1].local==34 and sums.iloc[-1].n==269
 save(sums.reset_index(),'5c')
 save(y[['window','seq','strain','accession','genus','group','pf_nearest','gap','pf_state','state','pf_local','local']],'5c_loci')
 pm=read('pair_summary').query('unit=="seq" and subset=="all"').copy()
 assert len(pm)==10 and (pm.iloc[:,7:].sum(axis=1)==pm.n).all()
 save(pm,'Table9_chromosomes')
 t=read('5d_chromosomes')
 sel=c[c.seq.isin(t.chromosome)&c.marker.isin(['CsoS2','CynS'])].sort_values('position')
 assert sel.groupby('marker').size().tolist()==[19,20] and sel.groupby('marker').local.sum().tolist()==[19,1]
 win=read('window_genes')
 w=win[win.window.isin(sel.window)&win.rel.between(-2,4)].merge(sel[['window','marker','species','strain','seq','local_offsets','local']],on='window')
 assert len(w)==39*7
 def category(g):
  if g.rel==0:return g.marker
  if g.local and f'{g.rel:+d}'==g.local_offsets:return 'CsoSCA' if g.marker=='CsoS2' else 'Alpha'
  if 'K01601' in g.tags:return 'CbbL'
  if 'PF00101' in g.tags:return 'CbbS'
  if 'PF03319' in g.tags:return 'BMCP'
  if 'CynR' in g['product']:return 'CynR'
  return 'Other'
 w['kind']=w.apply(category,axis=1)
 assert (w.kind=='CsoSCA').sum()==19 and not w.query('kind=="Alpha"').same_strand.item()
 save(w,'5d')
 f=read('6_features');links=read('6_links')
 seqs={x.id:str(x.seq) for x in SeqIO.parse('input/proteins.faa','fasta')}
 assert len(seqs)==102
 for s,aa in seqs.items():
  assert set(f.loc[f.protein_id.eq(s),'aa_sha256'])=={hashlib.sha256(aa.encode()).hexdigest()}
 aligner=Align.PairwiseAligner(mode='global',substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-11,extend_gap_score=-1)
 pairs=[]
 lookup={(s.strain,s.upper_rel,s.lower_rel):s for s in links.itertuples()}
 for strain,g in f.groupby('strain'):
  one=g[(g.row_in_pair==1)&(g.pseudo==0)].sort_values('rel')
  two=g[(g.row_in_pair==2)&(g.pseudo==0)].sort_values('rel')
  for u in one.itertuples():
   for v in two.itertuples():
    x,y=seqs[u.protein_id],seqs[v.protein_id]
    al=aligner.align(x,y)[0];cnt=al.counts().identities
    prev=lookup.get((strain,u.rel,v.rel))
    if prev:assert (x==y)==prev.identical_translation
    pairs.append([u.accession,strain,u.window,v.window,u.rel,v.rel,u.protein_id,v.protein_id,u.kind,v.kind,x==y,prev is not None,len(x),len(y),cnt,al.length,100*cnt/al.length,al.score])
 links=pd.DataFrame(pairs,columns='accession strain upper_window lower_window upper_rel lower_rel upper_protein lower_protein upper_kind lower_kind identical_translation original_pair aa_upper aa_lower identical_residues alignment_columns identity_pct score'.split())
 assert links.original_pair.sum()==73
 # Determine the maximum-score order-preserving one-to-one set among comparisons meeting the 30% identity threshold.
 links['draw']=False
 for strain,g in links.groupby('strain'):
  memo={(0,0):(0.,())}
  left=sorted(g.upper_rel.unique());right=sorted(g.lower_rel.unique())
  idx={(s.upper_rel,s.lower_rel):s for s in g.itertuples()}
  for i in range(len(left)+1):
   for j in range(len(right)+1):
    if not i or not j:memo[i,j]=(0.,());continue
    r=idx[left[i-1],right[j-1]]
    opts=[memo[i-1,j],memo[i,j-1]]
    if r.identity_pct>=30:
     score,hit=memo[i-1,j-1]
     opts.append((score+r.score,hit+(r.Index,)))
    memo[i,j]=max(opts,key=lambda x:x[0])
  links.loc[list(memo[len(left),len(right)][1]),'draw']=True
 save(links,'5e_alignments')
 shown=links.query('draw')
 assert len(shown.query('upper_rel==-2 and lower_rel==-2'))==6
 print(shown.groupby('strain').identity_pct.agg(['size','min','max']))
 print('ribbons',links.draw.sum(),len(links))
 print(shown[~shown.original_pair][['strain','upper_kind','lower_kind','identity_pct']])
 print(b.to_string(index=False))
 print(sums.to_string())
 print('all source checks passed')
