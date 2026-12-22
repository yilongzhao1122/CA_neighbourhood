"""Recompute all nine-group PC statistics from pseudonymised record and locus tables."""
from pathlib import Path
import pandas as pd, numpy as np, json,shutil
from scipy.stats import hypergeom
B=Path(__file__).resolve().parents[1]
r=B/'refs'; t=B/'tables'
t.mkdir(exist_ok=True)
REPS=2000
def out(df,name):df.to_csv(t/(name+'.csv'),index=False,encoding='utf-8-sig')
def read(path,sep=','):return pd.read_csv(path,sep=sep,low_memory=False)
def info(key):return json.loads((r/(key+'.json')).read_text())
def expected_curve(N, counts, draws, minimum=1):
    # Sum over counts with the same carrier frequency only once.
    values, weights = np.unique(counts[counts>=minimum],return_counts=True)
    prob = hypergeom.sf(0,N,values[None,:],np.asarray(draws)[:,None])
    return (prob*weights).sum(axis=1)

def rarefaction(name,N,mat):
    grid=read(r/(name+'_depths.csv'),',')
    assert grid.N.eq(N).all() and grid.number_drawn.is_monotonic_increasing
    draws=grid.number_drawn.to_numpy()
    carriers=mat.sum(axis=1).values
    grid['expected_all']=expected_curve(N,carriers,draws)
    grid['expected_non_singletons']=expected_curve(N,carriers,draws,2)
    grid['difference']=grid.expected_all-grid.expected_non_singletons
    np.testing.assert_allclose(grid.difference,(carriers==1).sum()*draws/N,atol=1e-7)
    prefix='e' if name=='screened' else 'S2a'
    out(grid[['number_drawn','expected_all','expected_non_singletons']],prefix+'_curves')
    cp=grid.dropna().copy()
    cp.loc[cp.number_drawn==N,'checkpoint']='All'
    cp['difference_percent']=100*cp.difference/cp.expected_all
    out(cp,prefix+'_checkpoints')
    return cp

def intersections(mat,p=None):
    labels=mat.columns.tolist()
    bits=1<<np.arange(len(labels))
    codes=mat.gt(0).to_numpy()@bits
    rows=[]
    for code in range(1,2**len(labels)):
        mask=(code&bits)>0
        obs=int((codes==code).sum())
        if p is None and obs==0: continue
        row=dict(zip(labels,mask.astype(int)))
        row['clusters']=obs
        if p is not None:
            row['expected']=np.prod(np.where(mask,p,1-p),axis=1).sum()
        row['sources']=' + '.join(np.array(labels)[mask])
        rows.append(row)
    df=pd.DataFrame(rows)
    assert df.clusters.sum()==len(mat)
    if p is not None:
        np.testing.assert_allclose(df.expected.sum(),(1-np.prod(1-p,axis=1)).sum())
        np.testing.assert_allclose(df[labels].T@df.expected,p.sum(axis=0),atol=1e-7)
    return df

def ranked(df,metric):
    z=df.sort_values([metric,'sources'],ascending=[False,True],kind='stable').reset_index(drop=True)
    z['rank']=z.index+1
    z['shown']=z['rank']<=20
    return z

def simulate(pool,inc,depth,seed,npc):
    # The sampling unit is a genome. All of its PCs enter a draw together.
    size=len(pool)
    rows=pd.Index(pool.id).get_indexer(inc.id)
    cols=inc.pc.to_numpy()
    assert min(rows)>=0
    result=np.empty(REPS,int)
    if depth==size:
        result[:]=len(np.unique(cols))
        return result
    rng=np.random.default_rng(seed)
    complement=depth>size//2
    take=min(depth,size-depth)
    chosen=np.empty(size,bool)
    for i in range(REPS):
        chosen.fill(complement)
        chosen[rng.choice(size,take,replace=False)]=not complement
        result[i]=np.count_nonzero(np.bincount(cols[chosen[rows]],minlength=npc))
    return result

def interval(v,expect):
    assert abs(v.mean()-expect)<5*v.std()/np.sqrt(REPS)+1e-7
    return np.quantile(v,[.025,.975],method='inverted_cdf')

labels=read(r/'source_colours.csv').group.tolist()
palette=read(r/'source_colours.csv').set_index('group').colour.to_dict()
x=read(r/'genomes.tsv.gz','\t')
l=read(r/'loci.tsv.gz','\t')
assert len(x)==216744 and x.id.is_unique and l.id.isin(x.id).all()
assert [len(l),l.aa.nunique(),l.id.nunique(),l.PC.nunique(),l.CA_class.nunique()]==[110679,82237,83583,3080,9]
assert l.groupby('aa').PC.nunique().max()==1
l=l.merge(x[['id','group']],validate='m:1')
assert l.query('group=="GTDB"').aa.nunique()==47767
pairs=l.drop_duplicates(['id','PC']).copy()
pairs['pc']=pairs.PC-1
assert len(pairs)==107672
pools={'screened':x,'qc70':x[x.quality_70_5],'representatives':x[x.representative_main70_5],
        'qc90':x[x.quality_90_5],'strict':x[x.representative_sensitivity90_5]}
for c,nm,rn in [(70,'qc70','representatives'),(90,'qc90','strict')]:
    assert x[(x.completeness>=c)&(x.contamination<=5)].id.equals(pools[nm].id)
    assert pools[rn].id.isin(pools[nm].id).all()
assert pools['strict'].id.isin(pools['representatives'].id).sum()==68221
assert x.ikey.duplicated().sum()==11702 and x.groupby('ikey').size().max()==2
assert not any(pools[k].ikey.duplicated().any()for k in ('representatives','strict'))
d=l[l.id.isin(x.drop_duplicates('ikey').id)]
assert [len(d),d.id.nunique(),d.aa.nunique(),d.PC.nunique()]==[105774,79587,82237,3080]
out(pd.DataFrame([dict(records=len(s),loci=len(w),carriers=w.id.nunique(),sequences=w.aa.nunique(),PCs=w.PC.nunique())for s,w in [(x,l),(x.drop_duplicates('ikey'),d)]]),'pair_sensitivity')
out(l.groupby('CA_class').agg(loci=('PC','size'),distinct_sequences=('aa','nunique'),MAGs=('id','nunique'),PCs=('PC','nunique')).reset_index(),'anchor_groups')
def calculate_counts():
    summaries=[];src=[];depths=[];wide=[];trans=[];mats={}
    for i,(name,pool) in enumerate(pools.items()):
        g=l[l.id.isin(pool.id)]
        hits=pairs[pairs.id.isin(pool.id)]
        mat=hits.groupby(['PC','group']).size().unstack(fill_value=0)[labels]
        sizes=pool.group.value_counts()[labels].values
        mats[name]=mat
        breadth=mat.gt(0).sum(axis=1)
        summaries.append([name,len(pool),len(g),g.aa.nunique(),g.id.nunique(),len(mat),int((breadth==1).sum()),int((breadth>=2).sum()),int((breadth==6).sum()),int((mat.sum(axis=1)==1).sum())])
        out(mat.reset_index(),name+'_PC_carriers')
        n=[4103,1801,1801,970,970][i]
        prob=hypergeom.sf(0,sizes[None,:],mat.values,n)
        combos=intersections(mat,prob)
        obs=ranked(combos,'clusters'); exp=ranked(combos,'expected')
        out(obs,name+'_intersections')
        if name=='screened':
            out(exp,'S1b_intersections')
            out(obs,'f_source_intersections')
            out(pd.DataFrame(dict(group=labels,clusters=mat.gt(0).sum().values,colour=list(palette.values()))),'f_source_marginal')
            assert obs.head(20).clusters.sum()==2901
            curve=read(r/'source_depths.csv').rename(columns={'genomes_per_source':'depth'})
            for j,k in enumerate(labels):curve[k]=expected_curve(sizes[j],mat[k].values,curve.depth.values)
            out(curve,'S1a_curves')
        union=combos.expected.sum()
        shared=combos.loc[combos[labels].sum(axis=1)>=2,'expected'].sum()
        allsix=combos.loc[combos[labels].sum(axis=1)==6,'expected'].sum()
        depths.append([name,n,union,shared,100*shared/union,allsix,obs.head(20).clusters.sum()])
        if name in ('screened','representatives'):rarefaction(name,len(pool),mat)
        results=pd.DataFrame({'draw':np.arange(REPS)})
        for j,k in enumerate(labels):
            q=g[g.group==k]
            est=prob[:,j].sum()
            low=high=seed=None
            if not name.startswith('qc'):
                seed=2026121600+i*10+j
                results[k]=simulate(pool[pool.group==k],hits[hits.group==k],n,seed,3080)
                low,high=interval(results[k].values,est)
            src.append([name,k,palette[k],sizes[j],len(q),q.aa.nunique(),q.id.nunique(),q.PC.nunique(),int(((mat[k]>0)&(breadth==1)).sum()),n,est,low,high,seed])
        if not name.startswith('qc'):out(results,name+'_draws')
    for f,s in [('screened','qc70'),('screened','qc90'),('qc70','representatives'),('qc90','strict')]:
        a=mats[f].gt(0).sum(axis=1); b=mats[s].gt(0).sum(axis=1).reindex(a.index,fill_value=0)
        assert (a>=b).all()
        for sel,label in [(a==1,'single'),(a>=2,'shared')]:
            v=b[sel];trans.append([f,s,label,len(v),(v==0).sum(),(v==1).sum(),(v>=2).sum()])
    out(pd.DataFrame(trans,columns='before after initial PCs lost single shared'.split()),'transitions')
    df=pd.DataFrame(summaries,columns='cohort genomes loci distinct_proteins carriers clusters single shared all_six single_MAG'.split())
    out(df,'retention');out(df.iloc[:1],'f_source_summary')
    out(pd.DataFrame(depths,columns='cohort depth union shared ratio_percent all_six observed_top20'.split()),'equal_depth')
    s=pd.DataFrame(src,columns='cohort group colour genomes loci sequences carriers observed exclusive depth expected lower upper seed'.split())
    for k in ['lower','upper','seed']:s[k]=s[k].astype('Int64')
    out(s,'by_source');out(s[s.cohort=='screened'],'S1_by_source')
    print('Analytical comparisons and equal draws complete',flush=True)
    return mats
def controls(mats):
    outcomes=[];simulations=[]
    for threshold,rn in [(70,'representatives'),(90,'strict')]:
        key='qc'+str(threshold);eligible=pools[key];selected=pools[rn]
        samples=selected.group.value_counts()[labels].values
        sizes=eligible.group.value_counts()[labels].values
        data=pairs[pairs.id.isin(eligible.id)]
        pcs=mats[key].values
        obs=mats[rn].gt(0).sum(axis=1).values
        rows=pd.Index(eligible.id).get_indexer(data.id)
        packed=mats[key].index.get_indexer(data.PC)*6+pd.Index(labels).get_indexer(data.group)
        assert min(rows)>=0 and min(packed)>=0
        strata=[np.flatnonzero(eligible.group.values==k) for k in labels]
        sizes_total,draw=len(eligible),len(selected)
        K=pcs.sum(axis=1)
        for mode in ['pooled','source_matched']:
            seed=2026121600+threshold+(100 if mode=='source_matched' else 0)
            if mode=='pooled':
                p0=hypergeom.pmf(0,sizes_total,K,draw)
                p1=(hypergeom.pmf(0,sizes_total,K[:,None]-pcs,draw)-p0[:,None]).sum(axis=1)
            else:
                miss=hypergeom.pmf(0,sizes[None,:],pcs,samples[None,:])
                p0=miss.prod(axis=1)
                p1=sum((1-miss[:,j])*np.delete(miss,j,axis=1).prod(axis=1) for j in range(len(labels)))
            expected=np.array([1-p0,p1,1-p0-p1]).sum(axis=1)
            rng=np.random.default_rng(seed)
            results=np.empty((REPS,3),int)
            chosen=np.empty(sizes_total,bool)
            for i in range(REPS):
                if mode=='pooled':
                    chosen.fill(True)
                    chosen[rng.choice(sizes_total,sizes_total-draw,replace=False)]=False
                else:
                    chosen.fill(False)
                    for idx,n in zip(strata,samples):
                        chosen[rng.choice(idx,n,replace=False)]=True
                marks=np.bincount(packed[chosen[rows]],minlength=6*len(K)).reshape(-1,6)
                breadth=np.count_nonzero(marks,axis=1)
                results[i]=[(breadth>0).sum(),(breadth==1).sum(),(breadth>=2).sum()]
            names=['any_source','one_source','multiple_sources']
            simulations.append(pd.DataFrame(results,columns=names).assign(threshold=threshold,design=mode,draw_zero_based=range(REPS)))
            for j,actual in enumerate([len(obs),sum(obs==1),sum(obs>=2)]):
                lo,hi=interval(results[:,j],expected[j])
                outcomes.append([threshold,mode,names[j],sizes_total,draw,actual,expected[j],lo,hi,seed])
    out(pd.DataFrame(outcomes,columns='threshold design outcome pool sample observed expected lower upper seed'.split()),'controls')
    out(pd.concat(simulations),'control_draws')
if __name__=='__main__':controls(calculate_counts())
