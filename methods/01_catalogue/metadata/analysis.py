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
    prefix='e' if name=='screened' else "rep70"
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
        row['habitats']=' + '.join(np.array(labels)[mask])
        rows.append(row)
    df=pd.DataFrame(rows)
    assert df.clusters.sum()==len(mat)
    if p is not None:
        np.testing.assert_allclose(df.expected.sum(),(1-np.prod(1-p,axis=1)).sum())
        np.testing.assert_allclose(df[labels].T@df.expected,p.sum(axis=0),atol=1e-7)
    return df

def ranked(df,metric):
    z=df.sort_values([metric,'habitats'],ascending=[False,True],kind='stable').reset_index(drop=True)
    z['rank']=z.index+1
    z['shown']=z['rank']<=15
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

palette=read(r/'habitat_colours.csv').set_index('group').colour.to_dict()
labels=list(palette)
named=labels[:-1]
unknown=labels[-1]
assert unknown=='Unclassified'
x=read(r/'genomes.tsv.gz','\t')
x['group']=x.habitat4
l=read(r/'loci.tsv.gz','\t').merge(x[['id','group']],validate='m:1')
assert x.group.value_counts()[labels].tolist()==[37433,46649,62972,21358,48332]
assert x.id.is_unique and len(x)==216744
assert [len(l),l.aa.nunique(),l.id.nunique(),l.PC.nunique(),l.CA_class.nunique()]==[110679,82237,83583,3080,9]
assert l.groupby('aa').PC.nunique().max()==1
pairs=l.drop_duplicates(['id','PC']).copy()
pairs['pc']=pairs.PC-1
assert len(pairs)==107672
pools={'screened':x,'qc70':x[x.quality_70_5],'representatives':x[x.representative_main70_5],
       'qc90':x[x.quality_90_5],'strict':x[x.representative_sensitivity90_5]}
for cut,qc,rep in [(70,'qc70','representatives'),(90,'qc90','strict')]:
    assert x[(x.completeness>=cut)&(x.contamination<=5)].id.equals(pools[qc].id)
    assert pools[rep].id.isin(pools[qc].id).all()
assert pools['strict'].id.isin(pools['representatives'].id).sum()==68221
assert not any(pools[k].ikey.duplicated().any() for k in ('representatives','strict'))

def breadth(matrix):
    return matrix[named].gt(0).sum(axis=1)
def status(matrix):
    b=breadth(matrix)
    return pd.Series(np.select([b>=2,b==1],['shared','single'],default='unknown'),index=b.index).reindex(range(1,3081),fill_value='lost')
def describe(name,mag,loc):
    mat=loc.drop_duplicates(['PC','id']).groupby(['PC','group']).size().unstack(fill_value=0).reindex(columns=labels,fill_value=0)
    b=breadth(mat)
    return dict(cohort=name,genomes=len(mag),mapped=mag.mapped.sum(),loci=len(loc),distinct_proteins=loc.aa.nunique(),
                carriers=loc.id.nunique(),clusters=len(mat),assigned=(b>0).sum(),single=(b==1).sum(),
                shared=(b>=2).sum(),all_four=(b==4).sum(),unknown=(b==0).sum(),lost=3080-len(mat),
                single_MAG=(mat.sum(axis=1)==1).sum(),single_with_unclassified=((b==1)&(mat[unknown]>0)).sum())
def calculate_counts():
    summaries=[];stats=[];depths=[];trans=[];mats={}
    for i,(key,pool) in enumerate(pools.items()):
        g=l[l.id.isin(pool.id)]
        hits=pairs[pairs.id.isin(pool.id)]
        mat=hits.groupby(['PC','group']).size().unstack(fill_value=0)[labels]
        mats[key]=mat
        summaries.append(describe(key,pool,g))
        out(mat.reset_index(),key+'_PC_carriers')
        size=pool.group.value_counts()[named].values
        selected={'qc70':'representatives','qc90':'strict'}.get(key,key)
        n=int(pools[selected].group.value_counts()[named].min())
        assert n<=min(size)
        m=mat.loc[breadth(mat)>0,named]
        p=hypergeom.sf(0,size[None,:],m.values,n)
        combos=intersections(m,p)
        obs=ranked(combos,'clusters');exp=ranked(combos,'expected')
        out(obs,key+'_intersections')
        if key=='screened':
            out(exp,'S2b_intersections');out(obs,'f_habitat_intersections')
            out(pd.DataFrame(dict(group=named,clusters=m.gt(0).sum().values,colour=[palette[v] for v in named])),'f_habitat_marginal')
            curve=pd.DataFrame({'depth':np.unique(np.rint(np.linspace(0,n,251)).astype(int))})
            for j,k in enumerate(named):curve[k]=expected_curve(size[j],m[k].values,curve.depth.values)
            out(curve,'S2a_curves')
        union=combos.expected.sum()
        shared=combos.loc[combos[named].sum(axis=1)>=2,'expected'].sum()
        four=combos.loc[combos[named].sum(axis=1)==4,'expected'].sum()
        depths.append([key,n,union,shared,100*shared/union,four,len(m)])
        if key in ('screened','representatives'):rarefaction(key,len(pool),mat)
        results=pd.DataFrame({'draw':np.arange(REPS)})
        for j,k in enumerate(named):
            h=g[g.group==k]
            est=p[:,j].sum()
            seed=2026121600+i*10+j
            results[k]=simulate(pool[pool.group==k],hits[hits.group==k],n,seed,3080)
            lo,hi=interval(results[k].values,est)
            stats.append([key,k,palette[k],size[j],len(h),h.aa.nunique(),h.id.nunique(),h.PC.nunique(),
                          int(((m[k]>0)&(breadth(m)==1)).sum()),n,est,lo,hi,seed])
        out(results,key+'_draws')
    trajectory=pd.DataFrame({k:status(m) for k,m in mats.items()})
    out(trajectory.rename_axis('PC').reset_index(),'PC_habitat_states')
    for f,s in [('screened','qc70'),('screened','qc90'),('qc70','representatives'),('qc90','strict')]:
        a,b=trajectory[f],trajectory[s]
        assert (mats[s].reindex_like(mats[f]).fillna(0)<=mats[f]).all().all()
        for name in ('shared','single','unknown','lost'):
            v=b[a==name]
            trans.append([f,s,name,len(v),*(int((v==state).sum()) for state in ('lost','unknown','single','shared'))])
    out(pd.DataFrame(trans,columns='before after initial PCs lost unknown single shared'.split()),'transitions')
    df=pd.DataFrame(summaries)
    assert (df.shared+df.single+df.unknown==df.clusters).all()
    out(df,'retention')
    out(pd.DataFrame(depths,columns='cohort depth union shared ratio_percent all_four observed_union'.split()),'equal_depth')
    table=pd.DataFrame(stats,columns='cohort group colour genomes loci sequences carriers observed one_named_habitat depth expected lower upper seed'.split())
    out(table,'by_habitat')
    ranks=table[table.cohort=='screened'].copy()
    out(ranks,'S2_by_habitat')
    for col in ['observed','expected']:ranks[col+'_rank']=ranks[col].rank(ascending=False).astype(int)
    ranks['rank_gain']=ranks.observed_rank-ranks.expected_rank
    ranks['PCs_per_1000']=1000*ranks.expected/ranks.depth
    out(ranks.sort_values('observed_rank'),'rank_shift')
    dr=read(t/'screened_draws.csv')[named]
    weights=np.zeros((4,4))
    for row in dr.values:
        for idx,val in enumerate(row):
            b=sum(row>val);m=sum(row==val)
            weights[idx,b:b+m]+=1/m
    assert np.allclose(weights.sum(1),REPS)
    rr=pd.DataFrame(weights/REPS,index=dr.columns,columns=['rank_'+str(i) for i in range(1,5)])
    out(rr.rename_axis('habitat').reset_index(),'rank_frequencies')
    matched=[]
    for c,sel,num in [('qc70','representatives',70),('qc90','strict',90)]:
        q=table[table.cohort==c].set_index('group');rep=table[table.cohort==sel].set_index('group')
        for s,v in q.iterrows():
            u=rep.loc[s]
            assert v.depth==u.depth
            matched.append([num,s,int(u.depth),v.expected,u.expected,u.expected-v.expected,int(u.lower),int(u.upper)])
    out(pd.DataFrame(matched,columns='threshold habitat depth eligible representative difference rep_q025 rep_q975'.split()),'matched_depth')
    print(df.to_string(index=False),flush=True)
    return mats

def controls():
    """Pooled and matched nulls act on all eligible MAGs. Sharing uses named habitats only."""
    outcomes=[];simulations=[]
    for threshold,rn in [(70,'representatives'),(90,'strict')]:
        key='qc'+str(threshold)
        eligible,selected=pools[key],pools[rn]
        samples=selected.group.value_counts()[labels].values
        sizes=eligible.group.value_counts()[labels].values
        data=pairs[pairs.id.isin(eligible.id)]
        full=data.groupby(['PC','group']).size().unstack(fill_value=0)[labels]
        pcs=full.values
        obs=breadth(data[data.id.isin(selected.id)].groupby(['PC','group']).size().unstack(fill_value=0)[labels]).values
        rows=pd.Index(eligible.id).get_indexer(data.id)
        packed=full.index.get_indexer(data.PC)*len(labels)+pd.Index(labels).get_indexer(data.group)
        assert min(rows)>=0 and min(packed)>=0
        strata=[np.flatnonzero(eligible.group.values==k) for k in labels]
        N,draw=len(eligible),len(selected)
        assigned=pcs[:,:4]
        for mode in ['pooled','habitat_matched']:
            seed=2026121600+threshold+(100 if mode=='habitat_matched' else 0)
            if mode=='pooled':
                p0=hypergeom.pmf(0,N,pcs.sum(axis=1),draw)
                known=assigned.sum(axis=1)
                p0h=hypergeom.pmf(0,N,known,draw)
                p1h=(hypergeom.pmf(0,N,known[:,None]-assigned,draw)-p0h[:,None]).sum(axis=1)
            else:
                miss=hypergeom.pmf(0,sizes[None,:],pcs,samples[None,:])
                p0=miss.prod(axis=1)
                mh=miss[:,:4]
                p0h=mh.prod(axis=1)
                p1h=sum((1-mh[:,j])*np.delete(mh,j,axis=1).prod(axis=1) for j in range(4))
            expected=np.array([1-p0,p1h,1-p0h-p1h,p0h-p0]).sum(axis=1)
            rng=np.random.default_rng(seed)
            results=np.empty((REPS,4),int)
            chosen=np.empty(N,bool)
            for i in range(REPS):
                if mode=='pooled':
                    chosen.fill(True)
                    chosen[rng.choice(N,N-draw,replace=False)]=False
                else:
                    chosen.fill(False)
                    for idx,n in zip(strata,samples):
                        chosen[rng.choice(idx,n,replace=False)]=True
                marks=np.bincount(packed[chosen[rows]],minlength=len(labels)*len(pcs)).reshape(-1,len(labels))
                width=np.count_nonzero(marks[:,:4],axis=1)
                present=(marks.sum(axis=1)>0)
                results[i]=[present.sum(),(width==1).sum(),(width>=2).sum(),(present&(width==0)).sum()]
            names=['all_PCs','one_habitat','shared','unclassified_only']
            np.testing.assert_equal(results[:,0],results[:,1:].sum(axis=1))
            simulations.append(pd.DataFrame(results,columns=names).assign(threshold=threshold,design=mode,draw_zero_based=range(REPS)))
            for j,actual in enumerate([len(obs),sum(obs==1),sum(obs>=2),sum(obs==0)]):
                v=results[:,j];ex=expected[j];lo,hi=interval(v,ex)
                extreme=int((abs(v-ex)>=abs(actual-ex)-1e-10).sum())
                outcomes.append([threshold,mode,names[j],N,draw,actual,ex,lo,hi,seed,actual-ex,v.min(),v.max(),extreme,len(v),(extreme+1)/(len(v)+1)])
    summary=pd.DataFrame(outcomes,columns='threshold design outcome pool sample observed expected q025 q975 seed delta min_draw max_draw extreme draws tail_probability'.split())
    out(summary,'controls')
    show=summary[summary.outcome.isin(['all_PCs','shared'])]
    out(show,'null_comparisons')
    out(pd.concat(simulations),'control_draws')
    print(show.to_string(index=False))

if __name__=='__main__':
    calculate_counts()
    controls()
