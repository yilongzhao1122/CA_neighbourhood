"""Fixed-cluster, paired analyses. All counts and draws derive from MAG rows."""
from pathlib import Path
import pandas as pd,numpy as np,os
from scipy.special import xlogy
from scipy.stats import hypergeom,binomtest
from scipy.sparse import csr_matrix
os.chdir(Path(__file__).resolve().parent)
out=Path(os.environ.get('PC_OUT','results'));out.mkdir(exist_ok=False,parents=True)
d=pd.read_csv("data/ab.csv.gz",low_memory=False)
seed=20261219;B=10000
rng=np.random.default_rng(seed)
def save(x,name):pd.DataFrame(x).to_csv(out/(name+'.csv'),index=False,float_format='%.12g')
assert len(d)==96873 and d.PC.nunique()==2500
if 'PC_INPUT' in os.environ:
    mapping=pd.read_csv(os.environ['PC_INPUT'],sep='\t')
    assert mapping.aa_sha256.is_unique and set(mapping.aa_sha256)==set(d.aa_sha256)
    d['PC']=d.aa_sha256.map(mapping.set_index('aa_sha256').new_PC)
    assert d.PC.notna().all() and d.groupby('PC').CA_class.nunique().max()==1
cd=['alpha','beta']
f=['representative_main70_5','representative_sensitivity90_5']
qnames=['D0','D1','D2','top_share']
def hill(count):
    count=np.atleast_2d(count);p=count/count.sum(1)[:,None]
    return np.column_stack(((p>0).sum(1),np.exp(-xlogy(p,p).sum(1)),1/(p**2).sum(1),p.max(1)))
def paired(g):
    x=g.groupby(['mag_key','CA_class']).size().unstack(fill_value=0)
    ok=x.index[(x.alpha==1)&(x.beta==1)]
    a,b=[g[g.CA_class.eq(s)].set_index('mag_key').loc[ok] for s in cd]
    for k in ('study_id','habitat4'):assert a[k].fillna('').equals(b[k].fillna(''))
    z=a[['study_id','habitat4']].copy()
    for lab,t in zip(cd,[a,b]):
        for key in ['PC','aa_sha256','query_id']:z[lab+'_'+key]=t[key]
        z[lab]=pd.factorize(t.PC,sort=True)[0]
    z['CsoSCA']=b.tree.eq('CsoSCA');z['added']=a.added_label
    return z
pts=[];profiles=[];freq=[];rec=[];projs=[];tab=[];deletes=[];drawtable=[]
def obs(co,z,subset):
    for lab in cd:
        vc=z[lab+'_PC'].value_counts()
        a=vc.to_numpy();p=a/a.sum();h=hill(a)[0]
        pts.append(dict(cohort=co,subset=subset,CA=lab,n=len(z),projects=z.study_id.nunique(),sequences=z[lab+'_aa_sha256'].nunique(),singletons=(a==1).sum(),largest=int(a.max()),**dict(zip(qnames,h))))
        if subset=='paired':
            for pc,n in vc.items():freq.append([co,lab,pc,n,n/len(z)])
            for q in np.arange(41)/20:
                val=np.exp(-xlogy(p,p).sum()) if q==1 else np.power((p**q).sum(),1/(1-q))
                profiles.append([co,lab,q,val])
def resample(co,z,mode,frac=1.):
    # One draw of units supplies both CA classes. Project blocks remain intact.
    project='project' in mode
    if project:z=z.dropna(subset=['study_id']).copy()
    units=pd.factorize(z.study_id,sort=True)[0] if project else np.arange(len(z))
    n=units.max()+1;k=int(round(n*frac))
    labcodes=[pd.factorize(z[lab],sort=True)[0] for lab in cd]
    mats=[csr_matrix((np.ones(len(z)),(units,code)),shape=(n,int(code.max())+1)) for code in labcodes]
    pair_obs=np.array([hill(np.bincount(code))[0] for code in labcodes])
    if mode=='one_per_project':
        sizes=np.bincount(units);starts=np.cumsum(sizes)-sizes;order=np.argsort(units,kind='stable')
    allrows=[]
    for j in range(0,B,100):
        m=min(B-j,100);level=np.arange(m)[:,None]
        if mode=='one_per_project':
            sel=order[starts+np.floor(rng.random((m,n))*sizes).astype(int)]
            arrs=[np.bincount((code[sel]+level*(code.max()+1)).ravel(),minlength=m*(code.max()+1)).reshape(m,-1) for code in labcodes]
        else:
            if frac==1:
                ix=rng.integers(n,size=(m,n))
                weights=np.bincount((ix+level*n).ravel(),minlength=m*n).reshape(m,n)
            else:
                ix=np.argpartition(rng.random((m,n)),k-1,axis=1)[:,:k]
                weights=np.zeros((m,n));weights[level,ix]=1
            arrs=[(M.T@weights.T).T for M in mats]
        assert np.array_equal(arrs[0].sum(1),arrs[1].sum(1))
        ah,bh=[hill(arr) for arr in arrs]
        allrows.append(np.column_stack([arrs[0].sum(1),ah,bh]))
    samples=np.vstack(allrows);aa=samples[:,1:5];bb=samples[:,5:9]
    if mode=='subsample_MAG':
        for i,x in enumerate([aa,bb]):
            exact=(1-hypergeom.pmf(0,n,np.bincount(labcodes[i]),k)).sum()
            assert abs(exact-x[:,0].mean())<max(.03,6*x[:,0].std()/np.sqrt(B))
    # Raw bootstrap richness is downward biased. Do not report a percentile interval for D0.
    for qi,metric in enumerate(qnames):
        if mode.startswith('bootstrap') and qi==0:continue
        vals=[aa[:,qi],bb[:,qi],aa[:,qi]-bb[:,qi],aa[:,qi]/bb[:,qi]]
        for summary,s in zip(['alpha','beta','difference','ratio'],vals):
            low,med,high=np.quantile(s,[.025,.5,.975])
            tab.append(dict(cohort=co,method=mode,n_MAGs=len(z),units=n,units_drawn=k,repeats=B,metric=metric,summary=summary,mean=s.mean(),lo=low,median=med,hi=high,minimum=s.min(),maximum=s.max(),alpha_greater=int((aa[:,qi]>bb[:,qi]).sum())))
    drawtable.append(pd.DataFrame(dict(cohort=co,method=mode,units_drawn=k,draw=np.arange(1,B+1),MAGs=samples[:,0].astype(int),**{q+'_ratio':aa[:,i]/bb[:,i] for i,q in enumerate(qnames) if i>0 or not mode.startswith('bootstrap')})))
for lab in cd:
    vc=d.loc[d.CA_class==lab].groupby('PC').mag_key.nunique()
    for t in (1,2,3,5,10):rec.append(dict(CA=lab,min_MAGs=t,PCs=(vc>=t).sum()))
for co,g in [('all',d),('70/5',d[d[f[0]]]),('90/5',d[d[f[1]]])]:
    z=paired(g)
    assert len(z)=={'all':5926,'70/5':3363,'90/5':2421}[co]
    z.to_csv(out/('pairs_'+co.replace('/','_')+'.csv.gz'),compression={'method':'gzip','mtime':0})
    obs(co,z,'paired')
    for grp,sub in [('project_known',z.dropna(subset='study_id')),('PF00484_only',z[~z.CsoSCA]),('no_added_alpha',z[~z.added])]+list(z.groupby('habitat4')):
        obs(co,sub,grp)
    # paired exclusion of MAGs carrying either within-class largest cluster
    drop=(z.alpha==z.alpha.mode()[0])|(z.beta==z.beta.mode()[0])
    obs(co,z[~drop],'exclude_either_largest')
    if co=='all':continue
    u=z.groupby('study_id').agg(n=('alpha','size'),a=('alpha','nunique'),b=('beta','nunique'))
    for m in [2,5,10]:
        x=u[u.n>=m];pos=int((x.a>x.b).sum());neg=int((x.a<x.b).sum())
        projs.append(dict(cohort=co,min_pairs=m,projects=len(x),MAGs=x.n.sum(),alpha=pos,tie=len(x)-pos-neg,beta=neg,sign_p=binomtest(pos,pos+neg).pvalue if pos+neg else float("nan")))
    for mode in ['subsample_MAG','bootstrap_MAG','bootstrap_project','one_per_project']:
        resample(co,z,mode,.8 if mode.startswith('subsample') else 1.)
    # project-balanced empirical distribution, each identified registration has equal total weight
    z=z.dropna(subset='study_id').copy()
    for lab in cd:
        ww=1/z.groupby('study_id')[lab].transform('size')
        hh=hill(np.bincount(z[lab],weights=ww))[0]
        deletes.append(dict(cohort=co,CA=lab,n=len(z),projects=z.study_id.nunique(),**dict(zip(qnames,hh))))
save(pts,'point_estimates');save(tab,'resampling');save(rec,'recurrence');save(projs,'projects');save(deletes,'equal_project_mass')
save(pd.DataFrame(profiles,columns=['cohort','CA','q','effective_PCs']),'hill_profiles')
save(pd.DataFrame(freq,columns=['cohort','CA','PC','n','share']),'pc_frequencies')
pd.concat(drawtable).to_csv(out/'draws.csv.gz',index=False,float_format='%.9g',compression={'method':'gzip','mtime':0})
print(pd.DataFrame(pts).query('subset=="paired"').round(3).to_string(index=False))
print(pd.DataFrame(tab).query('summary=="ratio" and cohort=="70/5"').iloc[:,[1,6,9,10,11,14]].round(3).to_string(index=False))
