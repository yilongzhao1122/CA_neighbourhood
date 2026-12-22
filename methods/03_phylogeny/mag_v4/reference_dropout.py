from branches import *
from epa import convert
from concurrent.futures import ThreadPoolExecutor
d=root/'alpha_HHQ';x=d/'dropout';x.mkdir(exist_ok=True)
meta={r['leaf']:r for r in tsv(root/'references.tsv') if r['status']=='included' and r['tree']=='alpha_HHQ'}
blocks={r['leaf']:r['group_id']for r in tsv(d/'reference_blocks.tsv')}
panel=set(meta);roles={r['leaf']:r['role']for r in meta.values()}
assert len(panel)==25
drop=collections.defaultdict(list);drop[frozenset()].append('all')
for mode in ['parent','source','near_block']:
 for v in sorted(panel):
  rem=frozenset(k for k in panel if (blocks[v]==blocks[k] if mode=='near_block' else meta[v][mode]==meta[k][mode]))
  drop[rem].append(mode+':'+v)
local=fa(d/'local/backbone.faa')
queries=set(local)-panel
hhq={v['leaf'] for v in tsv(d/'local/neighbors.tsv')}
assert hhq<=queries
tasks=[]
for key in ['core50','noHHQ']:
 a=fa(d/(key+'.afa'))
 for p in sorted((d/('place_'+key)).glob('q*/msa.afa')):
  a.update({k:r for k,r in fa(p).items() if k in queries})
 assert queries<=set(a)
 for i,(s,causes) in enumerate(drop.items()):
  tasks.append((key,s,causes,a))
def runone(arg):
 key,rem,reasons,a=arg;path=x/(key+'_'+H(','.join(sorted(rem)))[:12]);path.mkdir(exist_ok=True)
 if (path/'SUCCESS.json').exists():return path
 ref=panel-rem;test=queries|rem
 assert not(ref&test) and all(any(roles[v]==r for v in ref) for r in ['alpha','eta'])
 writefa(path/'panel.afa',[(k,a[k])for k in sorted(ref)])
 writefa(path/'test.afa',[(k,a[k])for k in sorted(test)])
 # An additional, deliberately common model for leave-source sensitivity. Does not supersede MFP trees.
 run(path,'tree',[IQ,'-s','panel.afa','-m','LG+G4','-st','AA','-fast','-keep-ident','-T',1,'-seed',20261220,'--prefix','panel'],expected=['panel.treefile','panel.iqtree'])
 qtext=(path/'panel.iqtree').read_text()
 spec=next(l.split(' -m "')[1].split('"')[0]for l in qtext.splitlines()if l.startswith('--alisim ') and ' -m "' in l)
 model=convert(spec,path/'panel.afa')
 run(path,'place',[EPA,'--ref-msa','panel.afa','--tree','panel.treefile','--query','test.afa','--model',model,'--threads',1,'--outdir',path.absolute(),'--no-heur','--no-pre-mask','--filter-min-lwr','0','--filter-max','500','--precision','12','--verbose'],expected=['epa_result.jplace'])
 ll=float(re.findall(r'Log-likelihood of the tree:\s+([-0-9.]+)',qtext)[0])
 lp=float(re.findall(r'Reference tree log-likelihood:\s+([-0-9.]+)',(path/'place.log').read_text())[0])
 assert abs(ll-lp)<.01,(ll,lp)
 data=load(path/'epa_result.jplace')
 tree,total,v=parse(data['tree']);assert total==ref
 edge={}
 for b,t in v.items():
  sides=[{roles[u]for u in k} for k in [b,total-b]]
  both=[list(s)[0] for s in sides if len(s)==1 and list(s)[0] in ('alpha','eta')]
  edge[int(t.comment)]=both[0] if len(both)==1 else 'ambiguous'
 wi=data['fields'].index('like_weight_ratio');ei=data['fields'].index('edge_num')
 rows=[]
 for h in data['placements']:
  lab=h['n'][0];w=collections.Counter()
  for p in h['p']:w[edge[int(p[ei])]]+=p[wi]
  assert abs(sum(w.values())-1)<1e-6
  rows.append(dict(mask=key,run=path.name,withdrawn=','.join(sorted(rem)),reasons='|'.join(reasons),leaf=lab,query_type='HHQ' if lab in hhq else 'HHH_comparison' if lab in queries else 'reference',true_role=roles.get(lab,'NA'),alpha=w['alpha'],eta=w['eta'],ambiguous=w['ambiguous'],call='alpha'if w['alpha']>=.7 else 'eta'if w['eta']>=.7 else 'unresolved'))
 assert len(rows)==len(test)
 write(path/'classification.tsv',rows)
 put(path/'SUCCESS.json',dict(utc=now(),n=len(rows),max_likelihood_error=abs(ll-lp),model=model,tree_sha=digest(path/'panel.treefile'),jplace_sha=digest(path/'epa_result.jplace')))
 print(now(),path,len(rows),flush=True)
 return path
if __name__=='__main__':
 out=[runone(tasks[0])]
 with ThreadPoolExecutor(6)as workers:out.extend(workers.map(runone,tasks[1:]))
 write(x/'runs.tsv',(r for path in out for r in tsv(path/'classification.tsv')))
 c=db(2,3);e=c.execute
 e(f"create view v as from read_csv('{x}/runs.tsv',delim='\t',header=true)")
 dump(c,"""select mask,leaf,query_type,count(*) runs,countif(call='alpha') as consistent_alpha,countif(call='eta') as consistent_eta,min(alpha)min_alpha,max(eta)max_eta,median(ambiguous)med_unassigned from v group by 1,2,3""",x/'leaf_summary.tsv')
 dump(c,"""select mask,run,withdrawn,query_type,true_role,count(*)n,countif(call='alpha') as alpha70,countif(call='eta') as eta70,countif(call='unresolved') as unresolved from v group by 1,2,3,4,5""",x/'counts.tsv')
 put(x/'DONE.json',dict(utc=now(),trees=len(out),models='LG+G4 rapid ML 1 thread additional sensitivity only. Fixed homologous columns. EPA edge assigned only when exactly one side pure alpha or eta. Boundary or uncertain sides unassigned. Control panel labels do not establish activity.',test_HHQ=len(hhq),test_near=len(queries-hhq),diff=max(load(p/'SUCCESS.json')['max_likelihood_error']for p in out)))
