from base import *
import fcntl,itertools,concurrent.futures as cf,io,math
from Bio import Phylo,Align
from Bio.Align import substitution_matrices
lane=sys.argv[1];wd=J/'classify'/lane;tree=wd/'phylo';tree.mkdir(exist_ok=True)
lk=open(tree/'lock','a');fcntl.flock(lk,fcntl.LOCK_EX|fcntl.LOCK_NB);assert not(tree/'DONE.json').exists()
nc=len(os.sched_getaffinity(0));threads=max(1,min(8,nc//3));c=db(3);e=c.execute
refs={r['leaf']:r for r in rows(wd/'references.tsv')if r['clade']!='template'}
rseq={k:s for k,s in fasta(wd/'panel.faa')if k in refs}
source=wd/('valid.parquet'if (wd/'valid.parquet').exists()else 'matches.parquet')
if lane in ['theta','iota']:assert source.name=='valid.parquet'
if lane.startswith('beta') or lane=='delta_panel':
 include={k for k,s in fasta(wd/'regions.faa')if len(s)>=70};focus=set(include)
else:
 include={q for q, in e(f"""select qid from '{source}'where comparisons!='[]'""").fetchall()}
 if lane=='iota':
  focus={q for q, in e(f"""select distinct qid from '{source}'join '{wd}/domains.parquet'using(qid) where (starts_with(pt,'TY')and competitive::bool) or micah_recall::bool""").fetchall()}
 elif lane=='eta':
  focus={q for q, in e(f"""select distinct qid from '{source}'join '{wd}/domains.parquet'using(qid) left join 'inputs/hhq/mapped.parquet'using(query_id) where competitive::bool or HHQ_eligible or query_id='__CA_LOCUS_001__'""").fetchall()}
 else:focus=set(include)
aa={k:re.sub('[^ARNDCQEGHILKMFPSTWYVBZX]','X',s)for k,s in fasta(wd/'regions.faa')if k in include};focus&=set(aa)
# No exact query copies allowed as labelled leaves. Record exclusions and all parents.
exact=set(aa.values());keep=[];classes={k:r['clade']for k,r in refs.items()}
for k,s in rseq.items():
 if s not in exact and not any(rseq[j]==s for j in keep):keep.append(k)
if (wd/'overlap.tsv').exists():
 drop={r['leaf']for r in rows(wd/'overlap.tsv')};keep=[k for k in keep if k not in drop]
mafft=Path(json.load(open(T/'extended_mafft.DONE.json'))['command'][0]);iq=O/'tools/iqtree-2.4.0-Linux-intel/bin/iqtree2';epa=O/'tools/epa-ng-env/bin/epa-ng'
def writefa(p,d):
 with p.open('w')as f:
  for k,s in d.items():f.write(f'>{k}\n{s}\n')
def native(cmd,d,name,stdout=None):
 p=d/(name+'.json')
 if p.exists() and json.load(open(p))['exit']==0:return
 t=now()
 with (d/(name+'.log')).open('a')as log:
  dest=stdout.with_suffix('.working').open('w') if stdout else log
  v=subprocess.run(list(map(str,cmd)),cwd=d,stdout=dest,stderr=log)
  if stdout:
   dest.close()
   if not v.returncode:stdout.with_suffix('.working').replace(stdout)
 put(p,dict(command=cmd,started=t,exit=v.returncode,end=now()))
 if v.returncode:raise RuntimeError(str(d)+'/'+name+': '+(d/(name+'.log')).read_text()[-500:])
def edge_table(newick,tips):
 t=Phylo.read(io.StringIO(re.sub(r'\{(\d+)\}',r'[E\1]',newick)),'newick');allset=frozenset(tips)
 assert frozenset(q.name for q in t.get_terminals())==allset
 sides={};edge={}
 for cl in t.find_clades():
  if not cl.comment:continue
  n=int(cl.comment[1:]);side=frozenset(q.name for q in cl.get_terminals());sides[n]=[side,allset-side]
 # Stem and interfacing branches carry no evidence, and isolated singletons do not define a clade.
 pure=[(x,classes[next(iter(x))])for pair in sides.values()for x in pair if len(x)>=2 and len(set(classes[z] for z in x))==1]
 for n,pair in sides.items():
  gs={g for x,g in pure if any(s<x for s in pair)}
  g=next(iter(gs)) if len(gs)==1 else 'unassigned'
  edge[n]=g if g not in ('uncertain','mixed')else 'unassigned'
 return edge,[dict(edge=n,clade=edge[n],sideA=','.join(sorted(a)),sideB=','.join(sorted(b)))for n,(a,b)in sides.items()]
def decode(p,tag):
 with p.open()as f:data=json.load(f)
 edge,items=edge_table(data['tree'],list(fasta_dict(p.parent.parent/'input.faa')))
 tab(p.parent/'branches.tsv',items)
 fields=data['fields'];ei=fields.index('edge_num');wi=fields.index('like_weight_ratio');out={};gset=sorted(set(classes.values())|{'unassigned'})
 for pl in data['placements']:
  vv=pl['p'];w=collections.Counter();total=sum(x[wi]for x in vv)
  assert abs(total-1)<1e-5,total
  for x in vv:w[edge[int(x[ei])]]+=x[wi]
  top=max(w,key=w.get);best=max(vv,key=lambda x:x[wi])
  for n in pl.get('n',[])or [a[0]for a in pl['nm']]:
   out[n]=dict(qid=n,setting=tag,call=top if w[top]>=.7 and top!='unassigned'else 'limited',top=top,top_sum=w[top],best_edge=best[ei],best_lwr=best[wi],best_group=edge[int(best[ei])],weight_sum=total,branches=len(vv),tree_edges=len(edge),**{g:w[g]for g in gset})
 tab(p.parent/'lwr.tsv',out.values());return out
def fasta_dict(p):return dict(fasta(p))
def alignbatch(job):
 i,d,queries=job;p=d/f'a{i:04d}';p.mkdir(exist_ok=True)
 if not (p/'query.fa').exists():writefa(p/'query.fa',{k:aa[k]for k in queries})
 native(['hmmalign','--outformat','Pfam',d/'map.hmm',p/'query.fa'],p,'add',p/'out.sto')
 ss={l.split()[0]:l.split()[1]for l in (p/'out.sto').read_text().splitlines()if l.startswith('Q')}
 assert set(ss)==set(queries)
 return {k:re.sub('[.a-z]','',v)for k,v in ss.items()}
def setting(job):
 d,tag,mask,r,q=job;u=d/tag;u.mkdir(exist_ok=True)
 if (u/'lwr.tsv').exists():return {v['qid']:v for v in rows(u/'lwr.tsv')}
 def cut(s):return ''.join(itertools.compress(s,mask))
 (u/'mask.txt').write_text(''.join('1'if m else '0'for m in mask))
 writefa(u/'reference.afa',{k:cut(s)for k,s in r.items()})
 writefa(u/'query.afa',{k:cut(s)for k,s in q.items()if len(cut(s).replace('-',''))>=40})
 native([iq,'-s','reference.afa','-m','LG+G4','-T','2','-seed','42'],u,'tree')
 spec=next(l.split(' -m "')[1].split('"')[0]for l in (u/'reference.afa.iqtree').read_text().splitlines()if l.startswith('--alisim ') and ' -m "'in l)
 if not(u/'epa_result.jplace').exists():native([epa,'--ref-msa','reference.afa','--tree','reference.afa.treefile','--query','query.afa','--model',spec,'--threads',threads,'--outdir',u,'--no-heur','--no-pre-mask','--filter-min-lwr','0','--filter-max','500','--precision','12'],u,'epa')
 return decode(u/'epa_result.jplace',d.name+'_'+tag)
def place(name,leaves,keys,both=False):
 d=tree/name;d.mkdir(exist_ok=True)
 if not keys or len(leaves)<4 or len(set(classes[k]for k in leaves)-{'uncertain'})<2 and not lane.startswith('delta'):
  put(d/'NA.json',dict(n=len(keys),leaves=leaves));return {}
 if (d/'summary.tsv').exists():return {r['qid']:r['decision']for r in rows(d/'summary.tsv')}
 print(now(),name,len(leaves),len(keys))
 writefa(d/'input.faa',{k:rseq[k]for k in leaves})
 native([mafft,'--amino','--thread','2','--auto','input.faa'],d,'mafft',d/'ref.afa')
 r=fasta_dict(d/'ref.afa');N=len(next(iter(r.values())))
 mask=[2*sum(s[i]!='-'for s in r.values())>=len(leaves)for i in range(N)]
 (d/'ref.sto').write_text('# STOCKHOLM 1.0\n'+''.join(f'{k} {s}\n'for k,s in r.items())+'#=GC RF '+'x'*N+'\n//\n')
 native(['hmmbuild','--amino','--hand','--cpu','1','map.hmm','ref.sto'],d,'build')
 query={};keys=sorted(keys)
 with cf.ThreadPoolExecutor(min(nc-2,16))as pool:
  for part in pool.map(alignbatch,[(i,d,keys[i:i+1000])for i in range(0,len(keys),1000)]):query.update(part)
 assert all(len(s)==N for s in query.values())and set(query)==set(keys)
 jobs=[(d,'occ50',mask,r,query)]
 if both and not all(mask):jobs.append((d,'all',[True]*N,r,query))
 print(now(),name,'aligned',N,sum(mask),len(query))
 with cf.ThreadPoolExecutor(2)as ex:res=list(ex.map(setting,jobs))
 out={}
 for k in keys:
  calls=[v.get(k,{}).get('call','unplaced')for v in res];out[k]=calls[0] if len(set(calls))==1 and (not both or len(calls)>1) else 'limited'
 tab(d/'summary.tsv',({'qid':k,'decision':v}for k,v in out.items()))
 print(now(),name,collections.Counter(out.values()));return out
al=Align.PairwiseAligner(mode='local',substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-11,extend_gap_score=-1)
par={k:k for k in keep}
def root(k):return k if par[k]==k else root(par[k])
def pairs():
 for a,b in itertools.combinations(keep,2):
  q=al.align(rseq[a],rseq[b])[0];ct=q.counts();ident=ct.identities/q.shape[1];short=(ct.identities+ct.mismatches)/min(len(rseq[a]),len(rseq[b]))
  same=refs[a]['parent']==refs[b]['parent'];close=(ident>=.5 and short>=.8)
  if close:par[root(a)]=root(b)
  yield dict(a=a,b=b,same_parent=same,identity=ident,short_cov=short,near=close,containment=rseq[a]in rseq[b]or rseq[b]in rseq[a])
tab(tree/'pairs.tsv',pairs());reduce=[]
for k in keep:
 if not any(root(x)==root(k) for x in reduce):reduce.append(k)
balance=[];cnt=collections.Counter(classes[k]for k in keep if classes[k]not in ['uncertain','mixed']);quota=min(cnt.values()or [1])
for k in keep:
 if classes[k]not in cnt or sum(classes[x]==classes[k]for x in balance)<quota:balance.append(k)
arms={'derep':reduce,'balance':balance}
critical=dict(iota=['TpLCIP63','B7G7G0','Bn86287','UNP_Q8YT18'],cup=['P73393','P72840'],theta=['UNP_B7FR29','UNP_A0A173LZ50','UNP_Q0ZAI6'],eta=[refs[k]['parent'] for k in keep if k.startswith(('R16ee1','A3B1'))]).get(lane,[])
if (wd/'withdraw.json').exists():critical=json.load(open(wd/'withdraw.json'))
for i,v in enumerate(critical):arms['omit'+str(i)]=[k for k in keep if refs[k]['parent']!=v]
design=dict(lane=lane,include=len(aa),focus=len(focus),keep=keep,removed=[k for k in refs if k not in keep],arms=arms,critical=critical,policy='all domains with >=70 paired >=50 score; focus withdrawals only. Backbone MAFFT, hmmalign frozen RF, IQTree LG+G4 separate masks, no singleton or stem, min aligned 40, contrary stable direction on withdrawal demotes. Omitted or indeterminate is not refutation.')
put(tree/'DESIGN.json',design);print(now(),lane,len(aa),len(keep))
for t,cmd in [('mafft',[mafft,'--version']),('epa',[epa,'--version']),('iqtree',[iq,'--version']),('hmmer',['hmmbuild','-h'])]:
 v=subprocess.run(cmd,capture_output=True,text=True);(tree/(t+'.version')).write_text((v.stdout+v.stderr)[:700])
main=place('core',keep,aa.keys(),True);checks={};seen=[set(keep)]
for arm,sel in arms.items():
 if set(sel)in seen:continue
 seen.append(set(sel))
 if lane=='eta' and not any(classes[k]=='eta'for k in sel):continue
 checks[arm]=place(arm,sel,focus,False)
def results():
 for k,ds in main.items():
  rev=[v for v,rr in checks.items()if rr.get(k,'limited')not in ['unplaced','limited',ds]]
  yield dict(qid=k,dual=ds,stable=ds if not rev or ds in ('limited','unplaced')else 'limited',focus=k in focus,reversed=','.join(rev),**{v:rr.get(k,'NA') for v,rr in checks.items()})
tab(tree/'calls.tsv',results())
dump(c,f"select *from {tsv(tree/'calls.tsv')}",str(tree/'calls.parquet'))
put(tree/'DONE.json',dict(utc=now(),counts=collections.Counter(x['stable'] for x in results())))

