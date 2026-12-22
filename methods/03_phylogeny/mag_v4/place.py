from epa import *
def prepare(d,key,thr):
 ref=fa(d/(key+'.afa'));n=len(next(iter(ref.values())))
 qs=fa(d/'remaining.faa');assert not set(qs)&set(ref)
 out=d/('place_'+key);out.mkdir(exist_ok=True)
 if not qs:return out,[]
 atomic(out/'ref.sto','# STOCKHOLM 1.0\n'+''.join(k+' '+s+'\n' for k,s in ref.items())+'#=GC RF '+'x'*n+'\n//\n')
 run(out,'build',[HM/'hmmbuild','--amino','--hand','--cpu','1','map.hmm','ref.sto'],expected=['map.hmm'])
 pieces=[];selected=[];NAMES=sorted(qs)
 for i in range(0,len(qs),2500):
  x=out/('q%05d'%i);x.mkdir(exist_ok=True)
  keys=NAMES[i:i+2500]
  if not (x/'qa.tsv').exists():
   writefa(x/'q.faa',((k,qs[k]) for k in keys))
   run(x,'add',[HM/'hmmalign','--outformat','Pfam','../map.hmm','q.faa'],'out.sto')
   sto=(x/'out.sto').read_text().splitlines()
   rf=next(z.split()[-1] for z in sto if z.startswith('#=GC RF'))
   idx=[j for j,ch in enumerate(rf) if ch not in '.- ']
   assert len(idx)==n
   check=[];pool={}
   for line in sto:
    if not line or line[0]=='#' or line=='//':continue
    k,seq=line.split();assert k in qs and len(seq)==len(rf)
    aligned=''.join(seq[j].upper().replace('.','-') for j in idx)
    assert ''.join(ch for ch in seq if ch.isalpha()).upper()==qs[k]
    nn=sum(ch not in '-X?' for ch in aligned);ok=nn>=40
    check.append(dict(leaf=k,full_domain_aa=len(qs[k]),aligned_aa=nn,n_model=n,coverage=nn/n,passed=int(ok),reason='placed_input' if ok else 'under_40_aligned_residues'))
    if ok:pool[k]=aligned
   assert sorted(t['leaf'] for t in check)==keys
   writefa(x/'msa.afa',sorted(pool.items()));write(x/'qa.tsv',check)
  pieces.append(x);selected+=tsv(x/'qa.tsv')
 write(out/'coverage.tsv',selected);return out,pieces
def checkmodel(d,key,model):
 probe(d,key,model)
 test=d/('probe_'+H(model)[:10])
 a=float(re.findall(r'Log-likelihood of the tree:\s+([-0-9.]+)',(d/(key+'.iqtree')).read_text())[0])
 b=float(re.findall(r'Reference tree log-likelihood:\s+([-0-9.]+)',(test/'compat.log').read_text())[0])
 res=dict(iqtree=a,epa=b,difference=abs(a-b),max_abs_tolerance=.01,original=load(d/(key+'.result.json'))['epa_model'],epa_model=model)
 put(d/(key+'.compat.json'),res)
 assert abs(a-b)<.01,res
def full(name,key='core50'):
 d=root/name;threads=len(os.sched_getaffinity(0))
 out,parts=prepare(d,key,threads)
 if not parts:return
 model=convert(load(d/(key+'.result.json'))['epa_model'],d/(key+'.afa'));checkmodel(d,key,model)
 result=[];tree=None
 for x in parts:
  need=set(fa(x/'msa.afa'))
  if not need:continue
  run(x,'epa',[EPA,'--ref-msa',(d/(key+'.afa')).absolute(),'--tree',(d/(key+'.treefile')).absolute(),'--query','msa.afa','--model',model,'--threads',threads,'--outdir',x.absolute(),'--no-heur','--no-pre-mask','--filter-min-lwr','0','--filter-max','500','--precision','12','--verbose'],expected=['epa_result.jplace'])
  j=load(x/'epa_result.jplace')
  if not tree:tree=j['tree'];atomic(out/'edge_tree.nwk',tree+'\n')
  assert tree==j['tree']
  wi=j['fields'].index('like_weight_ratio');ei=j['fields'].index('edge_num')
  hits=[]
  for e in j['placements']:
   rows=sorted(e['p'],key=lambda z:-z[wi]);top=rows[0];sm=sum(z[wi] for z in rows);assert abs(sm-1)<1e-6
   for k in e['n']:
    hits.append(k);result.append(dict(leaf=k,edge=int(top[ei]),weight=top[wi],second=rows[1][wi] if len(rows)>1 else 0.,gap=top[wi]-(rows[1][wi] if len(rows)>1 else 0.),n_edges=len(rows),mass=sm,jplace=str(x/'epa_result.jplace')))
  assert len(hits)==len(need) and set(hits)==need
  put(out/'PROGRESS.json',dict(utc=now(),so_far=len(result),part=str(x)))
 assert len(result)==sum(int(r['passed']) for r in tsv(out/'coverage.tsv'))
 write(out/'best.tsv',result)
 put(out/'DONE.json',dict(utc=now(),placements=len(result),ge70=sum(t['weight']>=.7 for t in result),input=len(fa(d/'remaining.faa')),tree_sha=digest(d/(key+'.treefile')),map_sha=digest(out/'best.tsv'),jplace={str(x):digest(x/'epa_result.jplace') for x in parts if (x/'epa_result.jplace').exists()}))
if __name__=='__main__':full(*sys.argv[1:])
