from ca_tree import *
import resource,math
resource.setrlimit(resource.RLIMIT_CORE,(0,0))
def brace(a):
 return '{'+'/'.join(map(str,a))+'}'
def convert(spec,path=None):
 if '+F+' in spec and path is not None:
  counts=collections.Counter(''.join(fa(path).values()))
  order='ARNDCQEGHILKMFPSTWYV'
  n=sum(counts[i] for i in order)
  freq=[counts[i]/n for i in order]
  test=list(map(float,re.findall(r'pi\([A-Z]\) = (\d+\.\d+)',path.with_suffix('.iqtree').read_text())))
  print('IQ emp',freq[:4],test[:4])
  assert len(test)==20 and max(abs(x-y) for x,y in zip(freq,test))<.000051
  spec=spec.replace('+F+','+F{'+','.join(map(str,freq))+'}+')
 # IQ-TREE 2.4.0 to EPA-ng 0.3.8: lower-triangle row order -> upper-triangle row order.
 model,*items=spec.split('+')
 inv=next((float(a.split('{')[1].split('}')[0]) for a in items if a.startswith('I{')),0)
 if model.upper()=='Q.PFAM':
  x=(N/'bin/Q_pfam_iqtree24.txt').read_text().split('=')[1].split(';')[0].split();assert len(x)==210
  rates=[x[j*(j-1)//2+i] for i in range(20) for j in range(i+1,20)]
  model='PROTGTR'+brace(rates)
  if not any(s.startswith('F') for s in items):model+='+FU'+brace(x[190:])
 for a in items:
  prefix=a.split('{')[0];z=a.split('{')[1].split('}')[0].split(',') if '{' in a else []
  if prefix.startswith('R'):
   assert len(z)==2*int(prefix[1:]);assert abs(sum(map(float,z[::2]))-(1-inv))<1e-4
   if inv:z=[float(a)*(1-inv) if i%2 else float(a)/(1-inv) for i,a in enumerate(z)]
   model+='+'+prefix+brace(z[1::2])+brace(z[::2])
  elif a=='F':model+='+F'
  elif prefix.startswith('F'):
   assert len(z)==20;model+='+FU'+brace(z)
  elif prefix.startswith('I'):model+='+IU'+brace(z)
  elif prefix.startswith('G'):model+='+'+prefix+brace(z)
  else:raise ValueError(a)
 return model
def probe(d,key,model):
 out=d/('probe_'+H(model)[:10]);out.mkdir(exist_ok=True)
 ref=fa(d/(key+'.afa'));k=next(iter(ref));writefa(out/'test.fa',[('test0',ref[k])])
 cmd=[EPA,'--ref-msa',(d/(key+'.afa')).absolute(),'--tree',(d/(key+'.treefile')).absolute(),'--query','test.fa','--model',model,'--threads',1,'--outdir',out.absolute(),'--no-heur','--no-pre-mask','--filter-min-lwr','0','--filter-max','500','--precision','12','--verbose']
 run(out,'compat',cmd,expected=['epa_result.jplace'])
 j=load(out/'epa_result.jplace')
 assert len(j['placements'])==1
 p=j['placements'][0]['p'];wi=j['fields'].index('like_weight_ratio');assert abs(sum(e[wi] for e in p)-1)<1e-6
 print(out,max(p,key=lambda e:e[wi]),flush=True)
if __name__=='__main__':
 d=root/sys.argv[1];k='core50';model=convert(load(d/(k+'.result.json'))['epa_model']);probe(d,k,model)
