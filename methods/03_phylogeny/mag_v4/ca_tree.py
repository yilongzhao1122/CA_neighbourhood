from domain import *
from Bio import Phylo
from Bio.SeqIO.FastaIO import SimpleFastaParser
import shutil
IQ=O/'tools/iqtree-2.4.0-Linux-intel/bin/iqtree2';EPA=O/'tools/epa-ng-env/bin/epa-ng'
MA=Path('__CA_ENVIRONMENTS__/ca-hmm/bin/mafft');HM=Path('__CA_ENVIRONMENTS__/annot-test/bin')
def run(d,k,cmd,out=None,expected=None):
 d=Path(d);done=d/(k+'.done.json');cmd=list(map(str,cmd))
 if done.exists():
  r=load(done);assert cmd==r['command'] and all((d/f).stat().st_size==n for f,n in r['sizes'].items());return
 t=now();path=d/(k+'.log')
 print(t,d,k,cmd,flush=True)
 with path.open('a') as log:
  f=(d/(out+'.tmp')).open('w') if out else log
  v=subprocess.run(cmd,cwd=d,stdout=f,stderr=log)
  if out:f.close()
 if v.returncode:
  put(d/(k+'.error.json'),dict(exit=v.returncode,utc=now(),cmd=cmd));raise RuntimeError(str(path)+path.read_text()[-500:])
 if out:(d/(out+'.tmp')).replace(d/out)
 sizes={p:(d/p).stat().st_size for p in (expected or [out])}
 assert min(sizes.values())>0
 put(done,dict(utc=t,command=cmd,exit=0,finished=now(),sizes=sizes))
def align(d,threads):
 run(d,'mafft',[MA,'--amino','--localpair','--maxiterate','1000','--thread',threads,'--threadit','0','--inputorder','backbone.faa'],'unmasked.afa')
 aln=fa(d/'unmasked.afa');orig=fa(d/'backbone.faa')
 assert all(aln[k].replace('-','')==s for k,s in orig.items()) and set(aln)==set(orig)
 assert len(set(map(len,aln.values())))==1
 cols=[];hhq=collections.defaultdict(list)
 if d.name=='alpha_HHQ':
  for r in tsv(V/'classify/eta/references.tsv'):
   key='R_'+r['leaf']
   if key in aln and r['leaf'] in ('A3B1B','A4X5S','A4G7A','A4XIX'):
    ii=[i for i,x in enumerate(aln[key]) if x!='-']
    for j,z in enumerate(map(int,r['indices'].split(','))):
     loc=ii[z-int(r['domain_start'])];assert aln[key][loc]=='H';hhq[j].append(loc)
 mask=set()
 if hhq:
  assert len(hhq)==3
  for j,l in hhq.items():
   mode,n=collections.Counter(l).most_common(1)[0];assert n>=2;mask.add(mode)
  assert len(mask)==3
  put(d/'motif_cols.json',dict(zero_based=hhq,exclude=sorted(mask)))
 for i,z in enumerate(zip(*aln.values())):
  ct=collections.Counter(x for x in z if x not in '-?X');occ=sum(ct.values())/len(z)
  cols.append(dict(original=i+1,occupancy=occ,n_residues=len(ct),informative=int(sum(n>=2 for n in ct.values())>1),core50=int(occ>=.5),core80=int(occ>=.8),noHHQ=int(i not in mask and occ>=.5)))
 write(d/'columns.tsv',cols)
 stats={}
 for key in ['core50','core80']+(['noHHQ'] if mask else []):
  idx=[i for i,r in enumerate(cols) if r[key]];assert len(idx)>=40
  keep={k:''.join(s[i] for i in idx) for k,s in aln.items()};writefa(d/(key+'.afa'),keep.items())
  stats[key]=dict(columns=len(idx),PI=sum(cols[i]['informative'] for i in idx),seqs=len(keep),min_aa=min(len(s.replace('-','')) for s in keep.values()))
 assert stats['core50']['min_aa']>=30,stats
 put(d/'masks.json',stats)
def infer(d,threads,key='core50',seed=20261215):
 prefix=key if seed==20261215 else key+'_'+str(seed)
 run(d,'ml_'+prefix,[IQ,'-s',key+'.afa','-st','AA','-m','MFP','-B','1000','--alrt','1000','-bnni','-seed',seed,'-T',threads,'--prefix',prefix],expected=[prefix+ex for ex in ['.iqtree','.treefile','.log']])
 t=Phylo.read(d/(prefix+'.treefile'),'newick')
 assert {l.name for l in t.get_terminals()}==set(fa(d/(key+'.afa')))
 body=(d/(prefix+'.iqtree')).read_text()
 model=next(l.split(':',1)[1].strip() for l in body.splitlines() if l.startswith('Best-fit model according to BIC:'))
 spec=next((l.split(' -m "')[1].split('"')[0] for l in body.splitlines() if l.startswith('--alisim ') and ' -m "' in l),None)
 put(d/(prefix+'.result.json'),dict(utc=now(),BIC=model,epa_model=spec,n_tips=len(t.get_terminals()),seed=seed,tree_sha=digest(d/(prefix+'.treefile'))))
if __name__=='__main__':
 name=sys.argv[1];d=root/name;thr=len(os.sched_getaffinity(0))
 assert Path('state/domain.OK').exists()
 align(d,thr)
 infer(d,thr)
 if name=='alpha_HHQ':infer(d,thr,'noHHQ')
