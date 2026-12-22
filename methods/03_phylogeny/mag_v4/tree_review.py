from common import *
from post import waitstage
from Bio import Phylo
from Bio.SeqIO.FastaIO import SimpleFastaParser
import concurrent.futures as cf,shlex
root=Path('s6/audit')
def fastas(p):
 names=[];cols=set()
 with p.open()as f:
  for k,s in SimpleFastaParser(f):
   names.append(k.split()[0]);cols.add(len(s))
 assert len(cols)==1 and len(names)==len(set(names)),p
 return set(names),min(cols)
def read(p):
 p=Path(p);d=p.parent;k=p.stem
 if p.suffix=='.nwk':
  t='host_full';msa=p.with_suffix('.faa');r=load(p.with_suffix('.OK.json'));cmd=r['command']
  b=a=lenuf=0;model='LG CAT gamma';seed=cmd[cmd.index('-seed')+1]
 else:
  t='reference_dropout' if 'dropout'in p.parts else 'host_local'if 'hosts'in p.parts else 'nitrate' if 'nar'in p.parts else 'partner'if any('partners'in i for i in p.parts) else 'local' if any('local'in i for i in p.parts)else 'backbone'
  source=None
  if 'expanded_partners' in p.parts and load(d/'DONE.json').get('status')=='same_backbone':
   j=load(d/'DONE.json');source=Path(j['source'])/p.name
   assert source==Path('s4','partners',d.name,p.name)
  if k=='core80' and (d/'identical_masks.json').is_file():
   j=load(d/'identical_masks.json');source=d/j['reference']
   assert source==d/'core50.treefile' and digest(p.with_suffix('.afa'))==j['sha']
  if source:
   assert digest(source)==digest(p) and digest(source.with_suffix('.afa'))==digest(p.with_suffix('.afa'))
   original=read(source)
   assert original['reused_from']=='NA' and original['alignment']==str(source.with_suffix('.afa'))
   original.update(tree=str(p),alignment=str(p.with_suffix('.afa')),reused_from=str(source),ufboot_observed=0,alrt=0)
   return original
  options=[load(x)for x in d.glob('*.done.json')]
  identified=[j for j in options if '--prefix'in j.get('command',[]) and j['command'][j['command'].index('--prefix')+1]==k and j['command'][0].endswith('iqtree2')]
  assert len(identified)==1,(p,len(identified));r=identified[0]
  cmd=r['command']
  def arg(k,default=None):return cmd[cmd.index(k)+1] if k in cmd else default
  assert arg('--prefix')==k,(p,cmd)
  msa=d/arg('-s');b=int(arg('-B',0));a=int(arg('--alrt',0));model=arg('-m');seed=arg('-seed')
  if model=='MFP':
   q=p.with_suffix('.iqtree').read_text();m=re.search('Best-fit model according to BIC: ([^\\s]+)',q);model=m[1]if m else 'MFP'
  if t!='reference_dropout':assert b==a==1000 and '-bnni'in cmd,(p,cmd)
  assert p.with_suffix('.iqtree').stat().st_size>0
  lenuf=0
  if b:
   with p.with_suffix('.ufboot').open()as u:
    for ln in u:
     assert ln.strip().endswith(';'),p
     lenuf+=1
   assert lenuf==b,p
 assert r['exit']==0 and str(p.read_text()).strip().endswith(';')
 tree=Phylo.read(p,'newick');ids=[n.name for n in tree.get_terminals()];basis,cols=fastas(msa)
 assert len(ids)==len(basis)and set(ids)==basis,(p,len(ids),len(basis))
 sp=re.findall(r'\)([.0-9]+)/([.0-9]+):',p.read_text())
 if b:assert len(sp)>0,p
 return dict(tree=str(p),scope=t,tips=len(ids),alignment=str(msa),columns=cols,model=model,seed=seed,alrt=a,ufboot_observed=lenuf,dual_annotations=len(sp),strong=sum(float(l)>=80 and float(h)>=95 for l,h in sp),sha256=digest(p),msa_sha256=digest(msa),actual_command=shlex.join(cmd),reused_from='NA')
def groups():
 for parent in ('s4','s5/nar'):
  for g in ('*/*.treefile','*/*/*.treefile','*/*/*/*.treefile'):
   for f in Path(parent).glob(g):
    if any(i.startswith('probe')for i in f.parts):continue
    yield f
 yield from Path('s4/hosts').glob('*.nwk')
def check():
 base=[]
 for f in sorted(Path('s4').glob('*/place_*/DONE.json')):
  j=load(f);n=0;ids=set()
  for q,h in j['jplace'].items():
   p=Path(q,'epa_result.jplace');assert digest(p)==h,p
   data=load(p)
   for r in data['placements']:
    keys=r.get('n')or[x[0] for x in r['nm']]
    assert not ids.intersection(keys)
    assert len(r['p'])>0;ids.update(keys);n+=len(keys)
  assert n==j['placements']==j['input'],(f,n)
  base.append(dict(source=str(f),files=len(j['jplace']),assigned_queries=n))
 return base
if __name__=='__main__':
 waitstage('stable_last');waitstage('tree_NarG');waitstage('tree_NarK');waitstage('host_extra')
 pp=sorted(groups());print(now(),'files',len(pp),flush=True)
 with cf.ThreadPoolExecutor(max_workers=4)as ex:out=list(ex.map(read,pp))
 write(root/'tree_check.tsv',out)
 placements=check()
 for j in csv.DictReader(open('s4/tree_input.tsv'),delimiter='\t'):
  k=j['tree'];v=load(f's4/{k}/core50.result.json');assert v['n_tips']==int(j['backbone_queries'])+int(j['references'])
  assert len(list(csv.DictReader(open(f's4/{k}/stability.tsv'),delimiter='\t')))>0
  assert int(j['remaining'])+int(j['backbone_queries'])==int(j['domains'])
  assert v['tree_sha']==digest(f's4/{k}/core50.treefile')
 res=dict(utc=now(),trees=len(out),reused=sum(j['reused_from']!='NA' for j in out),distinct_runs=sum(j['reused_from']=='NA'for j in out),ufboot=sum(x['ufboot_observed']for x in out),groups=collections.Counter(x['scope']for x in out),exact_leaf_alignment_sets=True,sha_placement_checks=placements)
 put(root/'tree_check.json',res);print(res)
