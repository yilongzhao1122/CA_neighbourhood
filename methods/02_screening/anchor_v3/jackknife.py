from base import *
from Bio import Phylo
from io import StringIO
import concurrent.futures as ft
os.chdir('beta')
ref=dict(fasta(T/'reference.trim.afa'))
q=dict(fasta(T/'extended_aligned.faa'))
for sub in ['challenge','supplement/challenge']:q.update(dict(fasta(V2/sub/'ext/trim.fa')))
assert len(q)==3203 and len(ref)==14
blocks={'pea':['CAref_PSCA'],'cca':['CAref_CcaA'],'cso_pair':['CAref_HnCsoSCA','CAref_CyCsoSCA'],'cas_pair':['CAref_CAS1','CAref_CAS2'],'cab':['CAref_Cab'],'kr':['CAref_KR1'],'cs_arch':['CS2_Acidianus_3TEN'],'cs_bac':['CS2_KC902814','CS2_KC902815'],'cos_t':['COS_Thiobacillus_3VQJ'],'cos_fungi':['COS_LC499780','COS_LC847126']}
assert set(sum(blocks.values(),[]))==set(ref)
if not Path('design.json').exists():put('design.json',dict(utc=now(),units=blocks,backbone='14 reference alignment, 83 immutable columns. Omit linked reference blocks and re-estimate tree and branch lengths LG+I+G4. Conditions on original alignment, sensitivity only.',role='assessment only. retain old single-edge LWR definitions for every tree',min_lwr=.70))
def run(block):
 leave=blocks[block];d=Path(block);d.mkdir(exist_ok=True);o=d/'epa_result.jplace'
 def cmd(arr):
  with open(d/'commands.log','a')as f:
   print(now(),list(map(str,arr)),file=f,flush=True);subprocess.run(arr,stdout=f,stderr=f,check=True)
 if not (d/'reference.afa.iqtree').exists():
  (d/'reference.afa').write_text(''.join('>'+k+'\n'+s+'\n' for k,s in ref.items()if k not in leave))
  cmd([O/'tools/iqtree-2.4.0-Linux-intel/bin/iqtree2','-s',d/'reference.afa','-m','LG+I+G4','-T','1','-seed','42'])
 if not o.exists():
  (d/'query.afa').write_text(''.join('>'+k+'\n'+s+'\n'for k,s in {**q,**{k:ref[k]for k in leave}}.items()))
  spec=next(l.split(' -m "')[1].split('"')[0]for l in (d/'reference.afa.iqtree').read_text().splitlines()if l.startswith('--alisim ') and ' -m "'in l).replace('+I{','+IU{')
  cmd([O/'tools/epa-ng-env/bin/epa-ng','--ref-msa',d/'reference.afa','--tree',d/'reference.afa.treefile','--query',d/'query.afa','--model',spec,'--threads','2','--outdir',d,'--no-heur','--no-pre-mask','--filter-min-lwr','0','--filter-max','100','--precision','10'])
 data=json.load(open(o));tree=Phylo.read(StringIO(re.sub(r'\{([0-9]+)\}',r'[ed=\1]',data['tree'])),'newick')
 nodes={i.name for i in tree.get_terminals()};neg={s for s in nodes if s.startswith(('COS_','CS2_'))};assert len(neg)>=4
 hydro={}
 for i in tree.find_clades():
  if i.comment:
   a={z.name for z in i.get_terminals()};hydro[int(i.comment[3:])]=a<=neg or (nodes-a)<=neg
 out=[]
 for h in data['placements']:
  v=sorted(h['p'],key=lambda u:-u[1]);b=v[0];edge=b[0]
  assert len(v)==len(hydro)
  delta=max(i[1]for i in v if not hydro[i[0]])-max(i[1]for i in v if hydro[i[0]])
  for k in h['n']:
   out.append(dict(block=block,id=k,omitted=k in leave,edge=edge,top_LWR=b[2],hydro=hydro[edge],margin=round(delta,5),call=('U'if b[2]<.7 else 'H' if hydro[edge]else 'C')))
 assert len(out)==len(q)+len(leave)
 tab(d/'votes.tsv',out);print(now(),block,[(r['id'],r['call'],r['top_LWR'],r['margin'])for r in out if r['omitted']],flush=True)
 return out
with ft.ThreadPoolExecutor(max_workers=min(len(os.sched_getaffinity(0))//2,8))as pool:out=sum(list(pool.map(run,blocks)),[])
tab('votes.tsv',out)
rr=[]
for k in [*q,*ref]:
 a=[i for i in out if i['id']==k];assert len(a)==(1 if k in ref else len(blocks))
 rr.append(dict(id=k,omitted=k in ref,n=len(a),CA_edge=sum(i['call']=='C'for i in a),hyd_edge=sum(i['call']=='H'for i in a),ambiguous=sum(i['call']=='U'for i in a),hyd_top=sum(i['hydro']for i in a),min_margin=min(i['margin']for i in a),max_margin=max(i['margin']for i in a)))
tab('stability.tsv',rr)
put('JACKKNIFE.json',dict(utc=now(),fits=len(blocks),n=len(rr),observations=len(out)))
