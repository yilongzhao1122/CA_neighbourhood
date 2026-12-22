from base import *
import io
from Bio import Phylo
from Bio.SeqIO.FastaIO import SimpleFastaParser
D=B/'gamma_branch';D.mkdir(exist_ok=True);os.chdir(D)
refs={};seq=dict(fasta(H/'EVIDENCE_UNIQUE.faa'));status={}
for i,r in enumerate(rows(G/'panel.tsv')):
 k='R%02d'%i;s=seq[r['sha256']]
 refs[k]=s[:210] if len(s)>400 and k!='R09' else s
 status[k]=dict(id=k,key=r['key'],group=r['group'],length_used=len(refs[k]),sha256=r['sha256'])
tab('panel.tsv',status.values())
def run(cmd):
 cmd=list(map(str,cmd))
 with open('command.log','a')as f:
  print(now(),cmd,file=f,flush=True);subprocess.run(cmd,stdout=f,stderr=f,check=True)
def align(inp):
 Path('block.faa').write_text(''.join('>'+k+'\n'+s+'\n'for k,s in inp))
 run(['__CA_ENVIRONMENTS__/annot-test/bin/hmmalign','--outformat','A2M','-o','block.a2m',S/'models/NF040597.hmm','block.faa'])
 with open('block.a2m')as fp:res={k:re.sub('[a-z.]','',s)for k,s in SimpleFastaParser(fp)}
 assert all(len(x)==248 for x in res.values());return res
if not Path('ref.afa').exists():
 ref=align(refs.items());cols=[j for j in range(248)if sum(s[j]!='-'for s in ref.values())>=12]
 put('columns.json',cols)
 with open('ref.afa','w') as f:
  for k,s in ref.items():f.write('>'+k+'\n'+''.join(s[i]for i in cols)+'\n')
cols=json.load(open('columns.json'));assert len(cols)>=80,len(cols)
if not Path('ref.afa.treefile').exists():run([O/'tools/iqtree-2.4.0-Linux-intel/bin/iqtree2','-s','ref.afa','-m','LG+G4','-T','2','-seed','42','-alrt','1000'])
print('columns',len(cols),'tree',Path('ref.afa.treefile').read_text(),flush=True)
if not Path('queries.afa').exists():
 ends={r['aa_sha256']:(int(r['aa_start'])-1,int(r['aa_end']))for r in rows(B/'structure_map.tsv')if r['lane']=='gamma'}
 data=[(k,s[ends[k][0]:ends[k][1]])for k,s in fasta(B/'gamma_selected.faa')]
 with open('query.tmp','w')as f,open('excluded.tsv','w')as out:
  out.write('aa_sha256\taligned_residues\n')
  for i in range(0,len(data),2000):
   for k,s in align(data[i:i+2000]).items():
    a=''.join(s[t]for t in cols);n=len(a.replace('-',''))
    if n>=.6*len(cols):f.write('>'+k+'\n'+a+'\n')
    else:out.write(k+'\t'+str(n)+'\n')
 os.replace('query.tmp','queries.afa')
spec=next(u.split(' -m "')[1].split('"')[0]for u in Path('ref.afa.iqtree').read_text().splitlines() if u.startswith('--alisim ')and ' -m "'in u)
print(now(),spec,flush=True)
dest=D/'epa';dest.mkdir(exist_ok=True)
if not (dest/'epa_result.jplace').exists():run([O/'tools/epa-ng-env/bin/epa-ng','--ref-msa','ref.afa','--tree','ref.afa.treefile','--query','queries.afa','--model',spec,'--threads','3','--outdir',dest,'--no-heur','--no-pre-mask','--filter-min-lwr','0','--filter-max','100','--precision','10'])
raw=json.load(open(dest/'epa_result.jplace'))
tr=Phylo.read(io.StringIO(re.sub(r'\{(\d+)\}',r'[edge=\1]',raw['tree'])),'newick')
leaves={x.name for x in tr.get_terminals()};assert leaves==set(refs)
edges={}
for node in tr.find_clades():
 m=re.search('edge=([0-9]+)',node.comment or '')
 if not m:continue
 side={x.name for x in node.get_terminals()}
 if len(side)>len(leaves)/2:side=leaves-side
 labels={status[x]['group']for x in side}
 name='mixed_or_other'
 if labels<={'hydration','training'}:name='hydration_or_training'
 if labels=={'not_detected'}:name='conditional_non_detection'
 if labels=={'transferase'}:name='transferase'
 if labels<={'MS_activity','assembly','exchange_near_blank','fragment_abstract'}:name='scaffold_or_other_assay'
 edges[int(m[1])]=dict(edge=int(m[1]),shorter_side='|'.join(sorted(side)),ref_labels='|'.join(sorted(labels)),reference_side=name,SH_aLRT=node.confidence)
tab('edges.tsv',edges.values());idx=raw['fields'].index('edge_num');wi=raw['fields'].index('like_weight_ratio')
def placements():
 for p in raw['placements']:
  opts=p['p'];assert abs(sum(v[wi]for v in opts)-1)<.001
  top=max(opts,key=lambda v:v[wi])
  for key in p.get('n',[z[0]for z in p.get('nm',[])]):
   yield dict(aa_sha256=key,edge=top[idx],LWR=top[wi],diagnostic_side=edges[top[idx]]['reference_side'] if top[wi]>=.70 else 'low_weight')
tab('placement.tsv',placements())
assert sum(1 for _ in rows('placement.tsv'))+sum(1 for _ in rows('excluded.tsv'))==91685
print(now(),'complete')

