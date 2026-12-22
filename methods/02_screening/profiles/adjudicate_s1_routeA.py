"""Decode actual route-A placements and retain uncertainty; no activity claims."""
from pathlib import Path
from Bio import Phylo
from Bio.SeqIO.FastaIO import SimpleFastaParser
from io import StringIO
import collections,csv,datetime,json,math,re
O=Path('__CA_WORK__');D=O/'s1_anchors';A=D/'beta_tree/amendment_v2_routeA'
now=lambda:datetime.datetime.now(datetime.timezone.utc).isoformat()
def main():
 assert not (D/'BETA_BRANCH_ADJUDICATION.json').exists(),'reuse completed adjudication'
 cfg=json.loads((A/'PLACEMENT_COMMAND.json').read_text());raw=json.loads(Path(cfg['jplace']).read_text())
 tree=Phylo.read(StringIO(re.sub(r'\{(\d+)\}',r'[edge=\1]',raw['tree'])),'newick')
 leaves={t.name for t in tree.get_terminals()};ca={s for s in leaves if s.startswith('CAref_')};hyd={s for s in leaves if s.startswith(('CS2_','COS_'))}
 assert len(leaves)==10 and len(ca)==4 and len(hyd)==6
 edges={}
 for node in tree.find_clades():
  m=re.search(r'edge=(\d+)',node.comment or '')
  if not m:continue
  side={x.name for x in node.get_terminals()}
  if 'CAref_PSCA' in side:side=leaves-side
  edges[int(m[1])]={'oriented_reference_leaves':sorted(side),'hydrolase_only':bool(side&hyd) and not bool(side&ca),'hydrolase_references':sorted(side&hyd),'CA_references':sorted(side&ca),'UFBoot_support':node.confidence}
 fields=raw['fields'];ei=fields.index('edge_num');wi=fields.index('like_weight_ratio');calls={}
 for placement in raw['placements']:
  if 'nm' in placement:names=[v[0] for v in placement['nm']]
  else:names=placement['n'] if isinstance(placement['n'],list) else [placement['n']]
  options=placement['p'];assert options
  best=max(options,key=lambda v:float(v[wi]));w=float(best[wi]);edge=int(best[ei]);assert math.isfinite(w) and 0<=w<=1 and edge in edges
  assert abs(sum(float(v[wi]) for v in options)-1)<.0001,'retain all raw edge weights; no renormalization'
  labels=sorted({s.split('_',1)[0] for s in edges[edge]['hydrolase_references']})
  status='hydrolase_ambiguous' if w<.7 else ('hydrolase_negative' if edges[edge]['hydrolase_only'] else 'not_reference_hydrolase')
  for name in names:
   assert name not in calls
   calls[name]={'status':status,'best_edge':edge,'LWR':w,'hydrolase_reference_functions':labels,'best_edge_hydrolase_only':edges[edge]['hydrolase_only']}
 with (A/'query_domains.faa').open() as f:queryids={i.split()[0] for i,s in SimpleFastaParser(f)}
 empty=json.loads((A/'QUERY_ALIGNMENT.json').read_text())['zero_informative_overlap_queries']
 for name in empty:
  assert name not in calls;calls[name]={'status':'hydrolase_ambiguous','best_edge':None,'LWR':None,'hydrolase_reference_functions':[],'best_edge_hydrolase_only':None,'reason':'no_informative_reference_overlap'}
 assert set(calls)==queryids,'no representative silently omitted'
 neg={n:v['hydrolase_reference_functions'] for n,v in calls.items() if v['status']=='hydrolase_negative'}
 amb={n:v['hydrolase_reference_functions'] for n,v in calls.items() if v['status']=='hydrolase_ambiguous'}
 with (A/'representative_placements.tsv').open('w') as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['representative_AA','assignment_status','best_edge','LWR','hydrolase_reference_functions']);w.writerows((n,v['status'],v['best_edge'],v['LWR'],'+'.join(v['hydrolase_reference_functions'])) for n,v in sorted(calls.items()))
 with (D/'beta_tree/hydrolase_representative_assignments.tsv').open('w') as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['representative_AA','hydrolase_reference_branch','assignment_status']);w.writerows((n,'+'.join(v['hydrolase_reference_functions']),v['status']) for n,v in sorted(calls.items()) if v['status']!='not_reference_hydrolase')
 branches=[{'edge_num':k,**v,'representatives':[n for n,x in calls.items() if x['best_edge']==k and x['status']=='hydrolase_negative']} for k,v in edges.items() if v['hydrolase_only']]
 result={'utc':now(),'method':'v2_route_A','tree':str(A/'reference.treefile'),'jplace':cfg['jplace'],'negative_representatives':neg,'ambiguous_representatives':amb,'branches':branches,'negative_representative_count':len(neg),'ambiguous_representative_count':len(amb),'representative_assignment_counts':dict(collections.Counter(v['status'] for v in calls.values())),
 'predeclared_rule':'best single-edge LWR>=0.7 and edge within CA-free experimental CS2/COS reference subtree (edge bipartition oriented away from PSCA); all LWR<0.7 or unplaceable representatives ambiguous outside main; never sum hydrolase-edge weights',
 'interpretation_limit':'fixed small reference-domain tree with 85 columns; reference/function coverage and alignment uncertainty remain; no individual activity assay; high-LWR nonhydrolase placement is not experimental CA confirmation'}
 (D/'BETA_BRANCH_ADJUDICATION.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
 info={'utc':now(),'method_amendment':'v2_route_A','tree':str(A/'reference.treefile'),'bootstrap_tree':str(A/'reference.contree'),'alignment':str(A/'reference.trim.afa'),'jplace':cfg['jplace'],'model':'LG+I+G4','leaf_sequences':10,'placed_query_representatives':len(calls),'UFBoot_replicates':1000,'reference_alignment_columns':85,'references':{'CA':4,'CS2':3,'COS':3},'placement_command':cfg['command'],'reference_IQtree_command':json.loads((A/'reference_iqtree.DONE.json').read_text())['command'],'route_clock':json.loads((A/'ROUTE_STARTED.json').read_text()),'hydrolase_branch_assignment_and_step_QA_or_gate_complete':False}
 (D/'BETA_TREE_COMPUTATION.json').write_text(json.dumps(info,indent=2)+'\n');print(json.dumps(result['representative_assignment_counts']),flush=True)
if __name__=='__main__':main()
