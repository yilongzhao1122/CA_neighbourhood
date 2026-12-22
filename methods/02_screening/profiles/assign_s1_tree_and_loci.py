"""Project beta hydrolase reference clades onto anchor loci; no novel contexts."""
from pathlib import Path
from Bio import Phylo
import csv,datetime,json,sys
O=Path('__CA_WORK__');D=O/'s1_anchors'
now=lambda:datetime.datetime.now(datetime.timezone.utc).isoformat()

def supported_branches():
 summary=D/'BETA_BRANCH_ADJUDICATION.json'
 if summary.exists():
  old=json.loads(summary.read_text());return old['negative_representatives'],old['ambiguous_representatives'],old['branches']
 info=json.loads((D/'BETA_TREE_COMPUTATION.json').read_text());assert info['method_amendment']=='v2_route_B'
 tree=Phylo.read(info['tree'],'newick');leaves={t.name for t in tree.get_terminals()}
 ca={n for n in leaves if n.startswith('CAref_')};hyd={n for n in leaves if n.startswith(('CS2_','COS_'))};assert len(ca)==4 and len(hyd)==6
 # Preserve unrooted-edge support by bipartition before placing the CA root.
 support={}
 for node in tree.get_nonterminals():
  subset=frozenset(t.name for t in node.get_terminals())
  if node.confidence is not None and 0<=float(node.confidence)<=100:
   support[subset]=float(node.confidence);support[frozenset(leaves-subset)]=float(node.confidence)
 tree.root_with_outgroup('CAref_PSCA');desc={n:{t.name for t in n.get_terminals()} for n in tree.find_clades()}
 parent={child:n for n in tree.find_clades() for child in n.clades}
 pure={n for n,s in desc.items() if hyd&s and not ca&s and not n.is_terminal()}
 negative={};ambiguous={};branches=[];covered=set()
 for node in tree.find_clades(order='preorder'):
  if node not in pure:continue
  subset=desc[node];value=support.get(frozenset(subset))
  if value is None or value<80 or subset<=covered:continue
  refs=sorted(hyd&subset);labels=sorted({r.split('_',1)[0] for r in refs})
  for name in subset:
   if len(name)==64:negative[name]=labels
  covered|=subset;branches.append({'reference_functions':labels,'references':refs,'SH_aLRT_support':value,'representatives':sorted(n for n in subset if len(n)==64),'CA_reference_overlap':[]})
 # Unsupported CA-free hydrolase neighborhoods remain uncertain, not negatives.
 for node in pure:
  if parent.get(node) in pure:continue
  labels=sorted({n.split('_',1)[0] for n in hyd&desc[node]})
  for name in desc[node]:
   if len(name)==64 and name not in negative:ambiguous[name]=labels
 with (D/'beta_tree/hydrolase_representative_assignments.tsv').open('w') as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['representative_AA','hydrolase_reference_branch','assignment_status'])
  w.writerows((n,'+'.join(negative.get(n,ambiguous.get(n,[]))),'hydrolase_negative' if n in negative else 'hydrolase_ambiguous') for n in sorted(set(negative)|set(ambiguous)))
 result={'utc':now(),'method':'v2_route_B','tree':info['tree'],'negative_representatives':negative,'ambiguous_representatives':ambiguous,'branches':branches,
  'negative_representative_count':len(negative),'ambiguous_representative_count':len(ambiguous),
  'predeclared_rule':'maximal SH-aLRT>=80 clades containing experimentally verified CS2/COS landmarks and no CA landmark; weaker representatives within maximal CA-free hydrolase neighborhoods remain ambiguous',
  'interpretation_limit':'reference clades are computational transfer, not individual substrate assays; no branch containing a CA reference is excluded'}
 summary.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n');return negative,ambiguous,branches

def main():
 assert (D/'BETA_TREE_COMPUTATION.json').exists()
 negative,ambiguous,branches=supported_branches()
 if '--branch-only' in sys.argv:
  print(json.dumps({'negative_representatives':len(negative),'hydrolase_ambiguous_representatives':len(ambiguous),'method':json.loads((D/'BETA_TREE_COMPUTATION.json').read_text())['method_amendment']}),flush=True);return
 assert not (D/'TREE_LOCUS_SUMMARY.json').exists(),'reuse assigned loci'
 gamma=json.loads((D/'gamma_supplement/INTEGRATED.json').read_text())
 mapping=[]
 for cl in ['alpha','beta_combined','DabA','gamma','iota_COG4337','theta_LCIB']:
  source=Path(gamma['gamma_cluster_tsv']) if cl=='gamma' else D/'subgroups'/(cl+'_cluster.tsv')
  with source.open() as f:
   for line in f:
    rep,member=line.rstrip().split('\t');mapping.append((member,'beta' if cl=='beta_combined' else cl,cl+'_50pct_'+rep,rep,'+'.join(negative.get(rep,[])) if cl=='beta_combined' else '',cl=='beta_combined' and rep in ambiguous))
 mp=D/'AA_subgroup_assignment.tsv'
 with mp.open('w') as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['aa_sha256','class_for_clustering','CA_subgroup','subgroup_representative_AA','hydrolase_reference_branch','hydrolase_ambiguous']);w.writerows(mapping)
 sys.path.insert(0,'__CA_REFERENCES__/CA8_PUBLIC_THRESHOLD_AUDIT_20261206/dependencies');import duckdb
 duckdb.default_connection().execute('SET threads=1')
 c=duckdb.connect(config={'threads':64});c.execute("SET memory_limit='32GiB'")
 c.read_csv(str(mp),delimiter='\t',header=True,all_varchar=True).create_view('sg')
 c.execute('''CREATE TABLE anchors AS SELECT p.* EXCLUDE(CA_class),
 CASE WHEN p.CA_class='beta_CsoSCA' THEN 'beta' ELSE p.CA_class END CA_class,
 p.CA_class CA_model_subclass,p.model='PF20686' CsoSCA_control_stratum,s.CA_subgroup,s.subgroup_representative_AA,s.hydrolase_reference_branch,
 CASE WHEN coalesce(s.hydrolase_reference_branch,'')<>'' THEN 'hydrolase_negative'
      WHEN coalesce(try_cast(s.hydrolase_ambiguous AS BOOLEAN),false) THEN 'hydrolase_ambiguous'
      WHEN p.provisional_tier='pre_tree_strict' THEN 'strict_main'
      ELSE p.provisional_tier END anchor_tier
 FROM read_parquet(?) p LEFT JOIN sg s ON p.aa_sha256=s.aa_sha256 AND s.class_for_clustering=CASE WHEN p.CA_class IN ('beta','beta_CsoSCA') THEN 'beta' ELSE p.CA_class END''',[gamma['pre_tree_loci']])
 c.execute('COPY anchors TO ? (FORMAT PARQUET,COMPRESSION ZSTD)',[str(D/'s1_anchor_layers.parquet')])
 c.execute("COPY anchors TO ? (FORMAT CSV,DELIMITER '\t',HEADER true)",[str(D/'s1_anchor_layers.tsv')])
 counts=c.execute('SELECT CA_class,CA_model_subclass,anchor_tier,count(*),count(DISTINCT mag_key) FROM anchors GROUP BY ALL ORDER BY 1,2,3').fetchall()
 c.read_csv(str(O.parent/'01_anchor_registry/full_release_ORF_source_registry_v1/MAG_ORF_source_registry.tsv'),delimiter='\t',header=True,all_varchar=True).create_view('source_registry')
 c.execute("CREATE VIEW environment AS SELECT mag_key FROM source_registry WHERE old_scope='include'")
 summary=c.execute("WITH n AS (SELECT mag_key,count(DISTINCT query_id) x FROM anchors WHERE anchor_tier='strict_main' GROUP BY 1) SELECT count(*),count(n.mag_key),median(coalesce(x,0)),avg(coalesce(x,0)),max(coalesce(x,0)) FROM environment e LEFT JOIN n USING(mag_key)").fetchone()
 bearing=c.execute("SELECT median(x) FROM (SELECT mag_key,count(DISTINCT query_id) x FROM anchors WHERE anchor_tier='strict_main' GROUP BY 1)").fetchone()[0]
 gate=(summary[2]<=15 and bearing<=15)
 result={'utc':now(),'layer_count_columns':['CA_class','CA_model_subclass','anchor_tier','loci','MAGs'],'layer_counts':counts,'environment_MAGs':summary[0],'MAGs_with_strict_CA':summary[1],
  'median_strict_CA_loci_all_environment_MAGs_including_zeros':summary[2],'mean_strict_CA_loci_all_environment_MAGs_including_zeros':summary[3],
  'max_strict_CA_loci_per_environment_MAG':summary[4],'median_strict_CA_loci_CA_bearing_MAGs':bearing,'median_numerical_gate_both_denominators_pass':gate,
  'hydrolase_reference_branches':branches,'tree_excluded_representative_AA':len(negative),'hydrolase_ambiguous_representative_AA':len(ambiguous),
  'hydrolase_assignment_counts':c.execute("SELECT anchor_tier,count(DISTINCT locus_id),count(DISTINCT mag_key) FROM anchors WHERE anchor_tier IN ('hydrolase_negative','hydrolase_ambiguous') GROUP BY 1").fetchall(),
  'hydrolase_assignment_count_columns':['anchor_tier','distinct_loci','distinct_MAGs'],
  'hydrolase_assignment_counts_scope':'all evidence layers mapped to classified strict-AA representatives; not all were formerly strict_main',
  'hydrolase_removed_from_provisional_strict_counts':c.execute("SELECT anchor_tier,count(DISTINCT locus_id),count(DISTINCT mag_key) FROM anchors WHERE provisional_tier='pre_tree_strict' AND anchor_tier IN ('hydrolase_negative','hydrolase_ambiguous') GROUP BY 1").fetchall(),
  'method_amendment':json.loads((D/'BETA_TREE_COMPUTATION.json').read_text())['method_amendment'],'gamma_supplement':gamma,'method_limitations':['CA ligand retention does not establish enzyme activity','route A uses best placement LWR>=0.7 in CA-free experimental hydrolase subtree; individual substrates unassayed','weak hydrolase boundaries remain ambiguous outside main statistics','only provisional complete ligand-passing AA clustered; unassigned recall layers remain unclustered'],
  'independent_QA_and_step_acceptance_complete':False}
 (D/'TREE_LOCUS_SUMMARY.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result),flush=True)

if __name__=='__main__':main()
