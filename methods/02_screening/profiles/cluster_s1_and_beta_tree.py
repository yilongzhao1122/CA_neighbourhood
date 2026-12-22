"""Specified 50%-identity anchor subgroups and reference-seeded beta tree."""
from pathlib import Path
import csv
from Bio.SeqIO.FastaIO import SimpleFastaParser
import datetime,json,os,psutil,subprocess
O=Path('__CA_WORK__')
D=O/'s1_anchors';MM='__CA_ENVIRONMENTS__/annot-test/bin/mmseqs';MAFFT='__CA_ENVIRONMENTS__/ca-hmm/bin/mafft'
now=lambda:datetime.datetime.now(datetime.timezone.utc).isoformat()

def atomic(p,obj):
 t=p.with_suffix(p.suffix+'.pending');t.write_text(json.dumps(obj,indent=2)+'\n');os.replace(t,p)

def run(cmd,log,stdout=None):
 with (D/'S1_COMMANDS.jsonl').open('a') as f:f.write(json.dumps({'utc':now(),'command':cmd})+'\n')
 with log.open('w') as err:
  if stdout:
   with stdout.open('w') as out:subprocess.run(cmd,stdout=out,stderr=err,check=True)
  else:subprocess.run(cmd,stdout=err,stderr=err,check=True)

def main():
 assert (D/'HMM_FILTER_SUMMARY.json').exists()
 assert not (D/'BETA_TREE_COMPUTATION.json').exists(),'reuse completed tree'
 cpus=sorted(os.sched_getaffinity(0));n=len(cpus);load=os.getloadavg();fallback=load[1]>n and load[2]>n and psutil.swap_memory().percent>0
 budget=min(512,int((.75 if fallback else .9)*n));os.sched_setaffinity(0,cpus[:budget])
 reserve=max(.05*psutil.virtual_memory().total,32*1024**3);assert psutil.virtual_memory().available>reserve+16*1024**3
 C=D/'subgroups';C.mkdir(exist_ok=True);done=[]
 for cl in ['alpha','beta_combined','DabA','gamma','iota_COG4337','theta_LCIB']:
  inp=D/'class_AA'/(cl+'.faa');prefix=C/cl;handle=C/(cl+'.json')
  if handle.exists():done.append(json.loads(handle.read_text()));continue
  assert inp.exists() and inp.stat().st_size
  scratch=O/'tmp'/('s1_cluster_'+cl)
  cmd=[MM,'easy-cluster',str(inp),str(prefix),str(scratch),'--min-seq-id','0.5','-c','0.8','--threads',str(budget),'--remove-tmp-files','1']
  run(cmd,C/(cl+'.log'))
  with (C/(cl+'_cluster.tsv')).open() as f:members=sum(1 for _ in f)
  with (C/(cl+'_rep_seq.fasta')).open() as f:reps=sum(l.startswith('>') for l in f)
  rec={'class':cl,'member_AA':members,'subgroups':reps,'command':cmd,'coverage_mode':'MMseqs default bidirectional coverage; -c0.8, minseqid0.5','utc':now()}
  atomic(handle,rec);done.append(rec);atomic(D/'SUBGROUP_PROGRESS.json',{'utc':now(),'completed':done,'CPU_budget':budget})
 atomic(D/'SUBGROUP_SUMMARY.json',{'utc':now(),'classes':done,'beta_CsoSCA':'PF00484 and PF20686 AA clustered together; original model subgroup retained as separate control stratum','CPU_budget':budget})
 tree=D/'beta_tree';tree.mkdir(exist_ok=True)
 inp=tree/'beta_representatives_and_experimental_refs.faa'
 # Use the CA domain for phylogeny, not unrelated full-protein domains or
 # terminal arms. Subgroup clustering above deliberately retains full AA.
 best={r['aa_sha256']:r for r in csv.DictReader((D/'AA_best_model_hits.tsv').open(),delimiter='\t') if r['model'] in ['PF00484','PF20686']}
 with inp.open('w') as out:
  with (C/'beta_combined_rep_seq.fasta').open() as f:
   for ident,seq in SimpleFastaParser(f):
    ident=ident.split()[0];x=best[ident];out.write('>'+ident+'\n'+seq[int(x['env_from'])-1:int(x['env_to'])]+'\n')
  refs=[]
  for p in [D/'reference_tree_CA_positive.faa',D/'reference_hydrolases/experimental_hydrolases.faa']:
   with p.open() as f:refs.extend((ident.split()[0],seq) for ident,seq in SimpleFastaParser(f))
  # --trim removes unaligned terminal residues relative to each appropriate
  # reference HMM while retaining internal insertions; no new score threshold.
  for model in ['PF00484','PF20686']:
   source=tree/(model+'_references.faa');selected=[(i,s) for i,s in refs if ('CsoSCA' in i)==(model=='PF20686')]
   source.write_text(''.join('>'+i+'\n'+s+'\n' for i,s in selected));trimmed=source.with_suffix('.trimmed.afa')
   cmd=['__CA_ENVIRONMENTS__/annot-test/bin/hmmalign','--trim','--outformat','afa','-o',str(trimmed),str(D/'models'/(model+'.hmm')),str(source)]
   run(cmd,tree/(model+'_trim.log'))
   with trimmed.open() as f:
    for ident,seq in SimpleFastaParser(f):out.write('>'+ident.split()[0]+'\n'+seq.replace('-','').replace('.','').upper()+'\n')
 aln=tree/'beta_refs_mafft.faa';mafft_done=tree/'MAFFT_DONE.json'
 if not mafft_done.exists():
  cmd=[MAFFT,'--auto','--thread',str(budget),str(inp)];run(cmd,tree/'mafft.log',aln);atomic(mafft_done,{'command':cmd,'utc':now()})
 tools=json.loads((O/'tools/TOOLS.json').read_text())
 # TOOLS.json records the verified official binary without altering a shared env.
 iq=next(p for p in (O/'tools').rglob('iqtree2') if p.is_file() and os.access(p,os.X_OK))
 # IQ-TREE warned of too many threads at 384; no speed comparison was measured.
 # Use a data-sized team within the common budget, without the serial AUTO
 # benchmarking pass. This changes scheduling only, not the scientific model.
 tree_threads=min(budget,64)
 prefix=tree/'beta_LG_G4';cmd=[str(iq),'-s',str(aln),'-m','LG+G4','-B','1000','-T',str(tree_threads),'--seed','42','--prefix',str(prefix)]
 # IQ-TREE resumes its native checkpoint if a real interrupted run needs recovery.
 run(cmd,tree/'iqtree_driver.log')
 with inp.open() as f:nseq=sum(l.startswith('>') for l in f)
 atomic(D/'BETA_TREE_COMPUTATION.json',{'utc':now(),'leaf_sequences':nseq,'alignment':str(aln),'tree':str(prefix)+'.treefile','bootstrap_tree':str(prefix)+'.contree',
  'IQtree_command':cmd,'model':'LG+G4','UFBoot_replicates':1000,'references':{'CA':4,'CS2':3,'COS':3},'CPU_budget':budget,'IQtree_threads':tree_threads,'shared_fallback':fallback,
  'tree_sequence_scope':'representative admitted CA domain envelopes; references hmmalign --trim; full AA retained for MMseqs subgroups',
  'hydrolase_branch_assignment_and_step_QA_or_gate_complete':False})
 print(json.dumps({'subgroup_summary':done,'tree_leaves':nseq}),flush=True)

if __name__=='__main__':main()
