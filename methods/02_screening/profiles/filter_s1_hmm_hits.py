"""Coverage/ligand screening, then recover environmental loci from reused windows.

This is S1 processing, not the independent step QA. Hydrolase-tree classification
and within-class subgroups must still precede the S1 gate.
"""
from pathlib import Path
from collections import defaultdict,Counter
from concurrent.futures import ProcessPoolExecutor,as_completed
from Bio import AlignIO
from Bio.SeqIO.FastaIO import SimpleFastaParser
import csv,datetime,json,math,os,psutil,resource,subprocess,sys
O=Path('__CA_WORK__')
D=O/'s1_anchors';T=O/'tmp/s1_ligands';H='__CA_ENVIRONMENTS__/annot-test/bin/hmmalign'
now=lambda:datetime.datetime.now(datetime.timezone.utc).isoformat()

def atomic(p,obj):
 t=p.with_suffix(p.suffix+'.pending');t.write_text(json.dumps(obj,indent=2)+'\n');os.replace(t,p)

def batch(job):
 model,index,items,profile,rule=job
 fa=T/(model+'_'+str(index)+'.faa');sto=fa.with_suffix('.sto')
 fa.write_text(''.join('>'+x['hit_id']+'\n'+x['sequence']+'\n' for x in items))
 with fa.with_suffix('.log').open('w') as log:subprocess.run([H,'--outformat','Stockholm','-o',str(sto),profile,str(fa)],stdout=log,stderr=log,check=True)
 aln=AlignIO.read(sto,'stockholm');rf=aln.column_annotations['reference_annotation'];columns={};state=0
 for i,c in enumerate(rf):
  if c not in '.- ':state+=1;columns[state]=i
 rows={x['hit_id']:x for x in items};out=[]
 for rec in aln:
  x=rows[rec.id];seq=str(rec.seq)
  def check(sites):
   observed=''.join(seq[columns[a['HMM_match_state']]].upper().replace('.','-') for a in sites)
   expected=''.join(a['expected_AA'] for a in sites)
   if observed==expected:status='retained'
   elif any(not(x['hmm_from']<=a['HMM_match_state']<=x['hmm_to']) for a in sites):status='unresolved_outside_hit_alignment'
   elif '-' in observed:status='incomplete_deletion'
   else:status='incomplete_substitution'
   return observed,status
  ligand,ls=check(rule['ligands']);dyad,ds=check(rule['Asp_Arg_dyad']) if rule['Asp_Arg_dyad'] else ('','not_applicable')
  out.append({k:v for k,v in x.items() if k!='sequence'}|{'ligand_observed':ligand,'ligand_status':ls,'dyad_observed':dyad,'dyad_status':ds})
 fa.unlink();sto.unlink();fa.with_suffix('.log').unlink()
 return out

def main():
 assert (D/'HMM_SCAN_SUMMARY.json').exists()
 assert not (D/'HMM_FILTER_SUMMARY.json').exists(),'reuse processed hits'
 T.mkdir(parents=True,exist_ok=True)
 models=json.loads((D/'MODEL_PREPARATION.json').read_text())['models'];rules=json.loads((D/'REFERENCE_LIGAND_MAP.json').read_text())
 affinity=sorted(os.sched_getaffinity(0));n=len(affinity);load=os.getloadavg();fallback=load[1]>n and load[2]>n and psutil.swap_memory().percent>0
 budget=min(512,int((.75 if fallback else .9)*n));os.sched_setaffinity(0,affinity[:budget]);workers=min(64,budget-4)
 reserve=max(int(.05*psutil.virtual_memory().total),32*1024**3);assert psutil.virtual_memory().available>reserve+2*1024**3
 selected=defaultdict(list);all_rows=[];coverage_counts={}
 for m in models:
  name=m['model'];total=0;retained=0
  with (D/'raw_hmmsearch'/(name+'.domtblout')).open() as f:
   for l in f:
    if l.startswith('#') or not l.strip():continue
    a=l.split();total+=1;coverage=(int(a[16])-int(a[15])+1)/int(a[5])
    if coverage<.6:continue
    retained+=1
    row={'aa_sha256':a[0],'model':name,'CA_class':m['class'],'hit_id':name+'__'+a[0]+'__'+a[9],
     'protein_length':int(a[2]),'HMM_length':int(a[5]),'sequence_score':float(a[7]),'domain_score':float(a[13]),
     'domain_i_Evalue':float(a[12]),'HMM_coverage':coverage,'hmm_from':int(a[15]),'hmm_to':int(a[16]),
     'ali_from':int(a[17]),'ali_to':int(a[18]),'env_from':int(a[19]),'env_to':int(a[20])}
    selected[a[0]].append(row)
  coverage_counts[name]={'raw_domains':total,'coverage_ge_0_6_domains':retained}
 atomic(D/'HMM_FILTER_PROGRESS.json',{'utc':now(),'stage':'recover_AA_for_coverage_pass_hits','counts':coverage_counts,'AA_count':len(selected)})
 sequences={}
 with (D/'broad_environment_unique.faa').open() as f:
  for key,seq in SimpleFastaParser(f):
   if key in selected:sequences[key]=seq
 assert len(sequences)==len(selected)
 bymodel=defaultdict(list)
 for sha,rows in selected.items():
  seq=sequences[sha]
  for x in rows:
   assert len(seq)==x['protein_length']
   if x['model'] in rules:bymodel[x['model']].append(x|{'sequence':seq[x['env_from']-1:x['env_to']]})
   else:all_rows.append(x|{'ligand_observed':'','ligand_status':'not_gated_by_task','dyad_observed':'','dyad_status':'not_gated_by_task'})
 jobs=[]
 for m in models:
  items=bymodel[m['model']]
  for start in range(0,len(items),500):jobs.append((m['model'],start//500,items[start:start+500],m['path'],rules[m['model']]))
 with ProcessPoolExecutor(max_workers=workers) as pool:
  futs=[pool.submit(batch,j) for j in jobs]
  for i,f in enumerate(as_completed(futs),1):
   all_rows.extend(f.result())
   if i%20==0 or i==len(futs):atomic(D/'HMM_FILTER_PROGRESS.json',{'utc':now(),'stage':'hmmalign_ligands','completed_batches':i,'batches':len(jobs),'workers':workers})
 fields=list(all_rows[0]);all_rows.sort(key=lambda x:(x['model'],x['aa_sha256'],x['hit_id']))
 domainpath=D/'coverage_and_ligand_domains.tsv'
 with domainpath.open('w') as f:
  w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(all_rows)
 # Keep a whole protein if any admitted domain retains all stated ligands.
 best={}
 for x in all_rows:
  key=(x['aa_sha256'],x['model']);rank=(x['ligand_status'] in ['retained','not_gated_by_task'],x['domain_score'],x['HMM_coverage'])
  if key not in best or rank>best[key][0]:best[key]=(rank,x)
 bestrows=[x[1] for x in best.values()];bestpath=D/'AA_best_model_hits.tsv'
 with bestpath.open('w') as f:
  w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(bestrows)
 sys.path.insert(0,'__CA_REFERENCES__/CA8_PUBLIC_THRESHOLD_AUDIT_20261206/dependencies');import duckdb
 soft,hard=resource.getrlimit(resource.RLIMIT_NOFILE)
 if soft<65536:resource.setrlimit(resource.RLIMIT_NOFILE,(min(65536,hard),hard))
 con=duckdb.connect();con.execute('SET threads='+str(budget));con.execute("SET memory_limit='128GiB'")
 paths=[r['broad_locus_parquet'] for r in csv.DictReader((D/'ENVIRONMENT_INPUT_SOURCES.tsv').open(),delimiter='\t')]
 con.read_parquet(paths,filename=True).create_view('broad_loci');con.read_csv(str(bestpath),delimiter='\t',header=True).create_view('aa_hits')
 # Partial stays locus-specific even when the sequence has a complete representative.
 con.execute('''CREATE TABLE provisional_loci AS SELECT b.*,h.* EXCLUDE(aa_sha256,protein_length),
 CASE WHEN h.ligand_status NOT IN ('retained','not_gated_by_task') THEN 'ligand_incomplete_or_unresolved'
      WHEN b.partial<>'00' THEN 'partial_recall' ELSE 'pre_tree_strict' END provisional_tier
 FROM broad_loci b JOIN aa_hits h USING(aa_sha256)''')
 dest=str(D/'pre_tree_anchor_loci.parquet').replace("'","''");con.execute("COPY provisional_loci TO '"+dest+"' (FORMAT PARQUET,COMPRESSION ZSTD)")
 aa_byclass=defaultdict(set)
 for cl,sha in con.execute("SELECT DISTINCT CA_class,aa_sha256 FROM provisional_loci WHERE provisional_tier='pre_tree_strict'").fetchall():aa_byclass[cl].add(sha)
 seqdir=D/'class_AA';seqdir.mkdir(exist_ok=True)
 for cl,shas in aa_byclass.items():
  with (seqdir/(cl+'.faa')).open('w') as f:
   for sha in sorted(shas):f.write('>'+sha+'\n'+sequences[sha]+'\n')
 with (seqdir/'beta_combined.faa').open('w') as f:
  for sha in sorted(aa_byclass['beta']|aa_byclass['beta_CsoSCA']):f.write('>'+sha+'\n'+sequences[sha]+'\n')
 # Include all coverage-admitted sequences for the independent S1 QA and audit.
 with (D/'coverage_pass_AA.faa').open('w') as f:
  for sha,seq in sorted(sequences.items()):f.write('>'+sha+'\n'+seq+'\n')
 counts=con.execute('SELECT CA_class,provisional_tier,count(*),count(DISTINCT aa_sha256),count(DISTINCT mag_key) FROM provisional_loci GROUP BY ALL ORDER BY 1,2').fetchall()
 result={'utc':now(),'native_domain_and_coverage_counts':coverage_counts,'coverage_admitted_unique_AA':len(sequences),'domain_rows':len(all_rows),'unique_AA_model_rows':len(bestrows),
  'provisional_counts_columns':['CA_class','provisional_tier','loci','unique_AA','MAGs'],'provisional_counts':counts,
  'ligand_reference_map':str(D/'REFERENCE_LIGAND_MAP.json'),'domain_boundary_method':'align each HMM-hit envelope, evaluate only RF match states; any ligand-complete admitted domain can retain protein',
  'CPU_budget':budget,'ligand_workers':workers,'shared_fallback':fallback,'hydrolase_exclusion_subgroups_step_QA_or_S1_gate_complete':False}
 atomic(D/'HMM_FILTER_SUMMARY.json',result);print(json.dumps(result),flush=True)

if __name__=='__main__':main()
