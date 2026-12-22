from pathlib import Path
import os,sys,json,csv,time,hashlib,datetime,collections,re,subprocess,glob
B=Path(__file__).resolve().parents[1]; M=B.parent; O=M.parent; A=O.parent/'01_anchor_registry'; S=O/'s1_anchors'; W=O/'s2_mags/targeted_taxonomy/analysis_input_r226'; R=Path('__CA_REFERENCES__/CA8_FULL_MAG_RESURVEY_20261202')
P=M/'public_evidence_20261214'; V2=M/'anchor_v2'; H=V2/'handoff'; D=V2/'deliverables'; HY=R.parent/'CA_Hydration_Pairs_20261128'; G=M/'gamma_assay_comparison_20261214'; T=M/'beta_reference_extension_20261214'
J=B;B=M/'anchor_v3';C=B/'context';F=C/'s3_families';A3=B/'deliverables';Z=B/'independent_checks_20261215';Y=J/'history';I=J/'inputs';X=J/'results'
os.chdir(J)
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def put(path,data):
 f=Path(path); tmp=f.with_suffix(f.suffix+'.tmp');tmp.write_text(json.dumps(data,ensure_ascii=False,indent=2,default=str)+'\n');tmp.replace(f)
def rows(p):
 with open(p,encoding='utf-8-sig',newline='') as f:yield from csv.DictReader(f,delimiter='\t')
def tab(p,data,fields=None):
 data=iter(data);d=next(data,None);fields=fields or list(d)
 with open(p,'w') as f:
  w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n');w.writeheader()
  if d:w.writerow(d)
  w.writerows(data)
def guard():
 import psutil
 pol=json.load(open(O/'RESOURCE_POLICY.json')); cpus=set(os.sched_getaffinity(0))
 assert cpus<=set(pol['MAG_execution_CPU_affinity']) and not cpus.intersection(pol['CA_Competence_execution_CPU_affinity']) and len(cpus)<=min(pol['MAG_effective_simultaneous_CPU_cap'],96)
 m=psutil.virtual_memory()
 assert m.available>max(.05*m.total,32*2**30)+16*2**30 and os.getloadavg()[0]<.85*os.cpu_count()
 print(now(),sys.argv,(min(cpus),max(cpus)),os.getloadavg(),m.available,flush=True)
guard()
def db(n=1):
 sys.path.insert(0,str(R.parent/'CA8_PUBLIC_THRESHOLD_AUDIT_20261206/dependencies'))
 import duckdb
 duckdb.default_connection().execute("set threads=1")
 c=duckdb.connect(config={'threads':min(n,len(os.sched_getaffinity(0))),'memory_limit':'14GiB','temp_directory':str(J/'tmp'/str(os.getpid()))})
 c.execute('set preserve_insertion_order=false')
 return c
def dump(c,sql,name):
 ext='parquet, compression zstd' if name.endswith('parquet') else "csv,header,delimiter '\t'"
 c.execute(f"copy ({sql}) to '{name}.pending' (format {ext})")
 os.replace(name+'.pending',name)
def fasta(p):
 from Bio.SeqIO.FastaIO import SimpleFastaParser
 with open(p) as f:
  for h,s in SimpleFastaParser(f):yield h.split()[0],s.upper().rstrip('*')
def sha(s):return hashlib.sha256(s.encode()).hexdigest()
def tsv(p):return f"read_csv('{p}', header=true, delim='\t', all_varchar=true, quote='')"

