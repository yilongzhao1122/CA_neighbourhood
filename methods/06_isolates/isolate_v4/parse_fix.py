from core import *
import traceback,io,zipfile,urllib.parse,fcntl,concurrent.futures as ft
q0=list(read('census/accepted.tsv'));Q=collections.defaultdict(list)
for r in q0:Q[r['batch']].append(r)
PR=load('inputs/prior.json')
def chk(t,m):
 if not t:raise ValueError(str(m))
def fasta(b):
 for s in b.split(b'>')[1:]:
  first,*ls=s.split(b'\n');name=first.split()[0].decode()
  yield name,first.decode(),b''.join(ls).replace(b'\r',b'').upper().rstrip(b'*')
def part(pos,n):
 # genomic start, lifted end, origin, exact intervals
 z=sorted(set(pos));start=z[0][0];end=z[-1][1];cross=False
 if len(z)>1 and start==1 and end==n:
  k=max(range(1,len(z)),key=lambda k:z[k][0]-z[k-1][1]);start=z[k][0];end=n+z[k-1][1];cross=True
 if end>n:cross=True
 return start,end,cross,','.join(str(a)+'..'+str(b)for a,b in z)
def pack(n):
 root=Path('downloads')/n
 if n=='prior':return None,{},None
 if n in ('mini','gzip','probe'):
  z=None;names={f.relative_to(root).as_posix()for f in root.rglob('*')if f.is_file()};raw=lambda a:(root/a).read_bytes()
 else:
  stamp=load(root/'PUSH.json')
  chk(sha(root/'set.zip')==stamp['sha256'],'transport')
  z=zipfile.ZipFile(root/'set.zip');names=set(z.namelist());raw=z.read
 checks={l.split(None,1)[1].strip().lstrip('*'):l.split()[0]for l in raw('md5sum.txt').decode().splitlines()if l.strip()}
 sums=[]
 def get(a):
  v=raw(a) if a in names else gzip.decompress(raw(a+'.gz'));m=hashlib.md5(v).hexdigest()
  if a in checks:chk(m==checks[a],('md5',m,a,checks[a]))
  sums.append(dict(file=a,bytes=len(v),md5=m,official=checks.get(a,''),sha256=hashlib.sha256(v).hexdigest()))
  return v
 get('ncbi_dataset/data/dataset_catalog.json')
 report={r['accession']:r for r in map(json.loads,get('ncbi_dataset/data/assembly_data_report.jsonl').splitlines())}
 return (get,names,checks,z),report,sums
def old(v,p):
 from Bio import SeqIO
 a=v['accession'];r=PR[a];report=Path(r['assembly_report'])
 sheets=[];files=[]
 for f in [report]+[Path(v) for v in r['source_GBFF_files']]:
  files.append(dict(file=str(f),bytes=f.stat().st_size,md5='',official='',sha256=sha(f)))
 for s in report.read_text().splitlines():
  if not s or s.startswith('#'):continue
  t=s.split('\t')
  sheets.append(dict(refseqAccession=t[6],genbankAccession=t[4],length=int(t[8]),assignedMoleculeLocationType=t[3],assemblyAccession=a,chrName=t[2]))
 seq={};items=[];top={};dates=set();raw=0;copies=0
 for file in r['source_GBFF_files']:
  for rec in SeqIO.parse(file,'genbank'):
   top[rec.id]=(len(rec),rec.annotations.get('topology','unknown'));dates.add(rec.annotations.get('date',''))
   for i,f in enumerate(rec.features):
    if f.type!='CDS':continue
    q=f.qualifiers
    get=lambda x:q.get(x,[''])[0]
    prot=get('protein_id');raw+=1
    if get('translation') and prot:
     s=get('translation').encode().upper().rstrip(b'*')
     chk(prot not in seq or seq[prot]==s,('prior duplicate',prot))
     copies+=int(prot in seq);seq[prot]=s
    locus=get('locus_tag');m=[(int(s.start)+1,int(s.end)) for s in f.location.parts]
    items.append((rec.id,str(i),locus,prot,get('gene'),get('product'),int(f.location.strand or 0),int('pseudo'in q or 'pseudogene'in q),int('partial'in q or bool(re.search('BeforePosition|AfterPosition',repr(f.location)))),m,get('exception')))
 return sheets,items,seq,top,'GBFF_prior '+','.join(sorted(dates)),raw,copies,files
def normal(v,p,src,report):
 a=v['accession'];pre='ncbi_dataset/data/'+a+'/';get,names,checks,z=src;meta=report[a]
 chk(meta['assemblyInfo']['assemblyLevel']=='Complete Genome','assembly level')
 chk(meta['assemblyInfo'].get('biosample',{}).get('accession')==v['biosample'],('biosample',a,v['biosample']))
 sheets=[json.loads(s)for s in get(pre+'sequence_report.jsonl').splitlines()]
 local=v['batch'].startswith('dna');top={};seq={};copies=0;ann='';pairs={}
 if local:
  fn=next(t for t in names if t.startswith(pre)and t.endswith('_genomic.fna'))
  dna=get(fn);g=p/'prediction'/a;g.mkdir(exist_ok=True,parents=True)
  fn0=g/'cds.gff';fn1=g/'calls.faa'
  for name,head,nt in fasta(dna):top[name]=(len(nt),'circular' if re.search(r'\[topology=circular\]',head,re.I)else 'unknown')
  cmd=['prodigal','-p','single','-g','11','-f','gff','-o',str(fn0),'-a',str(fn1),'-q']
  if not (g/'prediction.json').exists():
   z0=subprocess.run(cmd,input=dna,capture_output=True)
   atomic(g/'stderr',z0.stderr);z0.check_returncode()
   put(g/'prediction.json',dict(sha=hashlib.sha256(dna).hexdigest(),cmd=cmd,utc=now(),gff=sha(fn0),faa=sha(fn1)))
  ann='local_Prodigal_11';fa=fn1.read_bytes();gff=fn0.read_bytes()
 else:
  gff=get(pre+'genomic.gff');fa=get(pre+'protein.faa')
 for name,head,aa in fasta(fa):
  if local:pairs[head.split('ID=',1)[1].split(';',1)[0]]=name
  copies+=int(name in seq);chk(name not in seq or seq[name]==aa,('duplicate protein_id',name))
  seq[name]=aa
 features={};raw=0;build=''
 for row in gff.decode().splitlines():
  if row.startswith('#'):
   if row.startswith('##FASTA'):break
   if row.startswith('#!genome-build-accession'):build=row.split(':')[-1];chk(build==a,('assembly accession',build,a))
   if row.startswith('#!annotation-source'):ann=row.split(' ',1)[-1]
   if row.startswith('##sequence-region'):
    _,rep,b,e=row.split()[:4];top[rep]=(int(e),'unknown')
   continue
  if not row:continue
  t=row.split('\t',8)
  if len(t)!=9 or t[2]not in ('CDS','region'):continue
  rep=t[0];kind=t[2]
  attr=dict(k.split('=',1)for k in t[8].split(';') if '='in k)
  if kind=='region':
   if attr.get('Is_circular','').lower()=='true':top[rep]=(int(t[4]),'circular')
   elif attr.get('Is_circular','').lower()=='false':top[rep]=(int(t[4]),'linear')
   continue
  raw+=1;key=attr.get('ID',str(raw));prot=attr.get('protein_id','') if not local else pairs.get(key,'')
  strand={'+':1,'-':-1}.get(t[6],0)
  if (rep,key)not in features:
   gene=attr.get('gene','');label=urllib.parse.unquote(attr.get('product',''));locus=attr.get('locus_tag','')
   pseudo=int(attr.get('pseudo')=='true'or 'pseudogene'in attr)
   partial=int(attr.get('partial','00')not in ('00','false')or 'start_range'in attr or 'end_range'in attr)
   features[rep,key]=(rep,key,locus,prot,gene,label,strand,pseudo,partial,[],attr.get('exception',''))
  k=features[rep,key]
  chk(k[3]==prot and k[6]==strand,('CDS join conflict',rep,key))
  k[9].append((int(t[3]),int(t[4])))
 return sheets,list(features.values()),seq,top,ann,raw,copies,[]

def parse(v,p,src,report):
 a=v['accession'];aid=int(v['aid']);prior=v['batch']=='prior';local=v['batch'].startswith('dna')
 sheets,items,seq,top,ann,raw,copies,files=old(v,p) if prior else normal(v,p,src,report)
 chk(len(sheets)>0 and all(x['assemblyAccession']==a for x in sheets),'replicon accession')
 info={};used=set();reps=[];features=[];fq=[]
 for x in sheets:
  label=x.get('refseqAccession'if a.startswith('GCF')else'genbankAccession')
  if not label or label=='na':label=x.get('genbankAccession')
  if label not in top:
   al=[x.get(j)for j in ['genbankAccession','refseqAccession'] if x.get(j)in top]
   if al:label=al[0]
  chk(label and label not in info,('seq report duplicate',label))
  if not x.get('length'):
   chk(label in top and int(top[label][0])>0,('missing_length',label))
   x['length']=top[label][0]
   chk(sum(s.get('length')or top.get(s.get('refseqAccession'),top.get(s.get('genbankAccession'),(0,)))[0]for s in sheets)==int(v['length']),('length fallback disagreement',a))
   append(p/'recovered_length.jsonl',dict(seq=label,bp=x['length'],source='GFF3 sequence region and assembly length',accession=a,utc=now()))
  info[label]=x
 chk(set(top).issubset(set(info)),('not in sequence report',set(top)-set(info)))
 byrep=collections.defaultdict(list);unmapped=0
 for rep,key,locus,prot,gene,product,st,pseudo,partial,z,exc in items:
  chk(rep in info,('unknown seq',rep))
  slen=info[rep]['length']
  start,end,cross,segs=part(z,slen)
  chk(start>=1 and start<=slen and start<=end and end<=2*slen,('coord',rep,key,start,end))
  aa=seq.get(prot,b'')
  if aa:used.add(prot)
  else:unmapped+=int(not pseudo)
  label=hashlib.sha256(aa).hexdigest() if aa else ''
  ok=int(bool(aa)and not pseudo and not partial and st!=0 and b'*'not in aa)
  byrep[rep].append((start,end,st,prot,key,locus,gene,product,pseudo,partial,int(cross),len(z),segs,exc,len(aa),label,ok,aa))
 valid=0;obj=0;dups=0;miss=0
 for ix,(rep,row)in enumerate(sorted(info.items()),1):
  L=row['length'];size,topo=top.get(rep,(L,'unknown'))
  chk(L==size,('length',rep,L,size));t=sorted(byrep[rep]);nr=len(t);miss+=int(rep not in top)
  rid=aid*10000+ix
  chk(ix<10000,'rid overflow')
  counts=collections.Counter(w[3]for w in t if w[3])
  dups+=sum(b-1 for b in counts.values())
  for k,feat in enumerate(t):
   obj+=1;oid=aid*100000+obj
   chk(obj<100000,'oid overflow')
   features.append((oid,aid,rid,k,*feat[:-1],counts.get(feat[3],0)))
   if feat[-1]:fq.append(b'>%d\n'%oid+feat[-1]+b'\n')
   valid+=feat[-2]
  reps.append(dict(aid=aid,rid=rid,accession=a,seq=rep,molecule=row.get('assignedMoleculeLocationType',''),bp=L,topology=topo,seq_name=row.get('chrName',''),genbank=row.get('genbankAccession',''),refseq=row.get('refseqAccession',''),has_coord=int(rep in top),cds=nr,translated=sum(bool(t0[-1])for t0 in t),circular_evidence='GBFF' if prior else 'fasta_header' if local else 'GFF_region'))
 chk(obj and valid,('empty',obj,valid))
 bp=sum(x['bp'] for x in reps);annot=report.get(a,{}).get('annotationInfo',{})
 flags=[]
 for bad,name in [(len(info)!=int(v['scaffolds'] or 0),'replicon_count'),(bp!=int(v['length'] or 0),'length'),(unmapped,'untranslated_nonpseudo'),(miss,'sequence_without_coordinates'),(len(seq)-len(used),'protein_not_mapped'),(not prior and not local and v['annotation']!=annot.get('name',''),'annotation_drift')]:
  if bad:flags.append(name)
 row=dict(aid=aid,batch=v['batch'],accession=a,biosample=v['biosample'],annotation_type='local_prediction' if local else 'previous_GBFF' if prior else 'official',ann_header=ann,frozen_annotation=v['annotation'],package_annotation=annot.get('name',''),ann_date=annot.get('releaseDate',''),protein_coding_meta=v['protein_coding'],expected_rep=int(v['scaffolds']or 0),actual_rep=len(reps),with_coord=len(top),bases=bp,expected_bp=v['length'],raw_cds_rows=raw,cds=obj,translated=len(fq),nonpseudo_missing=unmapped,valid=valid,n_pseudo=sum(i[12]for i in features),n_partial=sum(i[13]for i in features),n_multisegment=sum(i[15]>1 for i in features),n_cross=sum(i[14]for i in features),duplicate_faa=copies,copy_extra=dups,unused_faa=len(seq)-len(used),flags=','.join(flags))
 return row,reps,features,fq,files
def batch(n):
 d=Path('genomes',n);d.mkdir(exist_ok=True,parents=True)
 lock=(d/'parse.lock').open('w');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
 if (d/'DONE.json').exists():return n
 print(now(),'batch',n,flush=True)
 src,report,files=pack(n);files=[]if files is None else files
 cov=[];reps=[];errors=[]
 with (d/'cds.tsv').open('w')as b,(d/'seq.tmp').open('wb')as f:
  w=csv.writer(b,delimiter='\t',lineterminator='\n')
  cols='oid aid rid ord0 lo hi_lift strand protein_id feature_id locus gene product pseudo partial cross_origin nseg segments exception aa_len aa_sha256 is_full copy_no'.split()
  w.writerow(cols)
  for v in Q[n]:
   try:row,r,feats,fq,efs=parse(v,d,src,report)
   except Exception as er:
    errors.append(dict(aid=v['aid'],accession=v['accession'],error=str(er),trace=traceback.format_exc()));print(n,errors[-1]['trace'][-505:]);continue
   cov.append(row);reps.extend(r);files.extend(efs);w.writerows(feats);f.writelines(fq)
 if src is not None:
  unused=sorted(set(src[2])-{r['file']for r in files})
  if src[3]:src[3].close()
 else:unused=[]
 put(d/'failures.json',dict(failures=errors,unchecked=unused))
 write(d/'checksums.tsv',files);write(d/'coverage.tsv',cov);write(d/'replicons.tsv',reps)
 chk(len(cov),('none',n))
 c=db(1,3)
 types={'oid':'INTEGER','aid':'INTEGER','rid':'INTEGER','ord0':'INTEGER','lo':'INTEGER','hi_lift':'INTEGER','strand':'TINYINT','pseudo':'TINYINT','partial':'TINYINT','cross_origin':'TINYINT','nseg':'SMALLINT','aa_len':'INTEGER','is_full':'TINYINT','copy_no':'INTEGER'}
 spec=str({k:types.get(k,'VARCHAR') for k in cols})
 x=sqlcopy(c.execute,f"""select * from read_csv('{d}/cds.tsv',header=true,delim='\t',quote='"',escape='"',columns={spec},auto_detect=false,strict_mode=true)""",d/'cds.parquet');c.close()
 chk(x==sum(y['cds']for y in cov),n)
 (d/'seq.tmp').replace(d/'protein.faa')
 h={z:sha(d/z)for z in 'protein.faa checksums.tsv coverage.tsv replicons.tsv failures.json cds.parquet'.split()}
 j=dict(batch=n,utc=now(),processed=len(Q[n]),accepted=len(cov),errors=len(errors),unchecked=len(unused),cds=x,translated=sum(r['translated']for r in cov),flags=sum(bool(r['flags'])for r in cov),sha=h,script=sha(__file__))
 put(d/('DONE.json'if not errors and not unused else 'PARTIAL.json'),j)
 if not errors and not unused:(d/'cds.tsv').unlink()
 print(now(),'parsed',n,j['accepted'],j['errors'],j['unchecked'],j['flags'],flush=True)
 return n
def main():
 workers=int(sys.argv[1]);lst=sys.argv[2:]
 if lst[0]=='available':lst=[n for n in Q if n in ('probe','mini','gzip','prior')or Path('downloads',n,'PUSH.json').exists()]
 with ft.ProcessPoolExecutor(workers)as ex:
  for name in ex.map(batch,lst):pass
 bad=[n for n in lst if not Path('genomes',n,'DONE.json').exists()]
 print('bad',bad);sys.exit(bool(bad))
if __name__=='__main__':main()
