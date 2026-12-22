from base import *
import fcntl,psutil,gzip,shutil
root=B/'context';f=root/'s3_families';T=root/'r226_delta';T.mkdir(exist_ok=True)
lock=open(T/'lock','a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
assert json.load(open(f/'STEP3_GATE.json'))['pass']
assert not (T/'COMPLETE.json').exists()
c=db(4);e=c.execute
q=f"""select distinct mag_key,genome_id,source_catalogue,m.study_id,cache_path
from '{f}/matched_center_windows.parquet' w join '{W}/MAG_quality_taxonomy_species.parquet' m using(mag_key)
where w.is_anchor=1 and w.genus is null and m.genus is null and w.study_id is not null and trim(w.study_id)<>'' and m.taxonomy_source='unresolved_catalog_pending_targeted' order by mag_key"""
r=e(q).fetchall();c.close()
ids=set(i[0]for i in r);prev=set(line.strip().split('\t')[1]for line in (W.parent/'matched_study.batch.tsv').read_text().splitlines())
assert not ids&prev and len(prev)==3925 and len(ids)==len(r)==1055
assert len({i[-1]for i in r})==len(r)and all(Path(i[-1]).stat().st_size and Path(i[-1]).stem==i[1]for i in r)
src=json.load(open(W.parent/'IDENTIFY_STARTED.json'));exe=Path(src['command'][0]);ref=Path(src['database'])
os.environ['GTDBTK_DATA_PATH']=str(ref);os.environ['PATH']=str(exe.parent)+':'+os.environ['PATH']
assert exe.is_file()and (ref/'metadata/metadata.txt').is_file()
batch=T/'with_study.batch.tsv'
s=''.join(i[-1]+'\t'+i[0]+'\n' for i in r)
if batch.exists():assert batch.read_text()==s
else:batch.write_text(s)
if not (T/'TARGETS.json').exists():
 tab(T/'targets.tsv',[dict(zip('mag_key genome_id source_catalogue study_id cache_path'.split(),i))for i in r])
 put(T/'TARGETS.json',dict(utc=now(),count=len(r),sources=collections.Counter(i[2]for i in r),prior_overlap=0,prior_placed=len(prev),batch_sha256=sha(s),gtdb=ref,version='GTDB-Tk 2.6.1 r226; same protein mode as preceding cohort'))
for stage in ['identify','align','classify']:
 stagepath=T/stage;done=T/(stage+'_DONE.json');meta=T/(stage+'_HANDLE.json')
 if done.exists():continue
 if meta.exists():raise RuntimeError('inspect the previous native state before reuse')
 guard();vm=psutil.virtual_memory();assert vm.available>.15*vm.total+(220 if stage=='classify' else 64)*2**30
 tmp=T/('tmp_'+stage);tmp.mkdir(exist_ok=True)
 opts={'identify':['--genes','--batchfile',batch],'align':['--identify_dir',T/'identify'],'classify':['--align_dir',T/'align','--batchfile',batch,'--genes','--skip_ani_screen','--pplacer_cpus',16]}[stage]
 cmd=list(map(str,[exe,stage,*opts,'--out_dir',stagepath,'--cpus',64,'--tmpdir',tmp]))
 print(stage,cmd,flush=True)
 with open(T/(stage+'.log'),'a')as log:
  a=subprocess.Popen(cmd,stdin=subprocess.DEVNULL,cwd=T,stderr=log,stdout=log)
  h=psutil.Process(a.pid);z=dict(utc=now(),pid=h.pid,born=h.create_time(),owner=h.username(),cmd=h.cmdline(),submitted=cmd,cpus=h.cpu_affinity(),available=vm.available)
  put(meta,z);rc=a.wait()
 z.update(ended=now(),exit=rc);put(meta,z);assert rc==0
 groups={};seen=set()
 for g,n,length in [('bac120',120,5036),('ar53',53,8062)]:
  p=stagepath/stage/('gtdbtk.'+g+'.'+{'identify':'markers_summary.tsv','align':'user_msa.fasta.gz','classify':'summary.tsv'}[stage])
  if stage=='identify':
   data=list(rows(p));assert all(sum(int(v[j])for j in list(v)[1:5])==n for v in data)
   ks={i['name']for i in data};assert ks==ids and len(data)==len(ks)
  elif stage=='align':
   ks=set()
   if p.is_file():
    from Bio.SeqIO.FastaIO import SimpleFastaParser
    with gzip.open(p,'rt')as fd:
     for k,seq in SimpleFastaParser(fd):
      assert k.split()[0] not in ks and len(seq)==length
      ks.add(k.split()[0])
  else:
   data=list(rows(p))if p.is_file()else []
   ks={i['user_genome']for i in data};assert len(data)==len(ks)
  if stage!='identify':assert not seen&ks
  seen.update(ks);groups[g]=len(ks)
 assert seen<=ids
 put(done,dict(utc=now(),groups=groups,missing=sorted(ids-seen),n=len(seen),exit=rc))
 print(now(),stage,len(seen),groups,flush=True)
put(T/'COMPLETE.json',dict(utc=now(),n_input=len(ids),n_output=len(seen),missing=sorted(ids-seen),native_exit=rc))

