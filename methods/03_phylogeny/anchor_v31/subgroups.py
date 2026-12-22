from base import *
from collections import defaultdict
d=J/'subgroups';d.mkdir(exist_ok=True)
assert not (d/'DONE.json').exists()
c=db(5);e=c.execute
a=defaultdict(dict)
for k,cls,g in e("select distinct aa_sha256,CA_class,CA_subgroup from 'windows/anchors.parquet'").fetchall():
 if g is None or k not in a[cls]:a[cls][k]=g
aa=dict(fasta(I/'selected.faa'))
mm=json.load(open(F/'LINCLUST_DONE.json'))['command'][0];rr=[]
for cls,seq in sorted(a.items()):
 if all(seq.values()):continue
 print(now(),cls,len(seq))
 folder=d/cls;folder.mkdir(exist_ok=True);src=folder/'centers.faa'
 if not (folder/'END.json').exists():
  src.write_text(''.join(f'>{k}\n{aa[k]}\n'for k in sorted(seq)))
  cmd=[mm,'easy-cluster',src,folder/'groups',J/'tmp'/('subgroup_'+cls),'--min-seq-id','0.5','-c','0.8','--threads','14']
  with open(folder/'run.log','a')as h:subprocess.run(cmd,stdout=h,stderr=h,check=True)
  put(folder/'END.json',dict(utc=now(),command=cmd))
 groups=defaultdict(list)
 for l in (folder/'groups_cluster.tsv').read_text().splitlines():
  x,y=l.split('\t');groups[x].append(y)
 for k,keys in groups.items():
  seen={seq[x]for x in keys if seq[x]};lab=next(iter(seen))if len(seen)==1 else cls+'_31_50pct_'+k
  rr.extend(dict(CA_class=cls,aa_sha256=x,representative=k,n_legacy=len(seen),inferred=lab,legacy=seq[x]or'',canonical=seq[x]or lab)for x in keys)
tab(d/'assignments.tsv',rr)
dump(c,f"from {tsv(d/'assignments.tsv')}",'subgroups/assignments.parquet')
put(d/'DONE.json',dict(utc=now(),n=len(rr),policy='preserve nonnull original. for null only, assign sole inherited group or record separate new 50pct cluster'))

