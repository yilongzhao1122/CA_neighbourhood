import host as h
from ca_tree import *
from host import retrieve
from post import waitstage
import numpy as np
d=Path('s4/hosts/extended').absolute();d.mkdir(exist_ok=True)
h.root=d
c=db(2,4);e=c.execute
req={r['mag_key']for r in tsv('s5/regions/audit.tsv')}
assert len(req)==208
caches=dict(e("select mag_key,cache_path from 's1/registry.parquet'").fetchall())
seen={r['mag_key'] for r in tsv(d.parent/'mapping.tsv')}
left=req-seen;assert len(left)==67
aln={};src=[(W.parent/'align_eligible','v1',W.parent/'identify_eligible'),(V.parent/'anchor_v3/context/r226_delta/align','v3',V.parent/'anchor_v3/context/r226_delta/identify'),(d.parent/'align','v4',d.parent/'identify')]
for x,label,_ in src:retrieve(x,req-set(aln),aln,label)
missing=req-set(aln)
put(d/'selection.json',dict(utc=now(),requested=len(req),added=len(left),new=len(missing),reuse=len(aln),selection='Full raw-assembly review set, independent of presence in matched trial.'))
if missing:
 b=d/'batch.tsv';tmp=d/'tmp';tmp.mkdir(exist_ok=True)
 atomic(b,''.join(caches[q]+'\t'+q+'\n' for q in sorted(missing)))
 for stage in ['identify','align']:
  opts=['--genes','--batchfile',b] if stage=='identify'else ['--identify_dir',d/'identify','--skip_gtdb_refs']
  h.run(stage,[h.cmd0,stage,*opts,'--out_dir',d/stage,'--cpus',10,'--tmpdir',tmp])
 retrieve(d/'align',missing,aln,'added')
 src.append((d/'align','added',d/'identify'))
stats={}
for x,label,ident in src:
 needed={k for k,r in aln.items() if r[2]==label}
 if not needed:continue
 for marker in ['bac120','ar53']:
  with open(ident/'identify'/('gtdbtk.'+marker+'.markers_summary.tsv'))as f:
   for r in csv.DictReader(f,delimiter='\t'):
    k=r['name']
    if k not in needed or aln[k][0]!=marker:continue
    assert k not in stats
    stats[k]=dict(mag_key=k,marker=marker,source=label,paired_tree=int(k in seen),non_gap=sum(c not in '-.X?'for c in aln[k][1]),**{a:b for a,b in r.items()if a.startswith('number_')})
assert stats.keys()==aln.keys()
write(d/'quality.tsv',[stats[k] for k in sorted(stats)])
res={}
for m in ['bac120','ar53']:
 seq={k:v[1] for k,v in aln.items()if v[0]==m}
 if len(seq)<4:continue
 z=d/m;z.mkdir(exist_ok=True)
 pos=[j for j,q in enumerate(zip(*seq.values())) if sum(c not in '-.X?' for c in q)>=len(seq)*.5]
 write(z/'columns.tsv',[dict(original=k+1,core=i+1)for i,k in enumerate(pos)])
 writefa(z/'core.faa',[(k,''.join(seq[k][j]for j in pos))for k in sorted(seq)])
 run(z,'extended_ml',[IQ,'-s','core.faa','-st','AA','-m','LG+G4','-B','1000','--alrt','1000','-bnni','-seed','20261215','-T',8,'--prefix','core'],expected=['core.treefile','core.log','core.iqtree'])
 assert {p.name for p in Phylo.read(z/'core.treefile','newick').get_terminals()}==set(seq)
 res[m]=[len(seq),len(pos),digest(z/'core.treefile')]
put(d/'DONE.json',dict(utc=now(),trees=res,available=len(aln),missing=sorted(req-aln.keys())))
