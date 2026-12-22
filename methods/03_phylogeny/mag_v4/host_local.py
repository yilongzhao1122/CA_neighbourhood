from ca_tree import *
from post import waitstage
from host import retrieve
from itertools import chain
o=root/'hosts';d=o/'focal';d.mkdir(exist_ok=True)
waitstage('host',o/'align.OK.json')
dest={};sources=[(W.parent/'align_eligible','v1',W.parent/'identify_eligible'),(V.parent/'anchor_v3/context/r226_delta/align','v3',V.parent/'anchor_v3/context/r226_delta/identify'),(o/'align','v4',o/'identify')]
relevant={r['mag_key'] for r in tsv('s5/regions/audit.tsv')}
while not (o/'mapping.tsv').exists():time.sleep(20)
rows=tsv(o/'mapping.tsv');ids={r['mag_key']:r for r in rows}
assert len(ids)==19452
for x,label,ident in sources:
 for marker in ['bac120','ar53']:
  for r in tsv(ident/'identify'/('gtdbtk.'+marker+'.markers_summary.tsv')):
   k=r['name']
   if k not in ids or ids[k]['marker']!=marker or ids[k]['source']!=label:continue
   cnt=[int(z)for n,z in r.items() if n.startswith('number_')]
   assert k not in dest and sum(cnt)==int(marker.lstrip('abcr'))
   dest[k]=dict(**ids[k],unique_markers=cnt[0],duplicated=cnt[1],multiple_unique=cnt[2],missing=cnt[3],focus=int(k in relevant))
assert len(dest)==sum(r['marker']!='NA'for r in rows)
write(o/'marker_quality.tsv',[dest[k]for k in sorted(dest)])
c=db(2,4);e=c.execute
e(f"create table q as select * from read_csv('{o}/marker_quality.tsv',delim='\t',header=true)")
dump(c,"""select marker,source,count(*) mags,countif(duplicated>0) any_multiple,countif(multiple_unique>0)any_multiple_identical,median(unique_markers) median_unique,min(unique_markers)min_unique,max(missing)max_missing,median(missing)med_missing,median(non_gap/columns)median_alignment_fraction,countif(focus>0)focal from q group by grouping sets ((marker,source),(marker)) order by 1,2""",o/'quality_summary.tsv')
a={};records={}
for x,label,_ in sources:retrieve(x,{k for k in relevant if k in dest and dest[k]['source']==label},a,label)
assert a.keys()==relevant&dest.keys()
for m in ['bac120','ar53']:
 seq={k:v[1] for k,v in a.items()if v[0]==m}
 if len(seq)<4:continue
 z=d/m;z.mkdir(exist_ok=True)
 positions=[i for i,q in enumerate(zip(*seq.values())) if sum(c not in '-.X?' for c in q)>=.5*len(seq)]
 write(z/'columns.tsv',[dict(input_1based=k+1,core_1based=i+1) for i,k in enumerate(positions)])
 writefa(z/'core.faa',[(k,''.join(seq[k][j]for j in positions)) for k in sorted(seq)])
 print(now(),m,len(seq),len(positions),flush=True)
 run(z,'local_ml',[IQ,'-s','core.faa','-st','AA','-m','LG+G4','-B','1000','--alrt','1000','-bnni','-seed','20261215','-T',8,'--prefix','core'],expected=['core.treefile','core.log','core.iqtree'])
 assert {p.name for p in Phylo.read(z/'core.treefile','newick').get_terminals()}==set(seq)
 records[m]=[len(seq),len(positions),digest(z/'core.treefile')]
put(d/'DONE.json',dict(utc=now(),marker_qc=len(dest),focal=len(relevant),with_marker=len(a),without=sorted(relevant-a.keys()),trees=records,method='Re-estimate a local host tree with SH-aLRT and ultrafast bootstrap on actual regional MAGs with R226 marker alignment, occupancy 50%, LG+G4; post-hoc regional sample, not for estimating prevalence.'))
