from ca_tree import *
import numpy as np
from refaudit import compare
from itertools import chain
def build():
 d=root/'alpha_HHQ';o=d/'local';o.mkdir(exist_ok=True)
 c=db(3,4);e=c.execute
 a=fa(d/'core50.afa')
 raw=fa(d/'domains.faa')
 for part in sorted((d/'place_core50').glob('q*/msa.afa')):
  z=fa(part);assert not set(z)&set(a);a.update(z)
 members=dicts(e("""select m.*,a.main70_5,a.paired,a.genus,a.phylum,a.mag_key,a.study_id,a.full_window
 from 's4/domain_map.parquet' m join 's1/anchors.parquet' a using(query_id) where m.tree='alpha_HHQ'""".replace('select m.*,','select m.*,').replace('where m.tree','where m.tree')))
 q={z['leaf'] for z in members if z['CA_class']=='HHQ'};assert q<=a.keys()
 refs={r['leaf']:r for r in tsv('s4/references.tsv') if r['tree']=='alpha_HHQ' and r['status']=='included'}
 cols=[i for i,y in enumerate(tsv(d/'columns.tsv')) if y['core50']=='1']
 loc=[cols.index(i) for i in load(d/'motif_cols.json')['exclude']]
 old={v['leaf']:v['role'] for v in refs.values()}
 eta=[k for k in refs if old[k]=='eta'];al=[k for k in refs if old[k]=='alpha']
 assert len(eta)==6
 aa={k:''.join(v for i,v in enumerate(s)if i not in loc)for k,s in a.items()}
 motifs={k:''.join(a[k][i] for i in loc)for k in a}
 hhh=sorted(k for k,v in motifs.items() if v=='HHH' and k in raw and k not in q)
 assert hhh
 profiles=[]
 for k in sorted(raw):
  profiles.append(dict(leaf=k,in_HHQ=int(k in q),observed_at_tree_template_columns=motifs.get(k,'NA'),status='aligned' if k in a else 'not_aligned'))
 write(o/'tree_column_audit.tsv',profiles)
 ids=sorted(a);positions={u:i for i,u in enumerate(ids)}
 matrix=np.array([list(aa[i])for i in ids],dtype='S1')
 ok=(matrix!=b'-')&(matrix!=b'?')&(matrix!=b'X')
 lengths=ok.sum(axis=1)
 results=[];chosen=set(q);raw.update(fa(d/'references.faa'));chosen.update(refs)
 for u in sorted(q):
  idx=positions[u]
  n=ok&ok[idx];count=n.sum(axis=1)
  score=((matrix==matrix[idx])&n).sum(axis=1)/np.maximum(count,1)
  def candidates(keys):
   valid=[k for k in keys if k!=u and count[positions[k]]>=.6*max(lengths[positions[k]],lengths[idx])]
   return sorted(valid,key=lambda k:(-score[positions[k]],-count[positions[k]],k))
  z=candidates(hhh);chosen.update(z[:2])
  def pick(keys):
   near=candidates(keys)
   return (near[0],float(score[positions[near[0]]])) if near else ('NA',None)
  nh,sh=pick(hhh);ne,se=pick(eta);na,sa=pick(al)
  results.append(dict(leaf=u,tree_pattern=motifs[u],hhh1=nh,hhh2=z[1] if len(z)>1 else '',hhh_identity=sh,alpha_reference=na,alpha_identity=sa,eta_reference=ne,eta_identity=se))
 write(o/'neighbors.tsv',results)
 e(f"create table scores as from read_csv('{o}/neighbors.tsv',header=true,delim='\t')")
 dump(c,"""select a.query_id,a.mag_key,a.study_id,a.genus,a.phylum,a.aa_sha256,a.full_window,a.main70_5,a.paired,a.comparable70,m.start_aa,m.end_aa,s.*
 from 's1/anchors.parquet' a join 's4/domain_map.parquet' m using(query_id) join scores s using(leaf) where a.CA_class='HHQ' order by query_id""",o/'HHQ108.tsv')
 assert len(tsv(o/'HHQ108.tsv'))>=108
 writefa(o/'backbone.faa',[(k,raw[k]) for k in sorted(chosen)])
 put(o/'selection.json',dict(utc=now(),HHQ_domains=len(q),HHH_visible=len(hhh),nearest=len(chosen)-len(q)-len(refs),references=len(refs),loci=108,mask_columns=[x+1 for x in loc],selection='all HHQ domains, 2 closest HHH after masking all three template residues and requiring 60% of both covered, all α and η references; assignment never updates v3.1 classes'))
 print(load(o/'selection.json'))
 c.close();return o
def infer_alt(o,t):
 run(o,'local_align',[MA,'--amino','--localpair','--maxiterate','1000','--inputorder','--thread',t,'--threadit',0,'backbone.faa'],'local.afa')
 msa=fa(o/'local.afa');masks=collections.defaultdict(list)
 for r in tsv(V/'classify/eta/references.tsv'):
  k='R_'+r['leaf']
  if k in msa and r['leaf']in ('A3B1B','A4X5S','A4G7A','A4XIX'):
   at=[i for i,v in enumerate(msa[k])if v!='-']
   for j,p in enumerate(map(int,r['indices'].split(','))):
    pos=at[p-int(r['domain_start'])];assert msa[k][pos]=='H';masks[j].append(pos)
 deltas=[collections.Counter(masks[j]).most_common(1)[0]for j in range(3)];assert all(n>=2 for i,n in deltas)
 pos=[i for i,n in deltas];assert len(set(pos))==3
 idx=[i for i,col in enumerate(zip(*msa.values())) if sum(v not in '-?X'for v in col)>=.5*len(col) and i not in pos]
 put(o/'mask.json',dict(excluded_zero_index=pos,remaining_zero_index=idx,template_votes=masks))
 writefa(o/'localmasked.afa',[(k,''.join(a[j] for j in idx))for k,a in msa.items()])
 model=load(root/'alpha_HHQ/core50.result.json')['BIC']
 run(o,'localtree',[IQ,'-s','localmasked.afa','-st','AA','-m',model,'-B',1000,'--alrt',1000,'-bnni','-T',t,'-seed',20261218,'--prefix','local_masked'],expected=['local_masked.treefile','local_masked.iqtree'])
 put(o/'DONE.json',dict(utc=now(),model=model,sha=digest(o/'local_masked.treefile')))
if __name__=='__main__':infer_alt(build(),len(os.sched_getaffinity(0)))
