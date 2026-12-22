from base import *
from Bio import Align
from Bio.Align import substitution_matrices
import multiprocessing as mp
al=Align.PairwiseAligner(mode='local',substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-11,extend_gap_score=-1)
def clean(s):return re.sub('[^ARNDCQEGHILKMFPSTWYVBZX*]','X',s)
def fix(x):
 key,old=x;votes={};amb=[];q=clean(aa[key])
 for k in json.loads(old):
  s=clean(refs[k]);alignments=al.align(s,q)
  assert alignments[0].score>=50
  maps=set()
  for i,a in enumerate(alignments):
   if i>=32:amb.append(k);break
   ix=a.indices;pos=dict(zip(ix[0],ix[1]));xs=tuple(int(pos.get(t,-1))+1 for t in inds[k]);maps.add(xs)
  if len(maps)!=1:amb.append(k)
  xs=[v[0]if len(set(v))==1 else 0 for v in zip(*sorted(maps))]
  if i>=32:xs=[0]*len(xs)
  votes[k]=(xs,''.join(q[i-1]if i else '-'for i in xs))
 def pocket(x,y):
  a,u=votes.get(x,([0]*4,'----'));b,v=votes.get(y,([0]*4,'----'))
  return ''.join(u[i]if a[i]and a[i]==b[i]else '-'for i in range(4))
 vv=collections.Counter(tuple(v[0])for v in votes.values()if v[1]=='CHC');chc=sum(v>=2 for v in vv.values())
 return dict(qid=key,pt=pocket('Pt1','Pt2'),bn=pocket('All','Bn3'),chc_groups=chc,positions=json.dumps(votes,separators=(',',':')),tie=','.join(amb))
c=db(5);e=c.execute
for lane in ['zeta','theta','iota']:
 wd=J/'classify'/lane
 if (wd/'REPAIRED.json').exists():continue
 refs=dict(fasta(wd/'panel.faa'));aa=dict(fasta(wd/'regions.faa'));inds={}
 for r in rows(wd/'references.tsv'):
  if not r['indices']:continue
  k=r['leaf'];inds[k]=[int(v)-int(r['offset'])-int(r['domain_start'])for v in r['indices'].split(',')]
  assert ''.join(refs[k][i]for i in inds[k])==r['letters']
 items=e(f"select qid,positions from '{wd}/matches.parquet'where positions!='{{}}'").fetchall()
 print(now(),lane,len(items))
 with mp.get_context('fork').Pool(24)as pool:
  out=pool.map(fix,items,chunksize=80)
 tab(wd/'remap.tsv',out)
 dump(c,f"""select m.*exclude(pt,bn,chc_groups,positions),coalesce(t.pt,'----') pt,coalesce(t.bn,'----') bn,coalesce(t.chc_groups,'0')chc_groups,coalesce(t.positions,'{{}}')positions,t.tie from '{wd}/matches.parquet'm left join {tsv(wd/'remap.tsv')} t using(qid)""",str(wd/'valid.parquet'))
 stats=e(f"""select count(*),countif(chc_groups='1'),countif(starts_with(pt,'TY')),countif(starts_with(bn,'TY')),countif(competitive::bool and starts_with(pt,'TY')),countif(tie is not null) from '{wd}/valid.parquet'""").fetchone()
 print(lane,stats)
 put(wd/'REPAIRED.json',dict(utc=now(),original='matches.parquet positions invalid off by one, scores retained',use='valid.parquet reference self checked, tie conservative for up to 32 optima',stats=stats))

