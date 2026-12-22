from statlib import *
from Bio import Align
from Bio.Align import substitution_matrices
c,e,save=setup(6,10)
dst=D/'pst_isolate_pairs.tsv'
# Two independently identified Pst-shifted cultures, one more distant KO context and top ordinary controls.
q=e("""select distinct oid from 'functions/*/reads0.parquet' where pid=-101 and concordant and central in ('alpha','iota_MICAH','beta') and callable order by 1""").fetchall()
q=[a[0]for a in q]
ctrl=e("""select distinct hub,n_signed,paired80,median_pct from 'results/pst_summary.parquet'where central='ordinary' and arm=0
 qualify row_number()over(partition by hub order by n_signed desc,paired80 desc,median_pct desc)=1
 order by n_signed desc,paired80 desc,median_pct desc,hub limit 5""").fetchall()
sel=q+[a[0]for a in ctrl]
seen=collections.defaultdict(dict);tgt=collections.defaultdict(set)
bb={int(v['aid']):v['batch']for v in read('census/accepted.tsv')}
for u,k,oid,sha0,f,st,pr,tag in e(f"""select hub,rel,oid,aa_sha256,fid,same_strand,protein_id,tags from 'evidence/*/windows.parquet'where mode=1 and hub in {tuple(sel)}""").fetchall():
 if sha0:
  tgt[bb[oid//100000]].add(oid)
  seen[u][k]=(oid,sha0,f,st,pr,tag)
seq={}
for b,ids in tgt.items():
 with open('genomes/'+b+'/protein.faa','rb')as fp:
  for l in fp:
   if l[0:1]==b'>':
    k=int(l[1:])
    if k in ids:seq[k]=next(fp).strip().decode()
assert all(hashlib.sha256(seq[a[0]].encode()).hexdigest()==a[1]for x in seen.values()for a in x.values())
al=Align.PairwiseAligner(mode='local');al.substitution_matrix=substitution_matrices.load('BLOSUM62');al.open_gap_score=-11;al.extend_gap_score=-1
rows=[];sums=[]
for u in q:
 for v in sel:
  if v==u:continue
  for shift in [-2,-1,0,1,2]:
   for k in [*range(-10,0),*range(1,11)]:
    j=k+shift
    if k*j<=0 or k not in seen[u]or j not in seen[v]:continue
    i,h,fi,st,pi,tag=seen[u][k];m,hh,fj,sj,pj,tj=seen[v][j]
    x=seq[i].replace('U','X').replace('O','X');y=seq[m].replace('U','X').replace('O','X')
    a=al.align(x,y)[0];ed=a.coordinates;cc=a.counts()
    px=(ed[0,-1]-ed[0,0])/len(x);py=(ed[1,-1]-ed[1,0])/len(y);ident=cc.identities/a.shape[1]
    rows.append(dict(hub=u,other=v,rel=k,rel2=j,delta=shift,arm='upstream'if k<0 else 'downstream',gene1=i,gene2=m,protein1=pi,protein2=pj,fa=fi,fb=fj,same_direction=int(st==sj),signed_match=int(bool(fi and fi==fj and st==sj)),pct=100*ident,qcov=px,scov=py,match80=int(min(px,py)>=.8 and ident>=.30 and st==sj),score=a.score))
   for arm in ('upstream','downstream'):
    z=[x for x in rows if x['hub']==u and x['other']==v and x['delta']==shift and x['arm']==arm]
    sums.append(dict(hub=u,other=v,delta=shift,arm=arm,n=len(z),same=sum(i['signed_match']for i in z),aligned=sum(i['match80']for i in z)))
write(dst,rows);write(D/'pst_pair_summary.tsv',sums)
print([z for z in sums if z['hub']==__CA_FEATURE_001__ and z['other']==__CA_FEATURE_002__])
put(D/'PST.json',dict(utc=now(),query=q,ctrl=ctrl,script=sha(__file__),rows=len(rows)))
