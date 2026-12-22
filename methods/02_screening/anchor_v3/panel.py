from base import *
from Bio import Align
from Bio.Align import substitution_matrices
import multiprocessing
ag=Align.PairwiseAligner()
ag.mode='local';ag.substitution_matrix=substitution_matrices.load('BLOSUM62');ag.open_gap_score=-11;ag.extend_gap_score=-1
def clean(s):return re.sub('[^ACDEFGHIKLMNPQRSTVWYX]','X',s)
def fas(p,d):Path(p).write_text(''.join('>'+k+'\n'+s+'\n' for k,s in d.items()))
seq=dict(fasta(H/'EVIDENCE_UNIQUE.faa'))
raw={r['record']:seq[r['sha256']]for r in rows(D/'reference_evidence.tsv') if r['sha256']in seq}
raw.update(dict(fasta(V2/'challenge.faa')))
pdb=dict(fasta('sources/entities.faa'));wt=dict(fasta(V2/'measured/challenge.faa'))
g={r['key']:seq[r['sha256']] for r in rows(G/'panel.tsv')}
assert wt['M09']==pdb['9QEV']
g.update(CAD=pdb['6SC4'],CaCA=wt['M09'])
g['UNP_P40881']=g['UNP_P40881'][34:]
for k in ['PCC7120','PCC6803','PCC7942','PCC7002__full','BP-1']:g[k]=g[k][:210]
b={k:raw[k] for k in dict(fasta(T/'reference_domains.faa'))}
b.update({r:raw[r]for r in ['test_Tcr0421','test_Tcr0841','test_PtCA1','test_PtCA2','CynT','Can','test_P2']})
for k in ['CAref_HnCsoSCA','CAref_CyCsoSCA','test_Tcr0841']:
 b[k]={**dict(fasta(T/'reference_domains.faa')),**dict(fasta(T/'probe_domains.faa'))}[k]
b['CAref_CcaA']=pdb['5SWC']
# CA activity or competing evidence by parent and study.
cat={'gamma':{},'beta':{}}
for r in rows(G/'panel.tsv'):
 k=r['key'];cat['gamma'][k]=('pos' if r['group'] in ['hydration','training']else 'nd' if r['group']in ['not_detected','exchange_near_blank']else 'other' if k=='UNP_I1KHY6'else 'context', r['study'])
cat['gamma'].update(CAD=('pos','10.3389/fmicb.2020.00742'),CaCA=('nd','10.1002/pro.70396'))
for k in b:
 cat['beta'][k]=('rival'if k.startswith(('COS_','CS2_'))or k=='test_P2'else 'pos',next((r['group']for r in rows(T/'parent_roles.tsv')if r['key']==k),k))
for k in ['CS2_KC902814','CS2_KC902815']:cat['beta'][k]=('rival','KC_pair')
for k in ['COS_LC499780','COS_LC847126']:cat['beta'][k]=('rival','fungal_pair')
cat['beta']['test_P2']=('challenge_only','P2')
del b['test_P2']
template={'gamma':{'3KWC':(95,122,127),'9JYW':(66,83,88),'6SC4':(73,98,103),'1QRM':(81,117,122),'9QEV':(64,82,87),'3VNP':(65,82,87)},'beta':{'1G5C':(32,87,90),'1EKJ':(52,112,115),'4O1J':(56,112,115),'5SWC':(58,117,120),'3TEN':(35,88,91),'3VQJ':(44,97,100)},'theta_LCIB':{'5B5Y':(61,117,141),'5B5X':(83,143,167),'5K5W':(71,131,155),'6KFS':(57,113,137)},'zeta':{'3BOE':(41,93,103),'3UK8':(62,114,124)}}
for name,rr in template.items():
 for k,v in rr.items():assert ''.join(pdb[k][i-1]for i in v)==('HHH'if name=='gamma' else 'CHC')
def pair(s,t,idx=()):
 a=ag.align(clean(t),clean(s))
 try:u=a[0]
 except IndexError:return (0.,0.,0,0,0,'-')
 x,y=u.aligned
 span=int(sum(j-i for i,j in x));n=int(sum(sum(c==d for c,d in zip(t[i:j],s[l:h]))for (i,j),(l,h)in zip(x,y)))
 co=[next((int(l+q-i)for (i,j),(l,h)in zip(x,y)if i<q<=j),0)for q in idx]
 tri=''.join(s[i-1]if i else '-'for i in co)
 return (round(n/u.length,5),round(span/len(t),5),span,int(u.score),len(s),tri+':'+','.join(map(str,co))if idx else '-')
def assess(job):
 k,s=job
 if lane=='gamma' and s.count('H')<3:return [k,len(s),'{}','{}']
 sim={};geo={}
 for j,t in templates.items():
  v=pair(s,t,template[lane][j])
  if v[2]>=85 and v[3]>=50:geo[j]=v
 if lane in ('gamma','beta'):
  for j,t in comparison.items():
   v=pair(s,t)
   if v[2]>=70 and v[3]>=50:sim[j]=v[:4]
 return [k,len(s),json.dumps(geo,separators=(',',':')),json.dumps(sim,separators=(',',':'))]
def prep(l):
 global lane,templates,comparison
 lane=l;templates={k:pdb[k]for k in template[lane]};comparison={'beta':b,'gamma':g}.get(lane,{})
def main(l):
 prep(l);out=Path(lane)/'comparisons.tsv';out.parent.mkdir(exist_ok=True)
 if out.exists():return
 if lane=='gamma':
  data={**dict(fasta(V2/'gamma_selected.faa')),**dict(fasta('gamma/more.faa'))}
 else:
  c=db(3)
  need=set(k for k, in c.execute(f"select distinct aa_sha256 from '{D}/anchors_v2.parquet' where lane='{lane}' and partial='00' and (v2_inclusive or ligand_observed='CHC')").fetchall())
  data={k:s for k,s in fasta(S/'coverage_pass_AA.faa')if k in need}
  if len(data)<len(need):
   more=need-data.keys();data.update({k:s for k,s in fasta(S/'broad_environment_unique.faa')if k in more})
  assert set(data)==need
  c.close()
  fas(Path(lane)/'selected.faa',data)
 print(now(),len(data),flush=True)
 if comparison:
  fas(out.parent/'reference.faa',comparison)
  tab(out.parent/'roles.tsv',[dict(id=k,role=cat[lane][k][0],source=cat[lane][k][1],hash=sha(s),length=len(s))for k,s in comparison.items()])
 with multiprocessing.get_context('fork').Pool(len(os.sched_getaffinity(0)))as pool,open(out.with_suffix('.part'),'w')as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow('aa_sha256 length geometry panel'.split())
  for i,z in enumerate(pool.imap(assess,data.items(),chunksize=100)):
   w.writerow(z)
   if i%20000==19999:print(i+1,now(),flush=True)
 os.replace(out.with_suffix('.part'),out)
 put(out.parent/'ALIGNMENTS.json',dict(utc=now(),n=len(data)))
if __name__=='__main__':
 for lane in sys.argv[1:]:main(lane)
