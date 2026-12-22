from base import *
import itertools,multiprocessing as mp,fcntl
from Bio import Align
from Bio.Align import substitution_matrices
lane=sys.argv[1]
wd=J/'classify'/lane;wd.mkdir(parents=True,exist_ok=True)
lk=open(wd/'lock','a');fcntl.flock(lk,fcntl.LOCK_EX|fcntl.LOCK_NB);assert not(wd/'DONE.json').exists()
c=db(6);e=c.execute
seq=dict(fasta(H/'EVIDENCE_UNIQUE.faa'));raw={r['record']:seq.get(r['sha256'],'')for r in rows(D/'reference_evidence.tsv')};raw.update(dict(fasta(V2/'challenge.faa')))
g0=R.parent/'CA_MAG_Alpha_Beta_Gamma_Eta_20261124/models/alpha_eta';G0=g0/'fits/homology70/final/model'

for f in (J/'public_refs').glob('*.faa'):raw[f.stem]=next(fasta(f))[1]
for f in (J/'public_refs').glob('*.tsv'):
 for r in rows(f):raw[r['Entry']]=r['Sequence']
al=Align.PairwiseAligner(mode='local',substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-11,extend_gap_score=-1)
def clean(s):return re.sub('[^ARNDCQEGHILKMFPSTWYVBZX*]','X',s)
refs={};rec=[];sites={}
def add(k,g,src,a,b,positions=(),offset=0,parent=None,activity='unmeasured',source='handoff'):
 s=raw[src][a-1:b];assert len(s)==b-a+1,(k,a,b)
 rec.append(dict(leaf=k,clade=g,record=src,parent=parent or src,domain_start=a,domain_end=b,offset=offset,domain_sha=sha(s),full_sha=sha(raw[src]),indices=','.join(map(str,positions)),letters=''.join(raw[src][p-offset-1]for p in positions),activity=activity,source=source))
 refs[k]=(g,clean(s));sites[k]=[p-offset-a for p in positions]
 if positions:assert all(0<=i<len(s) for i in sites[k]) and ''.join(s[i]for i in sites[k])==rec[-1]['letters']
def pdom(keys,m):
 inp=''.join('>'+k+'\n'+raw[k]+'\n'for k in keys)
 p=subprocess.run(['hmmsearch','--cpu','1','--noali','--domtblout','/dev/stdout','-o','/dev/null',str(H/f'models/pfam_{m}.hmm'),'-'],input=inp,text=True,capture_output=True,check=True)
 (wd/(m+'.domtbl')).write_text(p.stdout)
 return {x[0]:(int(x[19]),int(x[20]))for l in p.stdout.splitlines()if l and not l.startswith('#')and(x:=l.split()) and float(x[12])<.05 and float(x[13])>=20}
extraloci=''
if lane=='iota':
 assert sha(raw['TpLCIP63'])=='__CA_SHA256_003__'
 for i,(a,b)in enumerate([(82,201),(211,330),(340,459),(468,587)]):add('Tp'+str(i+1),'LCIP','TpLCIP63',a,b,activity='parent measured, not per repeat',source='published2017 Figure2/JGI264181')
 for i,(a,b)in enumerate([(29,148),(158,277)]):add('Pt'+str(i+1),'LCIP','PtIota',a,b,[121+129*i,136+129*i,198+129*i,200+129*i],56,'B7G7G0','measured construct','v2 challenge 57..353')
 add('All','MICAH','UNP_Q8YT18',54,201,[106,124,197,199],activity='measured parent')
 for i,(a,b)in enumerate([(10,161),(173,325),(337,489)]):add('Bn'+str(i+1),'MICAH','Bn86287',a,b,[486,503,584,586] if i==2 else [],99,activity='structural; parent evidence separate',source='7C5X')
 for k,(a,b)in pdom(['Camk2a','2F86','5IG4','5IG0','Tp135','Ta112','TpLCIP63','PtIota'], 'PF08332').items():
  if k not in ['TpLCIP63','PtIota']:add('X'+k,'hub'if k not in ['Tp135','Ta112']else 'uncertain',k,a,b,activity='CaMKII assembly; CA unmeasured' if k not in ['Tp135','Ta112'] else 'hypothesis only',source='RCSB or v2')
 assert all(r['letters']=='TYHS'for r in rec if r['indices'])
 assert len([k for k in refs if refs[k][0]=='hub'])>=3
 filt="""((sig in ('PF08332','PF27546','COG4875','COG4337') and passed) or origin='project1248')"""
 target='LCIP'
elif lane=='eta':
 assert (I/'eta/JOINS.json').exists()
 meta={r['seq_id']:r for r in rows(g0/'reference/reference_manifest.tsv')}
 for f in sorted(G0.glob('homology70_final_multi_core_*.faa'))+[G0/'homology70_final_single_core_eta_related_01.faa']:
  if '.msa.'in f.name:continue
  g='alpha' if 'core_alpha' in f.name else 'uncertain'if 'related'in f.name else 'eta'
  for i,(k,s)in enumerate(fasta(f)):
   if g=='alpha' and i>=3:break
   r=meta[k]; raw[k]=s
   pos=[int(x)for x in r['mapped_site_positions'].split(';')if x.isdigit()]
   add('R'+k[3:15],g,k,1,len(s),pos if len(pos)==3 else [],int(r['core_start'])-1,r['parent'],r['activity_evidence'],f.name)
 for k,pp in [('3B1B',[163,165,182]),('4X5S',[96,98,115]),('4G7A',[112,114,131]),('4XIX',[89,91,108])]:
  a,b=pdom(['PDB_'+k],'PF00194')['PDB_'+k];add('A'+k,'alpha','PDB_'+k,a,b,pp,source='PDB')
 filt="sig in ('PF00194','COG3338')"
 extraloci=""" union all select query_id,aa_sha256,model,start_aa,end_aa,cov,false from 'inputs/eta/reconciled.parquet'where end_aa-start_aa>=69"""
 target='eta'
elif lane=='cup':
 for g,keys in [('CupA',['P73393','Q7NLW4','A0ACS0KCQ1','A0A0H3K4V1','A1KYI1','6TJV_16']),('CupB',['P72840','Q7NIV1','A0A073CD36','A0A0H3K8S7','B1WPN6'])]:
  for k in keys:add('U'+k,g,k,1,len(raw[k]),activity='PCC6803 system'if k.startswith('P7') else 'complex structure' if k=='6TJV_16'else 'reference label',source='UniProt gene or PDB')
 filt="sig='PF10216' and passed"; target='CupA'
elif lane=='theta':
 for k,g in [('UNP_B7FR29','LCIB_positive'),('UNP_A0A173LZ50','LCIB_positive'),('UNP_Q75NZ1','LCIB_ND'),('UNP_Q0ZAI6','LCIB_ND'),('A5FAD5','uncertain'),('A5FB11','uncertain')]:
  a,b=pdom([k],'PF18599')[k]; add('U'+k,g,k,a,b,activity=g,source='PMID27911826 or unresolved paralog')
 filt="sig='PF18599' and passed";target='LCIB_positive'
elif lane=='delta':
 add('TWCA','TWCA','TWCA1',14,215,activity='measured parent')
 keys=[r['record']for r in rows(D/'reference_evidence.tsv') if 'delta' in r['reported_family'].lower() and raw.get(r['record'])]
 for k,(a,b)in pdom(keys,'PF10563').items():
  if sha(raw[k])!=sha(raw['TWCA1'])and len(refs)<24:add('U'+k,'uncertain',k,a,b)
 filt="sig='PF10563' and passed";target='TWCA'
elif lane=='zeta':
 add('Z1','CDCA','PDB_3BOE',1,len(raw['PDB_3BOE']),[41,93,103],parent='CDCA1')
 add('Z2','CDCA','PDB_3UK8',1,len(raw['PDB_3UK8']),[62,114,124],parent='CDCA1')
 filt="sig='PF18484' and passed";target='CDCA'
else:raise ValueError(lane)
if lane=='theta':
 for k,pp in [('5B5Y',[61,117,141]),('5B5X',[83,143,167]),('5K5W',[71,131,155]),('6KFS',[57,113,137])]:
  add('P'+k,'template','PDB_'+k,1,len(raw['PDB_'+k]),pp,source='PDB v3 positions')
if lane in ['theta','zeta']:assert all(r['letters']=='CHC'for r in rec if r['indices'])
tab(wd/'references.tsv',rec)
(wd/'panel.faa').write_text(''.join(f'>{k}\n{s}\n'for k,(g,s)in refs.items()))
put(wd/'design.json',dict(utc=now(),rules=sha((J/'RULES_v3.1.md').read_text()),primary=target,alignment='BLOSUM62 local 11/1; comparable >=70 pairs 50 score; target >=.70, 1.1 ratio; coordinate votes >=100 pairs 60 score for CHC; TY two domains with same site pair, >=70 pairs score 50',profiles='uncalibrated, recall only',domains='keep every domain, collapse >=50% overlap shorter to prioritized PF, COG or project, no shared residues between distinct repeats',trees='MAFFT, LG+G4 IQTree 42, EPA unmasked/full and >=.5 occupancy, pure clade internal edges, LWR>=.70 each, mixed/unresolved unassigned; parent removal, derep and balanced. No identical labelled reference.',software=sys.version))
print(now(),len(refs),collections.Counter(g for g,s in refs.values()))
doms=e(f"""select q.query_id,p.aa_sha256,sig,start_aa,end_aa,cov,coalesce(passed,false) passed from 'inputs/domain_pool.parquet'q join 'inputs/positions.parquet'p using(shard,query_id)where {filt} {extraloci} order by 1,4,5,3""").fetchall()
aa=dict(fasta(I/'selected.faa'))
if lane=='eta':
 for f in (I/'eta/missing').glob('*.faa'):
  for q,s in fasta(f):aa[sha(s)]=s
seqs={}
def uniq():
 for q,gg in itertools.groupby(doms,lambda x:x[0]):
  hits=sorted(gg,key=lambda x:(0 if x[2].startswith('PF')and x[6] else 1 if x[2].startswith('COG')and x[6] else 2 if x[2].startswith('PF') else 3 if x[2].startswith('COG') else 4 if 'domain'in x[2]else 5,-x[5],x[3],x[2]))
  groups=[]
  for h in hits:
   for group in groups:
    a,b=group[0][3:5];u,v=h[3:5]
    if 2*(min(b,v)-max(a,u)+1)>=min(b-a+1,v-u+1):
     group.append(h);break
   else:groups.append([h])
  groups.sort(key=lambda g:g[0][3])
  for i,g in enumerate(groups):
   _,hs,m,a,b,_,_=g[0];s=aa[hs]; assert a>=1 and b<=len(s),(q,a,b,len(s))
   if i and a<=groups[i-1][0][4]:a=(groups[i-1][0][4]+a)//2+1
   if i+1<len(groups)and b>=groups[i+1][0][3]:b=(b+groups[i+1][0][3])//2
   assert a<=b
   z=s[a-1:b];key='Q'+sha(z)[:20];assert seqs.setdefault(key,z)==z
   yield dict(query_id=q,aa_sha256=hs,dom=i+1,dom_count=len(groups),qid=key,aa_from=a,aa_to=b,lead=m,evidence='|'.join('%s:%s-%s'%(x[2],x[3],x[4])for x in g),lc_recall=any(x[2]in ['PF08332','COG4875']and x[6]for x in g),micah_recall=any(x[2]=='PF27546' and x[6]for x in g))
tab(wd/'domains.tsv',uniq());print(now(),'domains',len(seqs))
(wd/'regions.faa').write_text(''.join(f'>{k}\n{s}\n'for k,s in sorted(seqs.items())))
del aa,doms
def calc(key):
 q=clean(seqs[key]);res=[];votes={};best={};hits=[];conf=[]
 for k,(g,s) in refs.items():
  if min(len(s),len(q))<70:continue
  if al.score(s,q)<50:continue
  aa=al.align(s,q);a=aa[0];idx=a.indices;paired=((idx[0]>=0)&(idx[1]>=0));n=int(paired.sum())
  if n<70:continue
  pos=dict(zip(idx[0,paired].tolist(),idx[1,paired].tolist()));score=int(a.score)
  cov=n/len(s);ident=round(sum(s[i]==q[j]for i,j in pos.items())/a.shape[1],5)
  h=(score,cov,k,n,ident)
  if sites[k]:
   xs=[pos.get(i,-1)+1 for i in sites[k]];lt=''.join(q[i-1]if i else '-'for i in xs)
   if lane not in ['theta','zeta'] or (n>=100 and score>=60):votes[k]=(xs,lt)
  if g=='template':continue
  hits.append((k,score,n,round(cov,5),ident))
  if q==s:conf.append(k);continue
  if g not in best or h>best[g]:best[g]=h
  if cov>=.7 and ('T'+g not in best or h>best['T'+g]):best['T'+g]=h
 def classify(g):
  a=best.get('T'+g,(0,0,'',0,0));b=max([best[v]for v in best if v!=g and v in cats]+[(0,0,'',0,0)])
  return [a[2],a[0],round(a[1],5),b[2],b[0],a[0]>0 and a[0]>=1.1*b[0],b[0]==0]
 def pocket(x,y):
  a,u=votes.get(x,([0]*4,'----'));b,v=votes.get(y,([0]*4,'----'))
  return ''.join(u[i]if a[i]and a[i]==b[i]else '-'for i in range(4))
 vv=collections.Counter(tuple(v[0])for v in votes.values()if v[1]=='CHC');chc=sum(v>=2 for v in vv.values())
 return [key,len(q),*classify(target),*classify('MICAH' if lane=='iota' else 'CupB'if lane=='cup'else 'alpha'),pocket('Pt1','Pt2') if lane=='iota'else '',pocket('All','Bn3')if lane=='iota'else '',chc,','.join(conf),json.dumps(votes,separators=(',',':')),json.dumps(hits,separators=(',',':'))]
cats=set(g for g,s in refs.values())
cols=['qid','length']+[p+k for p in ('','alt_')for k in ('ref','score','cov','rival','other','competitive','no_other')]+['pt','bn','chc_groups','self_leaf','positions','comparisons']
chunk=2000
keys=sorted(seqs)
def work(j):
 p=wd/f'part{j:07d}.tsv'
 if p.exists():return
 with p.with_suffix('.pending').open('w')as f:
  f.write('\t'.join(cols)+'\n')
  for k in keys[j:j+chunk]:f.write('\t'.join(map(str,calc(k)))+'\n')
 p.with_suffix('.pending').replace(p)
with mp.get_context('fork').Pool(min(44,len(os.sched_getaffinity(0))-1))as pool:
 for i,z in enumerate(pool.imap_unordered(work,range(0,len(keys),chunk))):
  if i%10==0:print(now(),i)
dump(c,f"""select *from read_csv('{wd}/part*.tsv',delim='\t',header=true,quote='',all_varchar=true)""",str(wd/'matches.parquet'))
dump(c,f"""select *from read_csv('{wd}/domains.tsv',delim='\t',header=true,quote='',all_varchar=true)""",str(wd/'domains.parquet'))
res=e(f"""select count(*),count(*)filter(where competitive::bool),count(*)filter(where competitive::bool and starts_with(pt,'TY')),count(*)filter(where starts_with(bn,'TY')),count(*)filter(where self_leaf is not null) from '{wd}/matches.parquet'""").fetchone()
assert res[0]==len(seqs);print(now(),res)
put(wd/'DONE.json',dict(utc=now(),counts=res))

