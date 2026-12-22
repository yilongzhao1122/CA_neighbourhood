from features import *
from Bio import AlignIO,Phylo
from io import StringIO
import concurrent.futures as ft
os.chdir('controls')
lock=json.load(open('FROZEN.json'))
for nm,h in lock['checksums'].items():assert hashlib.sha256(Path(nm).read_bytes()).hexdigest()==h
allseq=dict(fasta('all.faa'));cands=dict(fasta('new.faa'));x=list(rows('exposure.tsv'));hits=collections.defaultdict(dict);rps=collections.defaultdict(list)
def run(cmd,out=None):
 with open('commands.log','a')as f:
  print(now(),list(map(str,cmd)),file=f,flush=True)
  if out:
   with open(out,'w')as of:subprocess.run(cmd,stdout=of,stderr=f,check=True)
  else:subprocess.run(cmd,stdout=f,stderr=f,check=True)
bin=Path('__CA_ENVIRONMENTS__/annot-test/bin')
for r in rows(D/'model_registry.tsv'):
 m=r['model'];fn=Path(m+'.dom')
 if m not in ['PF00194','PF00484','PF20686','PF18599','PF27546','PF06426','PF12464','PF10563','PF18484','NF040597','gamma_experimental_v2','rps','rps_probe']:continue
 if m.startswith('rps'):
  info=json.load(open(r['path']))
  if not fn.exists():run(['__CA_ENVIRONMENTS__/ca_mining/bin/rpsblast','-query','new.faa','-db',info['reference'],'-num_threads','2','-evalue','0.01','-outfmt','6 qseqid sseqid evalue bitscore qstart qend sstart send slen','-out',fn])
  for l in fn.read_text().splitlines():
   k,sub,ev,bs,lo,hi,u,v,sz=l.split()
   if info['subject_ids'][sub] in ['COG0663','cd00710','cd04645']:rps[k].append((info['subject_ids'][sub],int(lo),int(hi),(int(v)-int(u)+1)/int(sz),float(ev)))
  continue
 if not fn.exists()or '# [ok]'not in fn.read_text():run([bin/'hmmsearch','--cpu','1',*r['flags'].split(),'--noali','--domtblout',fn,'-o',m+'.log',r['path'],'new.faa'])
 for l in fn.read_text().splitlines():
  if l.startswith('#'):continue
  z=l.split();k=z[0];cov=(int(z[16])-int(z[15])+1)/int(z[5])
  if cov>=.6 and m not in hits[k]:hits[k][m]=[int(z[19]),int(z[20]),'']
 idx={'PF00194':[86,88,111],'PF00484':[6,62,65,8,10],'PF20686':[19,87,98,21,23],'NF040597':[116,152,157],'gamma_experimental_v2':[116,152,157]}.get(m)
 if idx:
  dom={k:cands[k][v[m][0]-1:v[m][1]]for k,v in hits.items()if m in v}
  if not dom:continue
  fas(m+'.fa',dom)
  if not Path(m+'.sto').exists():run([bin/'hmmalign','--outformat','Stockholm','-o',m+'.sto',r['path'],m+'.fa'])
  a=AlignIO.read(m+'.sto','stockholm');states=[i for i,z in enumerate(a.column_annotations['reference_annotation'])if z not in '.- ']
  for row in a:hits[row.id][m][2]=''.join(row.seq[states[j-1]]for j in idx).upper()
def tree(src,name,aligned):
 d=Path(name);d.mkdir(exist_ok=True)
 if name.startswith('drop'):
  rf=src/'reference.afa';tr=src/'reference.afa.treefile';iq=src/'reference.afa.iqtree'
 else:rf=src/'reference.trim.afa';tr=src/'reference.treefile';iq=src/'reference.iqtree'
 spec=next(l.split(' -m "')[1].split('"')[0]for l in iq.read_text().splitlines()if l.startswith('--alisim ') and ' -m "'in l).replace('+I{','+IU{')
 out=d/'epa_result.jplace'
 if not out.exists():run([O/'tools/epa-ng-env/bin/epa-ng','--ref-msa',rf,'--tree',tr,'--query',aligned,'--model',spec,'--threads','1','--outdir',d,'--no-heur','--no-pre-mask','--filter-min-lwr','0','--filter-max','100','--precision','10'])
 u=json.load(open(out));tr=Phylo.read(StringIO(re.sub(r'\{([0-9]+)\}',r'[ed=\1]',u['tree'])),'newick')
 nodes={n.name for n in tr.get_terminals()};neg={s for s in nodes if s.startswith(('COS_','CS2_'))};hyd={}
 for node in tr.find_clades():
  if node.comment:
   a={z.name for z in node.get_terminals()};hyd[int(node.comment[3:])]=a<=neg or (nodes-a)<=neg
 rr=[]
 for h in u['placements']:
  z=max(h['p'],key=lambda x:x[1]);delta=max(v[1]for v in h['p']if not hyd[v[0]])-max(v[1]for v in h['p']if hyd[v[0]])
  for k in h['n']:rr.append(dict(id=k,tree=name,edge=z[0],weight=z[2],hyd=hyd[z[0]],delta=delta))
 return rr
beta={k:cands[k][v['PF00484'][0]-1:v['PF00484'][1]]for k,v in hits.items()if 'PF00484'in v and v['PF00484'][2].startswith('CHC')}
fas('beta.faa',beta);job=[]
for src,n in [(S/'beta_tree/amendment_v2_routeA','old'),(T,'new')]:
 if not Path(n+'.aln').exists():run(['__CA_ENVIRONMENTS__/ca-hmm/bin/mafft','--addfragments','beta.faa','--keeplength','--thread','2',src/'reference.trim.afa'],n+'.aln')
 f=dict(fasta(n+'.aln'));assert all(f[k]==s for k,s in fasta(src/'reference.trim.afa'))
 fas(n+'.fa',{k:f[k]for k in beta});job.append((src,n,n+'.fa'))
for n in json.load(open('../beta/design.json'))['units']:job.append((B/'beta'/n,'drop_'+n,'new.fa'))
with ft.ThreadPoolExecutor(5)as pool:trees=sum(list(pool.map(lambda j:tree(*j),job)),[])
tab('external_placements.tsv',trees)
def external(l,k,s):
 import panel
 panel.prep(l);_,_,v,d=panel.assess((k,s));return classify(l,json.loads(v),json.loads(d))
out=[]
for r in x:
 k=r['id'];l=r['family'];s=allseq[k];f=hits[k];geo={};screen=rule=anc=None;note=''
 if l in template:geo=external(l,k,s)
 if l=='beta':
  screen='PF00484'in f;t=[i for i in trees if i['id']==k];native=[i for i in t if i['tree']in ('old','new')];jack=[i for i in t if i not in native]
  anc=len(native)==2 and all(i['weight']>=.7 and not i['hyd'] for i in native)
  rule=bool(screen and f['PF00484'][2]=='CHCDR' and geo['site_ok'] and geo['support'] and len(jack)==10 and not any(i['hyd']and i['weight']>=.7 for i in native)and not any(i['hyd'] for i in jack)and (any(i['weight']>=.7 for i in native)or min(i['delta']for i in jack)>=math.log(100)))
 elif l=='gamma':
  v=rps[k];m1=list(re.finditer('(?=N.Q.....H)',s));m2=list(re.finditer('(?=H....H)',s));dual=any(all(any(z[0]==n and z[1]<=i.start()+1 and z[2]>=j.start()+6 for z in v)for n in ['cd00710','COG0663']) for i in m1 for j in m2 if j.start()>=i.start()+9)
  co=geo['sites'].split(',');extended=bool(co[0]and any(min(i[2],j[2])-max(i[1],j[1])+1>=90 and max(i[1],j[1])<=int(co[0]) and min(i[2],j[2])>=int(co[-1]) for i in v for j in v if i[0]=='COG0663'and j[0]=='cd00710'and min(i[3],j[3])>=.6))
  screen=dual or extended;anc=any(f.get(j,[0,0,''])[2]=='HHH'for j in ('NF040597','gamma_experimental_v2'));rule=screen and geo['site_ok']and geo['support'] and not set(f)&{'PF06426','PF12464'};note='external sequence decision before MAG-only placement and scaffold exclusions'
 elif l=='alpha':
  screen='PF00194'in f
  tri=[]
  for nm,idx in {'3B1B':(163,165,182),'4X5S':(96,98,115),'4G7A':(112,114,131),'4XIX':(89,91,108)}.items():
   u=pair(s,pdb[nm],idx)
   if u[2]>=100 and u[3]>=60 and u[5].startswith('HHH:'):tri.append(u[5])
  nv=max(collections.Counter(tri).values(),default=0);anc=screen and f['PF00194'][2]=='HHH';rule=screen and (anc and nv>=2 or nv==4)
 elif l=='theta_LCIB':
  if k in cands:screen='PF18599'in f
  else:note='prior exact exposure, not rescored'
 elif l.startswith('iota'):
  screen='PF27546'in f;note='MICAH only. LCIP63 assessed separately'
 out.append(dict(**r,family_test=screen,old_core=anc,v3_sequence=rule,structural=geo.get('site_ok',''),pos=geo.get('best_positive',''),comp=geo.get('best_competitor',''),hits=json.dumps(f),cdd=json.dumps(rps[k]),note=note))
 print(k,screen,anc,rule,geo.get('site_ok',''),geo.get('support',''))
tab('outcomes.tsv',out)
put('CHECKED.json',dict(utc=now(),n=len(out),placements=len(trees),frozen=sha(Path('FROZEN.json').read_text())))
