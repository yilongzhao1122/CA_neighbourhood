from features import *
import panel
os.chdir('controls')
p=HY/'v4_natural_pairs'
y=dict(fasta(p/'inputs/native_pair.faa'));z=dict(fasta(p/'inputs/assay_pair.faa'))
q={'NcoCA':dict(fasta('NcoCA.faa'))['NcoCA']}
assert len(q['NcoCA'])==188
meta=[dict(id='NcoCA',family='gamma',parent='NcoCA_188',endpoint='positive',scope='Fig1 transcribed, parent length 188, not sequence-verified construct',locator='https://doi.org/10.3109/14756366.2015.1069289',sequence_locator='https://flore.unifi.it/bitstream/2158/1008352/1/1-s2.0-S0960894X15006721-main.pdf#page=2')]
for r in rows(p/'results/assay_parents.tsv'):
 for suf,seq in [('parent',y[r['key']]),('coded',z[r['coded_sha256']])]:
  k=r['parent']+'_'+suf;q[k]=seq;meta.append(dict(id=k,family='iota',parent=r['protein'],endpoint=r['result'],scope=suf+' non-peer-reviewed challenge; two preparations share study',locator=r['original_assay_url'],sequence_locator=str(p/'results/assay_parents.tsv')))
for k,v in [('PtLCIB4',dict(fasta('all.faa'))['PtLCIB4'])]:
 q[k]=v;meta.append(dict(id=k,family='theta',parent='BAV00141.1',endpoint='positive',scope='exact legacy sequence, diagnostic',locator='https://doi.org/10.1073/pnas.1616294113',sequence_locator='exposure.tsv'))
for r in meta:r['seqsha']=sha(q[r['id']])
tab('supplement.tsv',meta);fas('supplement.faa',{k:s for k,s in q.items()if k!='PtLCIB4'})
ex=collections.defaultdict(list)
for row in rows(D/'reference_evidence.tsv'):
 if row['sha256']in seq:
  t=seq[row['sha256']]
  for k,s in q.items():
   a=pair(s,t)if len(t)<=len(s)else pair(t,s)
   if min(a[0]/.5,a[1]/.8)>=1 or s in t or t in s:ex[k].append(row['record'])
for k,s in fasta(HY/'v37_complete_controlled_hmm/inputs/seed_sequences.faa'):
 for i,t in q.items():
  if s in t or t in s:ex[i].append('v37_training')
for i,t in fasta(S/'models/COG4337_native_members.faa'):
 for k,s in q.items():
  if t in s or s in t:ex[k].append('COG4337_train')
if not Path('SUPPLEMENT_LOCK.json').exists():put('SUPPLEMENT_LOCK.json',dict(utc=now(),exposure=ex,records=meta,method='unchanged, same publication transcription as PhaCA, unknown CDD training'))
# PtLCIB4 is identical to diversity A0A173LZ68. Reuse if original available.
print('exposure',dict(ex))
h=collections.defaultdict(list);cd=collections.defaultdict(list)
for r in rows(D/'model_registry.tsv'):
 m=r['model'];fn=Path('extra_'+m+'.dom')
 if m not in ['PF18599','PF27546','PF06426','PF12464','PF10563','PF18484','NF040597','gamma_experimental_v2','rps','rps_probe','iota_COG4337_self']:continue
 if m.startswith('rps'):
  info=json.load(open(r['path']))
  if not fn.exists():subprocess.run(['__CA_ENVIRONMENTS__/ca_mining/bin/rpsblast','-query','supplement.faa','-db',info['reference'],'-num_threads','2','-evalue','0.01','-outfmt','6 qseqid sseqid evalue bitscore qstart qend sstart send slen','-out',fn],check=True)
  for l in fn.read_text().splitlines():
   k,sub,ev,bs,lo,hi,u,v,sz=l.split()
   if info['subject_ids'][sub] in ['COG0663','cd00710','cd04645','COG4337','COG4875']:cd[k].append((info['subject_ids'][sub],int(lo),int(hi),(int(v)-int(u)+1)/int(sz),float(ev)))
  continue
 if not fn.exists():subprocess.run(['__CA_ENVIRONMENTS__/annot-test/bin/hmmsearch','--cpu','1',*r['flags'].split(),'--noali','--domtblout',fn,'-o','extra_'+m+'.log',r['path'],'supplement.faa'],check=True)
 for l in fn.read_text().splitlines():
  if l.startswith('#'):continue
  z=l.split();k=z[0];cov=(int(z[16])-int(z[15])+1)/int(z[5])
  if cov>=.6:h[k].append(m)
h['PtLCIB4']=next(r['matches'].split('|')for r in rows(D/'diversity_tests.tsv')if r['sha256']==sha(q['PtLCIB4']))
panel.prep('gamma')
for r in meta:
 k=r['id'];r.update(hmm='|'.join(h[k]),rps=json.dumps(cd[k]),exposure='|'.join(ex[k]),structure='',support='',best_pos='',best_comp='')
 if k=='NcoCA':
  _,_,geo,sim=panel.assess((k,q[k]));u=classify('gamma',json.loads(geo),json.loads(sim))
  r.update(structure=u['site_ok'],support=u['support'],best_pos=u['best_positive'],best_comp=u['best_competitor'])
 print(k,r['hmm'],r['structure'],r['support'],r['best_pos'],r['best_comp'])
tab('../deliverables/supplement.tsv',meta)
put('SUPPLEMENT_CHECK.json',dict(utc=now(),tested=len(meta)))
