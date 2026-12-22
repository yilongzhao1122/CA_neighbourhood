from geom import *
import io,concurrent.futures as ft,subprocess,math
from Bio import Phylo
EPA=O/'tools/epa-ng-env/bin/epa-ng'
MAFFT='__CA_ENVIRONMENTS__/ca-hmm/bin/mafft'
motors=4
def do(d,cmd,name,stdout=None):
 d.mkdir(exist_ok=True,parents=True);d=d.resolve()
 cmd=list(map(str,cmd));t=d/(name+'.json')
 if t.exists()and load(t)['rc']==0:
  assert load(t)['cmd']==cmd
  return
 with open(d/(name+'.log'),'a')as log:
  if stdout:
   with open(stdout.with_suffix('.partial'),'w')as f:rc=subprocess.run(cmd,cwd=d,stdout=f,stderr=log).returncode
   if not rc:stdout.with_suffix('.partial').replace(stdout)
  else:rc=subprocess.run(cmd,cwd=d,stdout=log,stderr=log).returncode
 put(t,dict(utc=now(),cmd=cmd,rc=rc))
 if rc:raise RuntimeError((d,name,rc,(d/(name+'.log')).read_text()[-480:]))
def hmm(d,hmm,qs):
 d.mkdir(exist_ok=True,parents=True)
 seq={}
 for i in range(0,len(qs),1300):
  part=dict(list(qs.items())[i:i+1300]);p=d/('msa%d'%i);p.mkdir(exist_ok=True)
  writefaa(p/'q.faa',part.items())
  do(p,['hmmalign','--outformat','Pfam',str(hmm.resolve()),'q.faa'],'add',p/'add.sto')
  lines=(p/'add.sto').read_text().splitlines()
  rf=next(l.split()[-1]for l in lines if l.startswith('#=GC RF'))
  mask=[idx for idx,t in enumerate(rf) if t not in '.- ']
  for l in lines:
   if not l or l[0]in '#/':continue
   k,s=l.split();assert k in qs and ''.join(z for z in s if z.isalpha()).upper()==qs[k]
   seq[k]=''.join(s[j].upper().replace('.','-')for j in mask)
 assert seq.keys()==qs.keys()
 return seq
def add_mafft(d,ref,qs):
 d.mkdir(exist_ok=True,parents=True);writefaa(d/'add.faa',qs.items())
 do(d,[MAFFT,'--addfragments','add.faa','--keeplength','--thread','3',ref.resolve()],'mafft',d/'aligned.afa')
 ref0=fasta(ref);out=fasta(d/'aligned.afa')
 for k,s in ref0.items():assert out.pop(k)==s
 assert out.keys()==qs.keys();return out
def sides(nw):
 tree=Phylo.read(io.StringIO(re.sub(r'\{(\d+)\}',r'[E\1]',nw)),'newick')
 tot=frozenset(k.name for k in tree.get_terminals())
 e={}
 for node in tree.find_clades():
  if not node.comment:continue
  a=frozenset(k.name for k in node.get_terminals());n=int(node.comment[1:]);e[n]=(a,tot-a)
 assert len(e)==2*len(tot)-3
 return e
def epa(d,ref,tr,iq,queries,mode,ec,cut=40,model=''):
 d.mkdir(exist_ok=True,parents=True);refseq=fasta(ref);N=len(next(iter(refseq.values())))
 assert all(len(v)==N for v in queries.values()),(d,N,{len(s)for s in queries.values()})
 n={k:sum(aa not in '-X?'for aa in s) for k,s in queries.items()}
 chosen={k:v for k,v in queries.items()if n[k]>=cut}
 write(d/'aligned.tsv',({'key':k,'aligned':v,'width':N,'retained':int(k in chosen),'exact_ref':','.join(y for y,x in refseq.items()if x==queries[k])}for k,v in n.items()))
 if not chosen:return {}
 if not model:model=next(l.split(' -m "')[1].split('"')[0]for l in iq.read_text().splitlines()if l.startswith('--alisim ')and ' -m "'in l).replace('+I{','+IU{')
 writefaa(d/'in.afa',sorted(chosen.items()))
 if not (d/'epa.json').exists()and (d/'epa_result.jplace').exists():assert False,d
 do(d,[EPA,'--ref-msa',ref.resolve(),'--tree',tr.resolve(),'--query','in.afa','--model',model,'--threads','3','--outdir',d.resolve(),'--no-heur','--no-pre-mask','--filter-min-lwr','0','--filter-max','500','--precision','12'],'epa')
 data=load(d/'epa_result.jplace');edge=sides(data['tree'])
 if mode=='beta':
  neg={s for s in refseq if s.startswith(('COS_','CS2_'))};assert neg
  directions={j:'hydrolase'if a<=neg or b<=neg else 'other'for j,(a,b)in edge.items()}
 else:
  directions={}
  for j,(a,b)in edge.items():
   assert a in ec or b in ec,(d,j,a)
   directions[j]=ec[a]if a in ec else ec[b]
 write(d/'edge_reference.tsv',({'edge':k,'evidence':v,'original_side':','.join(sorted(edge[k][0]))}for k,v in directions.items()))
 ei,li,wi=(data['fields'].index(k)for k in ['edge_num','likelihood','like_weight_ratio'])
 res={}
 for z in data['placements']:
  vals=z['p'];u=max(vals,key=lambda v:v[li]);best=directions[int(u[ei])];w=collections.Counter()
  for v in vals:w[directions[int(v[ei])]]+=v[wi]
  assert abs(sum(w.values())-1)<1e-5
  if mode=='beta':
   delta=max(v[li]for v in vals if directions[int(v[ei])]=='other')-max(v[li]for v in vals if directions[int(v[ei])]=='hydrolase')
  else:delta=None
  label=max(w,key=w.get);call=label if label not in ('unassigned','','NA') and w[label]>=.7 else 'limited'
  if mode=='gamma':call=best if u[wi]>=.7 else 'low_weight'
  for key in z.get('n',[])or [i[0]for i in z['nm']]:
   res[key]=dict(uid=key,top=best,edge=int(u[ei]),lwr=u[wi],delta=delta,group_call=call,group_mass=w[label],inside=json.dumps(w,sort_keys=True))
 assert set(res)<=set(queries)
 write(d/'placed.tsv',res.values())
 put(d/'recipe.json',dict(ref=ref,tree=tr,source_model=iq,ref_sha=sha(ref),tree_sha=sha(tr),mode=mode,returned=len(res),n=len(queries),placed=sha(d/'epa_result.jplace')))
 return res
def beta(d,qs):
 if not qs:return {}
 old=O/'s1_anchors/beta_tree/amendment_v2_routeA';new=M/'beta_reference_extension_20261214'
 mi={}
 for k,x in [('old',old),('new',new)]:
  mi[k]=add_mafft(d/k,x/'reference.trim.afa',qs)
 jobs=[]
 for k,x in [('old',old),('new',new)]:
  jobs.append((k,x/'reference.trim.afa',x/'reference.treefile',x/'reference.iqtree',mi[k]))
 for k in load(A/'beta/design.json')['units']:
  x=A/'beta'/k
  jobs.append(('drop_'+k,x/'reference.afa',x/'reference.afa.treefile',x/'reference.afa.iqtree',mi['new']))
 assert len(jobs)==12
 def run(j):
  k,r,t,i,q=j
  return k,epa(d/k,r,t,i,q,'beta',{},1)
 with ft.ThreadPoolExecutor(motors)as ex:raw=dict(ex.map(run,jobs))
 out={}
 for key in qs:
  a=[x[key]for k,x in raw.items() if k in ('old','new')and key in x]
  j=[x[key]for k,x in raw.items() if k.startswith('drop')and key in x]
  veto=any(x['lwr']>=.70 and x['top']=='hydrolase'for x in a)
  clear=any(x['lwr']>=.7 and x['top']=='other' for x in a)
  flip=sum(x['top']=='hydrolase'for x in j)
  margin=min([x['delta']for x in j],default=-1e6)
  out[key]=dict(uid=key,veto=int(veto),clear=int(clear),reversal=flip,drop_count=len(j),margin=margin,accepted=int(not veto and len(a)==2 and len(j)==10 and not flip and(clear or margin>=math.log(100))))
 write(d/'beta_checks.tsv',out.values());return out
def gamma(d,qs):
 if not qs:return {}
 v2=M/'anchor_v2/gamma_branch'
 inp=hmm(d,Path(models['NF040597']['path']),qs);m=load(v2/'columns.json')
 aln={k:''.join(s[i]for i in m)for k,s in inp.items()}
 ec={frozenset(r['shorter_side'].split('|')):r['reference_side']for r in read(v2/'edges.tsv')}
 return epa(d,v2/'ref.afa',v2/'ref.afa.treefile',v2/'ref.afa.iqtree',aln,'gamma',ec,math.ceil(.6*len(m)))
def special(d,typ,qs,style='hmm'):
 if not qs:return {}
 root=V/'classify'/typ/'phylo'
 def run(p):
  q=add_mafft(d/p.name,p/'ref.afa',qs) if style=='mafft'else hmm(d/p.name,p/'map.hmm',qs)
  rst={}
  for tag in (['occ50','all']if p.name=='core'else ['occ50']):
   base=p/tag
   if not (base/'reference.afa').is_file():continue
   idx=[i for i,ch in enumerate((base/'mask.txt').read_text().strip())if ch=='1']
   inp={k:''.join(s[i]for i in idx)for k,s in q.items()}
   ec={frozenset(t['sideA'].split(',')):t['clade']for t in read(base/'branches.tsv')}
   rst[tag]=epa(d/p.name/tag,base/'reference.afa',base/'reference.afa.treefile',base/'reference.afa.iqtree',inp,typ,ec)
  return p.name,rst
 jobs=sorted(p.parent for p in root.glob('*/map.hmm') if (p.parent/'occ50/branches.tsv').exists())
 with ft.ThreadPoolExecutor(motors)as ex:sets=dict(ex.map(run,jobs))
 out={}
 for q in qs:
  v={k+'/'+t:rr.get(q,{}).get('group_call','unplaced')for k,x in sets.items()for t,rr in x.items()}
  label=v.get('core/occ50','limited') if v.get('core/occ50')==v.get('core/all')else 'limited'
  rev=[k for k,j in v.items()if not k.startswith('core/')and j not in ('limited','unplaced',label)]
  out[q]=dict(uid=q,group0=label,stable=label if not rev else 'limited',reversed=','.join(rev),details=json.dumps(v))
 write(d/'special.tsv',out.values())
 return out

def branch(d,typ,qs):
 if not qs:return {}
 p=B/'s4'/typ
 if not (p/'place_core50/map.hmm').exists():return {}
 x=hmm(d,p/'place_core50/map.hmm',qs)
 model=load(p/'core50.compat.json')
 assert model['difference']<=.01
 ec={frozenset(z['tips'].split(',')):z['terminal_strong']or 'unassigned'for z in read(p/'branch_core50/edges.tsv')}
 return epa(d,p/'core50.afa',p/'core50.treefile',p/'core50.compat.json',x,'v4',ec,40,model['epa_model'])
def place(n,gg):
 d=Path('place',n);d.mkdir(exist_ok=True,parents=True)
 recipe=d/'request.json'
 if recipe.exists():assert load(recipe)['groups']==gg
 else:put(recipe,dict(utc=now(),groups=gg))
 if (d/'DONE.json').exists():return
 seq={};tab={};extra={};allseq={}
 for g in gg:
  wd=Path('ca',g);stamp=load(wd/'GEOMETRY.json');assert stamp['pre']==sha(wd/'pre.tsv')
  seq.update(fasta(wd/'domains.faa'));allseq.update(fasta(wd/'full.faa'))
  for r in read(wd/'pre.tsv'):
   if r['lane']=='theta_LCIB':extra[r['uid']]=r
   tab[r['uid']]=r
 assert len(seq)==len(tab)
 def get(lanes,raw=False,env=False):
  x={}
  for k,r in tab.items():
   if r['lane']not in lanes.split()or (not raw and r['preliminary']!='1'):continue
   s=allseq[r['qid']][int(r['env_lo'])-1:int(r['env_hi'])]if env else seq[k]
   x[k]=re.sub('[^ARNDCQEGHILKMFPSTWYVBZX]','X',s)
  return x
 print(now(),gg,len(seq),'beta',len(get('beta')),flush=True)
 bt=beta(d/'beta_v3',get('beta',env=True))
 ga=gamma(d/'gamma_v2',get('gamma'))
 alerts=set()
 if ga or get('gamma',True):
  x={k:allseq[r['qid']]for k,r in tab.items()if r['lane']=='gamma'}
  writefaa(d/'gammas.faa',x.items())
  do(d,['hmmsearch','--cpu','2','--domtblout','pirsf.tsv','--noali','-E','1e-5','-Z','18000000','-o','/dev/null',R/'reference/exported_models/pirsf_PIRSF037250.hmm','gammas.faa'],'pirsf')
  for l in (d/'pirsf.tsv').read_text().splitlines():
   if not l.startswith('#'):
    t=l.split()
    if float(t[6])<=1e-5 and (int(t[16])-int(t[15])+1)/int(t[5])>=.6:alerts.add(t[0])
 print(now(),'beta and gamma complete',len(bt),len(ga),len(alerts),flush=True)
 c=special(d/'cup','cup',get('Cup'))
 u=special(d/'theta','theta',get('theta_LCIB'))
 hh=special(d/'eta','eta',get('HHQ'))
 ii=special(d/'iota','iota',get('iota_LCIP iota_MICAH'))
 im=special(d/'iota_projected','iota',get('iota_LCIP'),'mafft')
 from geom import other
 theta={}
 for k in extra:
  cand=compete('theta',seq[k])[0];best={}
  for label in ('LCIB_positive','LCIB_ND'):
   pos=max([v[0]for j,v in cand.items() if other['theta'][j][0]==label and v[2]>=.7]or[0])
   ng=max([v[0]for j,v in cand.items() if other['theta'][j][0]!=label]or[0])
   best[label]=bool(pos and 10*pos>=11*ng)
  theta[k]=best
 put(d/'theta_scores_corrected.json',theta)
 print(now(),'special complete',len(c),len(u),len(hh),len(ii),len(im),flush=True)
 trees={'alpha_HHQ':'alpha HHQ','beta':'beta','gamma':'gamma','theta':'theta_LCIB','CsoSCA':'CsoSCA','iota_MICAH':'iota_MICAH','delta':'delta','iota_LCIP':'iota_LCIP','zeta':'zeta'}
 def classify(typ):
  return branch(d/'branches'/typ,typ,get(trees[typ]))
 br={}
 with ft.ThreadPoolExecutor(motors)as ex:
  for v in ex.map(classify,trees):br.update(v)
 decisions=[]
 for k,r in tab.items():
  lane=r['lane'];accepted=r['preliminary']=='1';why=r['reason'];btrow=bt.get(k,{});gam=ga.get(k,{});cup=c.get(k,{}).get('stable','');l1=ii.get(k,{}).get('stable','');l2=im.get(k,{}).get('stable','');th=u.get(k,{}).get('stable','')
  code={'CsoSCA':'beta','Cup':'CupAB'}.get(lane,lane)
  subtype=lane;evidence='compatible'
  if lane=='beta' and accepted:
   accepted=bool(btrow.get('accepted',0))
   why='member_reference_supported' if accepted else 'hydro_veto'if btrow.get('veto')else'withdrawal_flip' if btrow.get('reversal') else 'uncertain_tree'
   evidence='member_specific_no_MAG_representative'
  if lane=='CsoSCA'and accepted:why='special_PF20686_CHCDR_competition';evidence='homolog_no_MAG_representative_veto'
  if lane=='gamma'and accepted:
   if k in alerts or gam.get('group_call')=='transferase':accepted=False;why='gamma_veto'
   elif gam.get('group_call')=='conditional_non_detection':why='conditional_non_detection_nearby'
   evidence='dual_motif_or_extended_plus_templates'
  if lane=='Cup':subtype=cup if (cup=='CupA'and r['margin_pass']=='1')or(cup=='CupB'and r['second_pass']=='1')else'Cup_unresolved'
  if lane=='iota_LCIP'and accepted:
   accepted=l2=='LCIP'and l1 not in ('hub','MICAH');why='dual_projection_LCIP' if accepted else 'unresolved_LCIP'
  if lane=='theta_LCIB':
   subtype='theta_position_compatible'if th=='LCIB_positive'and r['strong_sites']=='1'and theta[k]['LCIB_positive']else 'theta_family'
  if lane=='HHQ':evidence='site_pattern_only'
  if lane in ('delta','zeta','DabA','Cup','iota_MICAH','theta_LCIB'):evidence='family_domain'
  b=br.get(k,{})
  decisions.append(dict(uid=k,qid=r['qid'],lane=lane,code=code,model=r['model'],subtype=subtype,lo=r['lo'],hi=r['hi'],accepted=int(accepted),reason=why,evidence=evidence,tree=b.get('group_call','unplaced'),inside=b.get('group_mass',''),edge=b.get('edge',''),lwr=b.get('lwr',''),gamma_side=gam.get('group_call',''),pirsf=int(k in alerts),cup_tree=cup,iota_tree=l1,iota_projection=l2,theta_tree=th,hhq_tree=hh.get(k,{}).get('stable',''),bb_veto=btrow.get('veto',''),bb_rev=btrow.get('reversal',''),bb_min=btrow.get('margin',''),primary_hmm=r['model_sites'],aa_sha256=r['aa_sha256']))
 write(d/'decisions.tsv',decisions)
 co=collections.Counter(z['code']for z in decisions if z['accepted']);print(now(),n,co,flush=True)
 put(d/'DONE.json',dict(utc=now(),request=sha(recipe),groups=gg,script=sha(__file__),accepted_domains=co,all_domains=len(seq),decisions=sha(d/'decisions.tsv')))
if __name__=='__main__':place(sys.argv[1],sys.argv[2:])
