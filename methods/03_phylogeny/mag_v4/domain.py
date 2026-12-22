from common import *
from Bio.SeqIO.FastaIO import SimpleFastaParser
import statistics,math
def fa(p):
 with open(p) as f:return {h.split()[0]:s.rstrip('*').upper() for h,s in SimpleFastaParser(f)}
def writefa(p,items):atomic(p,''.join('>'+k+'\n'+s+'\n' for k,s in items))
def tsv(p):
 with open(p,encoding='utf-8-sig') as f:return list(csv.DictReader(f,delimiter='\t'))
def clean(s):return re.sub('[^ARNDCQEGHILKMFPSTWYV]','X',s)
root=Path('s4');root.mkdir(exist_ok=True)
if __name__=='__main__':
 c=db(5);e=c.execute
 ledger=tsv('CA_context_v4/inputs/v31_reference_ledger.tsv')
 assert len(ledger)==136
 assert ledger==tsv(D/'references.tsv')
 src=V/'inputs/selected.faa'
 seq=fa(src)
 e("create view a as select query_id,aa_sha256,aa_len,CA_class,CA_subgroup,v3_model,env_from,env_to,ali_from,ali_to from 's1/anchors.parquet'")
 e(f"create view gam as from '{V.parent}/anchor_v3/gamma/aligned.parquet'")
 domains=[]
 for model in ['PF00194','PF00484','PF20686','PF27546','PF18484','PF18599','PF10563']:
  name={'PF00194':'alpha_HHQ','PF00484':'beta','PF20686':'CsoSCA','PF27546':'iota_MICAH','PF18484':'zeta','PF18599':'theta','PF10563':'delta'}[model]
  cond={'PF00194':"CA_class in ('alpha','HHQ')",'PF27546':"CA_class='iota_MICAH'"}.get(model,f"v3_model='{model}'")
  rows=e(f"""select query_id,a.aa_sha256,CA_class,CA_subgroup,start_aa::int,end_aa::int,sig,dom_bits from a join '{D}/domains.parquet' using(query_id) where {cond} and sig='{model}' and passed order by 1,8 desc,5""").fetchall()
  used=collections.defaultdict(list)
  for q,k,cl,sub,x,y,m,score in rows:
   if any((min(y,b)-max(x,a)+1)>.5*min(y-x+1,b-a+1) for a,b in used[q]):continue
   used[q].append((x,y));domains.append((name,q,k,cl,sub,x,y,m))
 for q,k,cl,sub,x,y,model in e(f"""select a.query_id,a.aa_sha256,CA_class,CA_subgroup,coalesce(cdd_start,env_from),coalesce(cdd_end,env_to),if(cdd_start is not null,'cd00710_WT',v3_model) from a left join gam using(query_id) where CA_class='gamma' order by 1""").fetchall():domains.append(('gamma',q,k,cl,sub,x,y,model))
 for q,k,cl,sub,x,y,model in e(f"""select query_id,a.aa_sha256,CA_class,CA_subgroup,aa_from::int,aa_to::int,lead from a join '{V}/classify/iota/domains.parquet' using(query_id) where CA_class='iota_LCIP' order by 1,5""").fetchall():domains.append(('iota_LCIP',q,k,cl,sub,x,y,model))
 seen={q for n,q,*_ in domains}
 for q,k,cl,sub,model,x,y in e("select query_id,aa_sha256,CA_class,CA_subgroup,v3_model,env_from,env_to from a order by query_id").fetchall():
  if q not in seen:
   assert x and y,(q,cl)
   domains.append(({'HHQ':'alpha_HHQ','alpha':'alpha_HHQ','theta_LCIB':'theta'}.get(cl,cl),q,k,cl,sub,x,y,model))
 assert len(set(t[1] for t in domains))==110679
 dommap=[];lane=collections.defaultdict(dict);strata=collections.defaultdict(lambda:collections.defaultdict(set));parents=collections.defaultdict(set)
 fulls={k:seq[k] for k in set(d[2] for d in domains)}
 assert len(fulls)==82237 and all(H(s)==k for k,s in fulls.items())
 writefa(root/'all_full.faa',sorted(fulls.items()))
 for name,q,k,cl,sub,x,y,model in sorted(domains):
  s=seq[k];assert 1<=x<=y<=len(s),(name,q,x,y,len(s))
  part=s[x-1:y];dg=H(part);tid='Q'+dg[:24]
  row=dict(tree=name,query_id=q,CA_class=cl,subgroup=sub,full_sha=k,start_aa=x,end_aa=y,model=model,domain_sha=dg,leaf=tid,domain_length=len(part))
  dommap.append(row)
  assert lane[name].setdefault(tid,clean(part))==clean(part)
  strata[name][(cl,sub)].add(tid);parents[name].add(k)
 write(root/'domain_map.tsv',dommap)
 dump(c,"from read_csv('s4/domain_map.tsv',header=true,delim='\t',types={'full_sha':'varchar','domain_sha':'varchar'})",root/'domain_map.parquet')
 G=V.parent/'anchor_v3/gamma'
 gamma=tsv(G/'roles_WT.tsv');gseq=fa(G/'reference_WT.faa')
 panel={'alpha_HHQ':'eta','beta':'beta_broad','CsoSCA':'beta_broad','delta':'delta_panel','zeta':'zeta','theta':'theta','iota_MICAH':'iota','iota_LCIP':'iota','gamma':'gamma'}
 refs=[];stat=[]
 for name,pt in panel.items():
  d=root/name;d.mkdir(exist_ok=True)
  sq=lane[name];writefa(d/'domains.faa',sorted(sq.items()))
  members=set(sq.values());rr={};rl={}
  if name=='gamma':pp=gseq;records=[dict(leaf=r['id'],parent=r['id'],clade=r['role'],domain_sha=r['hash'],activity=r['role'],source=r['source']) for r in gamma]
  else:pp=fa(V/'classify'/pt/'panel.faa');records=tsv(V/'classify'/pt/'references.tsv')
  for r in records:
   k=r['leaf'];s=pp[k];cl=r['clade'];sha=H(s)
   assert sha==r['domain_sha'],(name,k,sha,r['domain_sha'])
   why='included'
   if name in ('beta','CsoSCA') and ('CsoSCA' in k)!=(name=='CsoSCA'):why='different_domain'
   if name=='iota_MICAH' and cl!='MICAH' or name=='iota_LCIP' and cl!='LCIP':why='different_group'
   if why=='included':
    if clean(s) in members or r.get('full_sha','') in parents[name]:why='query_overlap'
    elif clean(s) in rr.values():why='same_domain'
    else:rr['R_'+k]=clean(s);rl['R_'+k]=r
   refs.append(dict(tree=name,panel=pt,leaf='R_'+k,parent=r['parent'],role=cl,sha=sha,source=r.get('source',r.get('scope','v31')),activity=r.get('activity','unknown'),status=why))
  writefa(d/'references.faa',sorted(rr.items()))
  # Include every unique domain as a leaf or a query. Stratify backbone by the pre-existing sequence subgroup and length.
  cap={'beta':150,'alpha_HHQ':128,'gamma':100,'iota_MICAH':96}.get(name,90)
  med=statistics.median(map(len,sq.values()))
  selected=set();opts={};freq=collections.Counter()
  for group,vv in strata[name].items():
   short=[k for k in vv if len(sq[k])>=med*.68 and sq[k].count('X')<=.05*len(sq[k])]
   if short:opts[group]=sorted(short,key=lambda k:(abs(len(sq[k])-med),H('tip|'+k)))
  if len(sq)<=120:selected=set(sq)
  else:
   # weighted coverage of major subgroups plus rare strata; HHQ has a dedicated blind sampling stratum
   for cl in sorted({g[0] for g in opts}):
    arms=[g for g in opts if g[0]==cl]
    target=24 if cl=='HHQ' else cap-24 if cl=='alpha' else cap
    order=sorted(arms,key=lambda g:(-len(opts[g]),str(g)))
    for g in order[:int(target*.45)]:selected.add(opts[g][0])
    for g in sorted(order,key=lambda g:H('rare|'+str(g))):
     if len({k for a in arms for k in opts[a] if k in selected})>=target:break
     selected.add(opts[g][0])
    sub={k for g in arms for k in opts[g]}
    for k in sorted(sub,key=lambda k:H('fill|'+k)):
     if len(sub&selected)>=target:break
     selected.add(k)
  writefa(d/'backbone.faa',sorted(rr.items())+[(k,sq[k]) for k in sorted(selected)])
  writefa(d/'remaining.faa',[(k,sq[k]) for k in sorted(set(sq)-selected)])
  stat.append(dict(tree=name,loci=len({r['query_id'] for r in dommap if r['tree']==name}),domains=len(sq),backbone_queries=len(selected),remaining=len(sq)-len(selected),references=len(rr),subgroups=len(strata[name]),subgroups_represented=sum(bool(vv&selected) for vv in strata[name].values()),median_len=med))
  print(stat[-1],flush=True)
 write(root/'references.tsv',refs);write(root/'tree_input.tsv',stat)
 put(root/'INPUT.json',dict(utc=now(),input_sha=digest(src),map_sha=digest(root/'domain_map.tsv'),ref_ledger_sha=digest(D/'references.tsv'),stats=stat,script=digest(__file__)))
