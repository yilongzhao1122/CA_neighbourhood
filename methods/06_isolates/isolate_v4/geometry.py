from geom import *
group_map={'PF00194':'alpha','PF00484':'beta','PF20686':'CsoSCA','PF10070':'DabA','PF10216':'Cup','PF10563':'delta','PF18484':'zeta','PF18599':'theta_LCIB','PF27546':'iota_MICAH','PF08332':'iota_LCIP'}
signal=set(group_map)|set('COG4875 COG4337 COG3338 COG0663 cd00710 PF06426 PF12464 PF00101 NF053794 NF040597 gamma_experimental_v2'.split())
def getdomains(g,wd):
 global seqs,domainlist,hm
 c=db(3,8);e=c.execute
 hit=collections.defaultdict(list)
 for q,k,b,s,t,u,v,aln,ar,cov,ev in e(f"""select qid,model,dom_score,env_lo,env_hi,hmm_lo,hmm_hi,ali_lo,ali_hi,hmm_cov,evalue from 'screen/{g}/calls.parquet'where model in {tuple(signal)} order by qid,model,dom_score desc,env_lo""").fetchall():hit[q].append((k,b,s,t,u,v,aln,ar,cov,ev))
 c.close();seqs={};domains=[]
 with open('align/'+g+'/all.faa')as f:
  for l in f:
   if l.startswith('>'):qid=int(l[1:])
   elif qid in hit:seqs[qid]=l.strip()
 assert set(seqs)==set(hit)
 for q,h in hit.items():
  s=seqs[q];flags=set(t[0]for t in h);todo=[];both=flags>=set(['COG0663','cd00710'])
  for k,b,x,y,m1,m2,lo,hi,cov,ev in h:
   if k in group_map and cov>=.6:
    if any(k==kk and 2*(min(hi,r)-max(lo,l)+1)>=min(hi-lo+1,r-l+1)for kk,l,r,*_ in todo):continue
    todo.append((k,lo,hi,x,y,b,cov))
  # Public COG4875 recall is necessary for a direct call if no PF08332.
  for k,b,x,y,_,_,lo,hi,cov,ev in h:
   if k=='COG4875'and cov>=.6 and ev<=.01 and not any(kk in ('PF08332','COG4875') and 2*(min(hi,r)-max(lo,l)+1)>=min(hi-lo+1,r-l+1)for kk,l,r,*_ in todo):todo.append((k,lo,hi,x,y,b,cov))
  if both:
   k,b,x,y,_,_,lo,hi,cov,ev=next(t for t in h if t[0]=='cd00710')
   todo.append((k,lo,hi,x,y,b,cov))
  for i,(k,lo,hi,x,y,b,cov)in enumerate(todo):
   lane=group_map.get(k,'gamma'if k=='cd00710'else'iota_LCIP')
   if lane=='iota_LCIP':
    for k2,l2,r2,*_ in todo:
     if k2 not in ('PF08332','COG4875')or l2==lo:continue
     if l2<lo<=r2:lo=(lo+r2)//2+1
     if lo<l2<=hi:hi=(hi+l2)//2
   uid='Q'+str(q)+'d'+str(i)
   domains.append(dict(uid=uid,qid=q,model=k,lane=lane,lo=lo,hi=hi,env_lo=x,env_hi=y,score=b,cov=cov,aa_len=len(s),flags=','.join(sorted(flags))))
 wd.mkdir(exist_ok=True,parents=True)
 hm={}
 for k in sites:
  regions={r['uid']:seqs[r['qid']][r['env_lo']-1:r['env_hi']]for r in domains if r['model']==k}
  hm.update(map_model(wd,k,regions))
 writefaa(wd/'domains.faa',[(r['uid'],seqs[r['qid']][r['lo']-1:r['hi']])for r in domains])
 writefaa(wd/'full.faa',[(q,seqs[q])for q in sorted({r['qid']for r in domains})])
 write(wd/'domains.tsv',domains)
 return domains,hit
def one(r):
 q=r['qid'];key=r['uid'];s=seqs[q];lane=r['lane'];seg=s[r['lo']-1:r['hi']];fl=set(r['flags'].split(','))
 m,cs=hm.get(key,('',()));cs=tuple(i+r['env_lo']-1 if i else 0 for i in cs)
 v={};a=[];b=();refscores={};alt=();pk='';ps=0;nk='';ns=0;ok=False;pt=bn='';same=[];strong=False;pre=False;reason='';mp=[];flag='';x=None
 if lane in template:v,a,b=geometry(lane,s if lane in ('beta','gamma','alpha')else seg)
 if b:
  nv,np,tri=b
  strong=nv>=(3 if lane=='gamma'else 2) and np>=(2 if lane=='gamma'else 1) and not(len(a)>1 and a[0][:2]==a[1][:2])
 if lane in ('beta','CsoSCA','gamma'):
  if lane!='gamma'or strong:refscores,pk,ps,nk,ns,ok=compare('gamma' if lane=='gamma' else 'beta',s)
 if lane=='alpha':
  nr=collections.Counter(t[-2]for t in v.values())
  hhq=m=='HHQ' and nr[cs]>=2 and sum(n>=2 for n in nr.values())==1
  alpha=(m=='HHH' and strong) or (bool(b)and nv==4 and tri[1]-tri[0]==2 and 14<=tri[2]-tri[1]<=28)
  if hhq:r['lane']='HHQ'
  pre=bool(hhq or alpha)
  reason='HHQ_coordinates' if hhq else 'HHH' if alpha else 'other_or_template_conflict'
  if m=='HHQ'or any(z[-1]=='HHQ'for z in v.values()):
   side,mp,x,alt,_,_,same=compete('eta',seg);refscores=side;pk,ps,nk,ns,ok=x
 elif lane=='beta':
  pre=m=='CHCDR'and strong and ok
  reason='beta_requires_placement' if pre else 'sites' if m!='CHCDR' else 'template' if not strong else 'competition'
 elif lane=='CsoSCA':
  pre=m=='CHCDR'and ok and pk in ('CAref_HnCsoSCA','CAref_CyCsoSCA','test_Tcr0841')
  reason='CsoSCA_requires_veto' if pre else 'CsoSCA_rule_incomplete'
 elif lane=='gamma':
  hs=alls[q];m1=list(re.finditer('(?=N.Q.....H)',s));m2=list(re.finditer('(?=H....H)',s))
  dual=any(all(any(z[0]==k and z[2]<=i.start()+1 and z[3]>=j.start()+6 for z in hs)for k in ['cd00710','COG0663'])for i in m1 for j in m2 if j.start()>=i.start()+9)
  spans=[(max(i[2],j[2]),min(i[3],j[3]),min(i[8],j[8]))for i in hs for j in hs if i[0]=='COG0663'and j[0]=='cd00710']
  inside=bool(b and tri and any(l<=min(tri)and min(tri)>0 and z>=max(tri) and (dual or (z-l+1>=90 and co>=.6))for l,z,co in spans))
  exclude=fl&{'PF06426','PF12464','PF00101','NF053794','PF00484','PF00194','PF20686'}
  pre=bool(inside and ok and strong and not exclude)
  flag=','.join(sorted(exclude))
  reason=('gamma_legacy' if dual else 'gamma_extended') if pre else 'scaffold_or_other_family'if exclude else 'insufficient_shared_sites' if not inside or not strong else 'competition'
 elif lane in ('Cup','iota_MICAH','iota_LCIP','theta_LCIB'):
  refscores,mp,x,alt,pt,bn,same=compete({'Cup':'cup','theta_LCIB':'theta'}.get(lane,'iota'),seg)
  pk,ps,nk,ns,ok=x
  pre=lane!='iota_LCIP' or ok and pt.startswith('TY')and not alt[4]
  reason='LCIP_requires_dual_projection' if lane=='iota_LCIP'and pre else 'LCIP_not_eligible' if not pre else 'domain_class'
 else:pre=True;reason='domain_class'
 row=dict(**r,model_sites=m,model_pos=colnames(cs),strong_sites=int(strong),votes=b[0]if b else 0,site_pos=colnames(b[2])if b else '',multi_geometry=int(len(a)>1),positive=pk,positive_score=ps,rival=nk,rival_score=ns,margin_pass=int(ok),second_class=alt[0] if alt else '',second_score=alt[1] if alt else 0,second_pass=int(alt[4])if alt else 0,PT=pt,BN=bn,self_ref=colnames(same),alert=flag,preliminary=int(pre),reason=reason,aa_sha256=digest(s),domain_sha=digest(seg))
 return row,dict(uid=key,template=v,secondary=mp,comparison=refscores,alt=alt)
def analyze(g,threads):
 global alls
 d=Path('ca',g);d.mkdir(exist_ok=True,parents=True)
 if (d/'GEOMETRY.json').exists():return
 assert Path('screen',g,'DONE.json').exists()
 domains,alls=getdomains(g,d)
 print(now(),g,len(domains),collections.Counter(r['lane']for r in domains),flush=True)
 with mp.get_context('fork').Pool(threads)as pool:
  result=list(pool.imap(one,domains,chunksize=13))
 write(d/'pre.tsv',[x for x,y in result]);put(d/'scores.json',[y for x,y in result])
 c=db(2,5);sqlcopy(c.execute,f"""select * from read_csv('{d}/pre.tsv',delim='\t',header=true,sample_size=-1,types={{'qid':'INTEGER','model_pos':'VARCHAR','site_pos':'VARCHAR','aa_sha256':'VARCHAR','domain_sha':'VARCHAR','positive':'VARCHAR','rival':'VARCHAR','second_class':'VARCHAR','PT':'VARCHAR','BN':'VARCHAR'}})""",d/'pre.parquet');c.close()
 counts=collections.Counter(x['lane']for x,y in result if x['preliminary']);print(now(),g,counts)
 put(d/'GEOMETRY.json',dict(utc=now(),g=g,counts=counts,records=len(domains),source=sha(Path('screen',g,'calls.parquet')),script=sha(__file__),geom=sha('bin/geom.py'),pre=sha(d/'pre.tsv')))
if __name__=='__main__':analyze(sys.argv[1],int(sys.argv[2]))
