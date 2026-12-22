from base import *
import fcntl,concurrent.futures as ft,psutil
from Bio import Phylo
from io import StringIO
J=B/'beta/memberwise';J.mkdir(exist_ok=True)
U=S/'beta_tree/amendment_v2_routeA'
lock=open(J/'lock','a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
assert not (J/'DONE.json').exists()and (B/'BETA_DIRECT_CN.md').is_file()
if not (J/'DESIGN.json').exists():put(J/'DESIGN.json',dict(utc=now(),deadline=time.time()+21600,rule=sha((B/'BETA_DIRECT_CN.md').read_text())))
end=json.load(open(J/'DESIGN.json'))['deadline']
def decode(p):
 z=json.load(open(p));out={}
 tree=Phylo.read(StringIO(re.sub(r'\{([0-9]+)\}',r'[ed=\1]',z['tree'])),'newick')
 names={i.name for i in tree.get_terminals()};rival={t for t in names if t.startswith(('CS2_','COS_'))}
 assert len(rival)==6
 h={}
 for t in tree.find_clades():
  if not t.comment:continue
  a={i.name for i in t.get_terminals()}
  h[int(t.comment[3:])]=a<=rival or (names-a)<=rival
 i=z['fields'].index('edge_num');w=z['fields'].index('like_weight_ratio');l=z['fields'].index('likelihood')
 for group in z['placements']:
  opts=group['p'];assert len(opts)==len(h)and abs(sum(v[w]for v in opts)-1)<.0001
  b=max(opts,key=lambda t:t[w]);margin=max(t[l]for t in opts if not h[t[i]])-max(t[l]for t in opts if h[t[i]])
  for k in group['n']:
   assert k not in out
   out[k]=('hydrolase_ambiguous'if b[w]<.7 else ('hydrolase_negative'if h[b[i]]else 'not_reference_hydrolase'),b[w],b[i],round(margin,6))
 return out
def fa(p,data):
 with open(p,'w')as f:
  for k,s in data.items():f.write('>'+k+'\n'+s+'\n')
def native(job,cmd,wd,out=None):
 meta=wd/(job+'.json')
 if meta.exists():
  r=json.load(open(meta));assert r['exit']==0 and cmd==r['submitted'];return
 with open(wd/(job+'.log'),'a')as log:
  fd=open(out,'w')if out else log
  h=subprocess.Popen(cmd,stdout=fd,stderr=log,cwd=wd,env={**os.environ,'MAFFT_TMPDIR':str(wd/'tmp')})
  z=psutil.Process(h.pid);r=dict(utc=now(),pid=h.pid,born=z.create_time(),cmd=z.cmdline(),submitted=cmd,owner=z.username(),cpu=z.cpu_affinity())
  put(meta,r)
  try:rc=h.wait(timeout=max(1,end-time.time()))
  except subprocess.TimeoutExpired:
   h.terminate();rc=h.wait();raise
  finally:
   if fd!=log:fd.close()
  r.update(ended=now(),exit=rc);put(meta,r);assert rc==0
def process(d):
 src=U if d=='t10'else T
 wd=J/d;wd.mkdir(exist_ok=True);(wd/'tmp').mkdir(exist_ok=True)
 if (wd/'calls.tsv').exists():return
 refs=dict(fasta(src/'reference.trim.afa'))
 old=dict(fasta(U/'query_domains.faa'if d=='t10'else T/'extended_query.faa'))
 out=decode(U/'epa/epa_result.jplace'if d=='t10'else T/'extended_epa/epa_result.jplace')
 assert set(old)==set(out)
 cache={}
 for k,s in old.items():
  if sha(s)in cache:assert out[k][0]==cache[sha(s)][0]
  cache[sha(s)]=out[k]
 new={k:s for k,s in dom.items() if k not in cache}
 fa(wd/'input.faa',new)
 cmd=json.load(open(T/'extended_mafft.DONE.json'))['command']
 cmd[2]=str(wd/'input.faa');cmd[5]='10';cmd[-1]=str(src/'reference.trim.afa')
 native('mafft',cmd,wd,wd/'combined.afa')
 comb=dict(fasta(wd/'combined.afa'))
 assert all(comb[k]==v for k,v in refs.items())and set(comb)==set(new)|set(refs)
 elig={k:comb[k] for k in new if set(comb[k])-set('-.X?')}
 fa(wd/'eligible.afa',elig)
 cmd=json.load(open(U/'PLACEMENT_COMMAND.json'if d=='t10'else T/'extended_epa.DONE.json'))['command']
 ep=wd/'epa';ep.mkdir(exist_ok=True)
 for opt,val in [('--query',wd/'eligible.afa'),('--outdir',ep),('--threads',10)]:cmd[cmd.index(opt)+1]=str(val)
 native('epa',cmd,wd)
 newout=decode(ep/'epa_result.jplace');assert set(newout)==set(elig)
 fields=[d+'_'+k for k in ['status','LWR','edge','margin','reused']]
 tab(wd/'calls.tsv',(dict(domain=k,**dict(zip(fields,[*cache.get(k,newout.get(k,('unplaceable',None,None,None))),k in cache])))for k in sorted(dom)))
 print(now(),d,'n',len(dom),'unseen',len(new),'placed',len(elig),flush=True)
c=db(3);e=c.execute
e("""create temp table x as select shard,query_id,aa_sha256,env_from,env_to,lane,model,result,strict_context,extra_support,subgroup_representative_AA,old_status,new_status,r70,r90,full_window,mag_key from 'deliverables/anchors_v3.parquet' where lane='beta'and (strict_context or extra_support or result='historical_hydro_veto')""")
seq=dict(fasta('beta/selected.faa'));dom={};link=[]
for k,i,j in e('select distinct aa_sha256,env_from,env_to from x order by 1').fetchall():
 s=seq[k];assert sha(s)==k and 1<=i<=j<=len(s)
 a=s[i-1:j];key=sha(a);dom[key]=a
 link.append(dict(aa_sha256=k,env_from=i,env_to=j,domain=key))
tab(J/'domains.tsv',link)
print(len(link),len(dom),flush=True)
with ft.ThreadPoolExecutor(max_workers=2)as pool:list(pool.map(process,['t10','t14']))
for d in ['domains','t10/calls','t14/calls']:
 c.read_csv(str(J/(d+'.tsv')),delimiter='\t',header=True).create_view(d.split('/')[0])
e("""create temp table final as select *,case when 'hydrolase_negative' in(t10_status,t14_status) then 'direct_veto'
 when t10_status=t14_status and t10_status='not_reference_hydrolase' then 'two_nonhydro'
 when 'not_reference_hydrolase' in(t10_status,t14_status) then 'one_nonhydro'
 else 'unresolved_both'end as member_call from x join domains using(aa_sha256,env_from,env_to)join t10 using(domain)join t14 using(domain)""")
assert e("select (select count(*) from x)=count(*) from final").fetchone()[0]
assert e("select count(*) from final where aa_sha256=subgroup_representative_AA and (t10_status<>old_status or t14_status<>new_status)").fetchone()[0]==0
dump(c,'select * from final','deliverables/beta_members.parquet')
dump(c,"""select result,member_call,count(*) loci,count(distinct aa_sha256) proteins,count(distinct domain) domains,count(distinct mag_key)mags,countif(t10_status='hydrolase_negative')veto10,countif(t14_status='hydrolase_negative')veto14,countif(t10_status='hydrolase_negative'and t14_status=t10_status)both_veto,countif(full_window and r70)window70,countif(full_window and r90)window90 from final group by all order by 1,2""",'deliverables/beta_members.tsv')
dump(c,"""select result,old_status,new_status,t10_status,t14_status,count(*)loci,count(distinct domain) domains,count(distinct subgroup_representative_AA)subgroups from final group by all order by 1,2,3,4,5""",'deliverables/beta_member_transitions.tsv')
put(J/'DONE.json',dict(utc=now(),aa=len(link),domains=len(dom),inputs=e('select count(*)from final').fetchone()[0],veto=e("select count(*) from final where strict_context and member_call='direct_veto'").fetchone()[0]))
print((J/'DONE.json').read_text())

