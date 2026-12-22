from ca_tree import *
import concurrent.futures
base=Path('s4/expanded_partners');base.mkdir(exist_ok=True)
focal={__CA_PATTERN_001__:{-9:'PF00528',-7:'PF00005'},__CA_PATTERN_002__:{-9:'PF02653',-7:'PF00005'},__CA_PATTERN_003__:{-6:'PF02653',-5:'PF02653'},__CA_PATTERN_004__:{1:'unannotated',2:'PF00209'}}
def prepare():
 c=db(3,8);e=c.execute
 e("create view seq as from 's5/coverage8/seq.parquet'")
 pfs=[str(x)for x in Path('s5').glob('annotation*/Pfam/t*/records.parquet')]+['s5/nar/Pfam/t7/records.parquet','s5/coverage8/Pfam/t8/records.parquet']
 e(f"create table dh as select *from read_parquet({pfs}) semi join seq using(aa_sha256)")
 out=[]
 for pid,x in focal.items():
  for rel,pf in x.items():
   d=base/(str(pid)+'_'+str(rel));d.mkdir(exist_ok=True)
   rows=dicts(e(f"""select a.target,a.stratum,a.mag_key,a.wid,a.neighbor_id,a.relative_ORF,a.fid,a.aa_sha256,a.aa_len,a.partial,
   s.protein,g.genus,g.phylum,g.study_id,m.tree,m.leaf ca_leaf,m.domain_sha,
   b.pfam,b.ali_from,b.ali_to,b.hmm_from,b.hmm_to,b.model_length,b.dom_bits,b.i_e
    from 's5/coverage8/observed.parquet' a join seq s using(aa_sha256)
    join 's1/anchors.parquet' g on g.query_id=a.target join 's4/domain_map.parquet' m on m.query_id=a.target
    left join dh b on a.aa_sha256=b.aa_sha256 and b.pfam='{pf}' where a.pid={pid} and a.relative_ORF={rel} order by a.neighbor_id,b.ali_from"""))
   assert rows and len(set(r['fid']for r in rows))==1
   grouped=collections.defaultdict(list)
   for r in rows:grouped[r['neighbor_id']].append(r)
   loci=[];seqs={};lengths=[]
   for v in grouped.values():
    k=v[0];protein=k['protein'];assert H(protein)==k['aa_sha256']
    good=[z for z in v if z['pfam']];note='single_domain'
    if pf=='unannotated':
     l,h=1,len(protein);note='full_same_cluster_unknown_domain'
    elif not good:
     l,h=0,0;note='no_matching_domain'
    elif len(good)==1:
     l,h=k['ali_from'],k['ali_to']
    elif len(good)==2 and good[0]['hmm_to']<good[1]['hmm_from']+25 and good[0]['ali_to']<good[1]['ali_from']:
     l,h=good[0]['ali_from'],good[1]['ali_to'];note='complementary_segments_boundary_review'
    else:
     l,h=0,0;note='multiple_domains_not_forced'
    t={a:b for a,b in k.items() if a not in ('protein','ali_from','ali_to','hmm_from','hmm_to','dom_bits','i_e')}
    t.update(label=pf,domain_start=l,domain_end=h,notes=note,segments=';'.join('%s-%s/%s-%s'%(a['ali_from'],a['ali_to'],a['hmm_from'],a['hmm_to'])for a in good),leaf='NA',selection='unresolved')
    if l:
     s=clean(protein[l-1:h]);u='N'+H(s)[:24];t['leaf']=u
     assert u not in seqs or seqs[u]==s;seqs[u]=s;lengths.append(len(s))
    loci.append(t)
   if not seqs:raise RuntimeError((pid,rel,'no applicable domains'))
   med=sorted(lengths)[len(lengths)//2]
   usable=sorted((u for u,s in seqs.items() if .6*med<=len(s)<=1.6*med),key=lambda u:H('partner|'+u))
   # Large controls: describe every focal leaf, show topology on 48 independent domain sequences sampled with genus spread. All cross-class matched sets kept.
   priority=[];previous=set()
   for a in sorted(loci,key=lambda a:H('spread|'+a['neighbor_id'])):
    key=(a['stratum'],a['genus'])
    if key in previous or a['leaf'] not in usable:continue
    previous.add(key);priority.append(a['leaf'])
   chosen=list(dict.fromkeys(priority+usable))[:48]
   for t in loci:
    if t['leaf']!='NA':t['selection']='tree' if t['leaf']in chosen else 'subsample' if t['leaf']in usable else 'length_outlier'
   write(d/'loci.tsv',loci)
   writefa(d/'domains.faa',sorted(seqs.items()));writefa(d/'backbone.faa',[(u,seqs[u])for u in sorted(chosen)])
   row=dict(pid=pid,relative=rel,profile=pf,cluster=rows[0]['fid'],n_loci=len(loci),domain_seqs=len(seqs),tips=len(chosen),median_len=med,folder=str(d),input_sha=digest(d/'backbone.faa'))
   put(d/'input.json',row);out.append(row);print(row,flush=True)
 write(base/'jobs.tsv',out);put(base/'input.json',dict(utc=now(),n=len(out),source=digest('s5/coverage8/observed.parquet'),output=out))
def task(r):
 d=Path(r['folder']);done=d/'DONE.json'
 if done.exists():return load(done)
 assert digest(d/'backbone.faa')==r['input_sha']
 if r['tips']<4:
  put(done,dict(**r,status='fewer_than_four_distinct_sequences'));return load(done)
 ref=Path('s4/partners')/d.name
 if digest(ref/'backbone.faa')==r['input_sha']:
  import shutil
  for p in ref.glob('core*'):
   if p.is_file():shutil.copyfile(p,d/p.name)
  put(done,dict(**r,status='same_backbone',source=str(ref)));return load(done)
 align(d,2)
 infer(d,2)
 model=load(d/'core50.result.json')['BIC']
 run(d,'repeat',[IQ,'-s','core80.afa','-st','AA','-m',model,'-B',1000,'--alrt',1000,'-bnni','-T',2,'-seed',20261216,'--prefix','core80'],expected=['core80.treefile','core80.iqtree'])
 put(done,dict(**r,status='ML',BIC=model,core50=digest(d/'core50.treefile'),core80=digest(d/'core80.treefile')))
 return load(done)
if __name__=='__main__':
 from post import waitstage
 waitstage('coverage8')
 if not(base/'input.json').exists():prepare()
 l=load(base/'input.json')['output']
 if 'prepare' in sys.argv:sys.exit(0)
 errors=[];res=[]
 with concurrent.futures.ThreadPoolExecutor(max(1,len(os.sched_getaffinity(0))//2))as t:
  futs={t.submit(task,u):u for u in l}
  for f in concurrent.futures.as_completed(futs):
   try:res.append(f.result())
   except Exception as err:errors.append([futs[f],str(err)])
   put('state/progress_expanded.json',dict(utc=now(),done=len(res),expected=len(l),errors=errors))
 assert not errors,errors
 put(base/'DONE.json',dict(utc=now(),results=res))
