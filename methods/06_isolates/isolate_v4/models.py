from core import *
d=Path("models");d.mkdir(exist_ok=True)
m=[];rps={}
def add(k,f,group,role,tag,how,weight=''):
 f=Path(f);t=f.read_text()
 hdr=dict(i.split(None,1)for i in t.split('\nHMM ')[0].splitlines()[1:] if len(i.split())>=2)
 assert not any(x['model']==k for x in m),k
 m.append(dict(model=k,path=str(f.resolve()),name=hdr['NAME'],version=hdr.get('ACC',''),length=hdr['LENG'],group=group,role=role,meaning=tag,how=how,native=hdr.get('TC' if how=='tc'else 'GA',''),threshold=weight,sha=sha(f)))
for a in read(V.parent/'anchor_v2/deliverables/model_registry.tsv'):
 k=a['model'];p=Path(a['path']);assert sha(p)==a['sha256'],k
 if k.startswith('rps'):rps[k]=load(p);continue
 if k not in 'PF00194 PF00484 PF20686 PF18599 PF10070 PF10563 PF18484 PF27546 PF06426 PF12464 PF08332 PF10216 NF040597 gamma_experimental_v2 iota_COG4337_self'.split():continue
 group='central' if k not in ('PF06426','PF12464')else'gamma_flag'
 add(k,p,group,'v3.1','source_registry','ga' if a['flags']=='--cut_ga'else 'tc'if a['flags']=='--cut_tc'else 'custom',a['flags'].split()[1]if a['flags'].startswith('-T')else '')
put(d/'rps.json',rps)
tags=load(O/'tools/known_marker_profiles/PROFILE_DEFINITIONS.json')['models']
for a in tags:
 k=a['accession']
 if k not in 'PF00016 PF02788 PF00101 PF00936 PF03319 PF05982 PF00543 PF00361 PF02560 PF12288 NF050159 NF050161 NF053794 TIGR01960 TIGR01972'.split():continue
 add(k,a['path'],'control','v3_system',a['family_tag'],a['native_cutoff'].lower())
for a in read(V/'inputs/iota/profiles.tsv'):
 p=Path(a['source']);assert sha(p)==a['sha256']
 add(a['name'],p,'lc','LCIP63','project_recall','raw')
koch=Path(load(O/'tools/downstream_resources/KOFAM_SOURCE_PREPARATION.json')['database_reuse'])
sel='K02037 K02038 K02036 K02040 K02575 K00370 K00371 K00373 K00374 K00253 K01968 K01969 K00626 K23536 K23535 K03308 K01595 K02523 K00789 K01610 K01448 K18979 K08310 K00955 K00956 K00957 K00906 K01601 K01725 K01876 K02567 K02568 K08994 K09759 K01587 K11808 K04751 K04752 K00031 K00161 K00162 K00163 K00627 K00382'.split()
for r in read(koch/'ko_list'):
 k=r['knum']
 if k in sel:
  f=koch/'profiles'/(k+'.hmm')
  assert f.is_file()and float(r['threshold'])>0,(k,f)
  add(k,f,'ko','conditional_marker',r['definition'],r['score_type'],r['threshold']);sel.remove(k)
assert not sel,sel
write(d/'main.tsv',m)
pfset='PF06315 PF20423 PF01062 PF02492 PF01882 PF07885 PF00376 PF17769 PF00639 PF13145 PF13616 PF03741 PF13519 PF03328'.split()
f=O/'tools/interproscan6/data/pfam/39.0/pfam_a.hmm'
if not (d/'extra.ok').exists():
 q=f.read_bytes();digest=hashlib.sha256(q).hexdigest()
 for chunk in q.split(b'\n//\n'):
  if not chunk:continue
  a=re.search(br'\nACC\s+(PF\d+)\.',chunk[:500])
  if a and a.group(1).decode()in pfset:atomic(d/(a.group(1).decode()+'.hmm'),chunk.lstrip()+b'\n//\n')
 put(d/'extra.ok',dict(source=f,sha=digest))
for k in pfset:add(k,d/(k+'.hmm'),'pf','secondary_marker','Pfam39','ga')
write(d/'search.tsv',m)
print(now(),collections.Counter(t['group']for t in m),collections.Counter(t['how']for t in m))
