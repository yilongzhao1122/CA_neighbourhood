from base import *
import shutil
sub=B/'measured';sub.mkdir(exist_ok=True);os.chdir(sub)
cross={r['construct_id']:r for r in rows(B/'construct_crosswalk.tsv')}
res=[];data=[];link=[];prior={r['sha256']:r['record']for r in rows(B/'reference_evidence.tsv')}
for i,v in enumerate(rows(B/'exact_construct_activity.tsv')):
 r=cross[v['construct_id']];s=r['measured_sequence'];h=sha(s);assert h==v['sequence_sha256']
 k='M%02d'%i;lane='alpha'if r['protein_id']=='ABB42137.1'else 'gamma'
 link.append(dict(**v,protein_id=r['protein_id'],lane=lane,screen_id=prior.get(h,k)))
 if h in prior:continue
 res.append(dict(row_id=k,record=k,parent=r['protein_id'],reported_family=lane,endpoint='exact_construct_condition_challenge',role='challenge',study=v['study'],sha256=h,length=len(s)))
 data.append('>'+k+'\n'+s+'\n')
tab('link.tsv',link)
tab('reference_evidence.tsv',res)
tab('exposure_and_splits.tsv',[dict(row_id=r['row_id'],component=r['parent'],split='challenge_only',reasons='previously_characterized_construct')for r in res])
Path('challenge.faa').write_text(''.join(data))
for fn in ['model_registry.tsv','METHOD_LOCK_CN.md']:shutil.copyfile(B/fn,fn)
put('FROZEN.json',dict(utc=now(),selection='all exact construct links excluding previously scored exact duplicates; development only',rules_sha256=hashlib.sha256(Path('METHOD_LOCK_CN.md').read_bytes()).hexdigest(),files={n:hashlib.sha256(Path(n).read_bytes()).hexdigest()for n in ('reference_evidence.tsv','challenge.faa','exposure_and_splits.tsv','model_registry.tsv')}))

