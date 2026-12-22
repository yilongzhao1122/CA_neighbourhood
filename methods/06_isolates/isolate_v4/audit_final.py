from statlib import *
import importlib.metadata as im
from concurrent.futures import ThreadPoolExecutor
d=Path('delivery');d.mkdir(exist_ok=True)
c,e,save=setup(8,24)
for r in ['PER_PATTERN','RATES','REVERSE','TESTS','EXPAND','SUPP','PST','PRIOR','NATIVE']:assert load(D/(r+'.json'))['utc']
for n in ['coverage/RAW','qc/ORACLE','FREEZE','census/SCOPE','qc/BASELINE']:assert load(n+'.json')['utc']
f=load('FREEZE.json')
changed=[k for k,v in f['checksums'].items()if sha(k)!=v]
print('FREEZE',changed,flush=True)
assert not changed
def ask(sql):return e(sql).fetchone()
a=ask("select count(*),count(distinct aid),count(distinct rid),countif(pseudo=0 and missing)from 'gene_index/G*.parquet'")
print(a);assert a[0:2]==(18539892,3862)
b=ask("select count(*),sum(len(ordered_core_oids)),countif(ordered_core_oids is null)from 'occurrences_v1/*.parquet'")
assert b[0]==sum(z[1]for z in load(D/'EXPAND.json')['batches'])and not b[2]
c0=ask("""with a as (select kid,countif(callable and orig)n from target_hits group by 1),b as(select kid,countif(orig)m from 'results/ordinary_hits.parquet' group by 1)
select count(*),sum(n),sum(m),countif(coalesce(n,0)<>coalesce(ty_sites,0) or coalesce(m,0)<>coalesce(by_sites,0)),
countif(ty_sites>t_sites or by_sites>b_sites),countif(t_sites=0 and ty_sites is not null),countif(b_sites=0 and by_sites is not null)
from 'results/per_pattern.parquet'left join a using(kid) left join b using(kid)""")
print(b,c0)
assert list(c0)==[1120504,1133477,25341041,0,0,0,0]
e("create view h0 as from 'results/per_pattern.parquet'")
export(e,"""select key_level,mult_group,kind,count(*) as n,countif(t_sites>0)observable,countif(ty_sites>0)native_count,countif(ty_other>0)external_count,
countif(verdict='shift_only')shift_only,countif(verdict='internal_gap_only')internal_only,countif(r_sites>0)reverse_supported,countif(p is not null)conditional_test,
countif(isolate_bh<=0.05)BH05,countif(isolate_by<=0.05)BY05 from h0 group by 1,2,3 order by 1,2,3""",'by_definition')
export(e,"""select * from read_csv('place/R*/decisions.tsv',delim='\t',all_varchar=true,header=true,union_by_name=true)""",'center_evidence')
export(e,"""select lane,code,subtype,accepted,reason,evidence,count(*)n,count(distinct aa_sha256)aa from read_csv('place/R*/decisions.tsv',delim='\t',all_varchar=true,header=true,union_by_name=true)group by all order by 1,2,3""",'center_evidence_counts')
export(e,"""select count(*) centers,count(distinct oid) distinct_sites,code,tree,subtype,evidence,countif(callable) as observable,countif(prior_ref is not null) prior_exact from centers group by all order by code,tree""",'branch_assignments')
export(e,"""select a.*,b.stratum,b.code,b.panel,b.pid,b.key_level from 'results/t_exposure.parquet'a join keys0 b using(kid) where panel is not null""",'panel_target_source')
cmds=[load(k)for k in Path('state').glob('*.json') if 'cmd' in load(k)]
write(d/'commands.tsv',[dict(tag=k['name'],started=k['start'],status=k['status'],command=k['resume'],pid=k['pid'],user=k['user'],created=k['created'])for k in sorted(cmds,key=lambda v:v['start'])])
vers=[dict(package='python',version=sys.version.split()[0],location=sys.executable)]
for pkg in 'duckdb numpy scipy pandas biopython psutil requests'.split():
 try:vers.append(dict(package=pkg,version=im.version(pkg),location=str(im.distribution(pkg).locate_file(''))))
 except im.PackageNotFoundError:pass
for x in ['diamond version','hmmsearch -h','rpsblast+ -version','prodigal -v','g++ --version',str(O/'tools/epa-ng-env/bin/epa-ng')+' --version','__CA_ENVIRONMENTS__/ca-hmm/bin/mafft --version']:
 try:
  a0=subprocess.run(x.split(),capture_output=True,text=True,timeout=25)
  vers.append(dict(package=Path(x.split()[0]).name,version=' '.join((a0.stdout+a0.stderr).strip().splitlines()[:2])[:234],location=str(shutil.which(x.split()[0]))))
 except OSError as ex: print(ex)
write(d/'software.tsv',vers)
files=set()
for g in ['bin/*','inputs/*','FREEZE.json','census/*','inventory_v2/*','gene_index/*','panel/*.parquet','panel/controls/*','coverage/*','results/*','occurrences_v1/*','qc/*','scanner/*','query/combined.faa','query/reference.parquet','query/QUERY.json','place/R*/decisions.tsv','derived/G*/centers.parquet','evidence/G*/*.parquet','functions/G*/*.parquet','prior_exposure/*','delivery/*.tsv']:
 files.update(k for k in Path('.').glob(g)if k.is_file() and not k.name.endswith('.writing'))
files=sorted(files)
with ThreadPoolExecutor(4)as pool:
 sums=list(pool.map(sha,files))
atomic(d/'SHA256SUMS',''.join(f'{v}  {z}\n'for z,v in zip(files,sums)))
j=dict(utc=now(),root=I,parent=f['parent'],freeze_changed=changed,genes=a,occurrences=b,count_reconciliation=c0,oracle=load('qc/ORACLE.json'),raw=load('coverage/RAW.json'),coverage=load('census/SCOPE.json')['domains'],stats=load(D/'TESTS.json'),files=len(files),bytes=sum(k.stat().st_size for k in files),inventory_sha=sha(d/'SHA256SUMS'),recovered=dict(parseall='rescue + parse_fix, all 129 parsed',lane0='G007 repair7',screenlane1='G016 raw completeness, zero_check'))
put(d/'VERIFIED.json',j);print(now(),j['files'],j['bytes'])
