from common import *
from concurrent.futures import ThreadPoolExecutor
z=Path('s5/nar/check');z.mkdir(exist_ok=True)
c=db(5,12);e=c.execute
lib={r['model']:r for r in csv.DictReader(open('s5/annotation/KOfam/models.tsv'),delimiter='\t') if r['model']in ('K02575','K00370','K00371','K00373','K00374')}
assert len(lib)==5
def target():
 e("""create table pop as
 select wid,center_query_id as q,'matched' design,stratum,t,a.target anchor_id,genus,study_id,phylum,mag_key,m from 's3/union/primary/class/membership.parquet'a
 union all select k.wid,d.query_id,'side98',d.stratum,a,d.query_id,d.genus,d.study_id,d.phylum,d.mag_key,1 from 's4/sisters/design.parquet'd join 's2/union/key.parquet'k on k.center_query_id=d.query_id where contrast=98""")
 assert e('select count(*) from pop').fetchone()[0]==131909
 e("""create table ups as select l.wid,center_query_id,relative_ORF,neighbor_id,aa_sha256,same_strand,partial,adjacent_gap_bp,fid from 's5/members/local.parquet'l semi join pop using(wid)where relative_ORF<0""")
 assert e('select count(*)=10*count(distinct wid) and count(*)=count(distinct(wid,relative_ORF))from ups').fetchone()[0]
 e("""create table todo as select distinct aa_sha256 from ups anti join 's5/functional/members.parquet'using(aa_sha256)anti join 's5/nar/requests.parquet'using(aa_sha256)""")
def fetch():
 p=z/'missing.faa';tmp=z/'writing.faa'
 if (z/'PREP.json').exists():
  m=load(z/'PREP.json');assert digest(p)==m['sha']and m['n']==e('select count(*)from todo').fetchone()[0];return p
 with tmp.open('w')as f:
  u=e("select aa_sha256,aa_sequence from 's2/dictionary/full/?.parquet' semi join todo using(aa_sha256) order by 1")
  n=0
  while seq:=u.fetchmany(5000):
   for k,s in seq:
    assert H(s)==k and len(s)>0;f.write('>'+k+'\n'+s+'\n');n+=1
 assert n==e('select count(*)from todo').fetchone()[0]
 tmp.replace(p);write(z/'profiles.tsv',list(lib.values()))
 put(z/'PREP.json',dict(utc=now(),n=n,sha=digest(p),n_proteins=e("select count(distinct aa_sha256)from ups").fetchone()[0],purpose='Post hoc coverage check. Five KO profiles against previously unscanned sequences only. Same thresholds. No changes to anonymous tests.'))
 print(now(),load(z/'PREP.json'),flush=True)
 return p
def run(k):
 db0=Path(load(O/'tools/downstream_resources/KOFAM_SOURCE_PREPARATION.json')['database_reuse'])
 src=db0/'profiles'/(k+'.hmm');assert digest(src)==lib[k]['sha256']
 path=z/(k+'.tbl');tag=z/(k+'.json')
 if tag.exists():assert digest(path)==load(tag)['sha'];return
 tmp=path.with_suffix('.writing')
 cmd=['/usr/bin/hmmsearch','--cpu','0','--seed','42','--noali','-o','/dev/null','-T','0','--tblout',str(tmp),str(src),str(faa)]
 subprocess.run(cmd,check=True)
 with tmp.open('rb')as f:f.seek(-100,2);assert b'# [ok]'in f.read()
 tmp.replace(path);put(tag,dict(utc=now(),cmd=cmd,sha=digest(path),profile_sha=digest(src)))
def count():
 new=[]
 for k,h in lib.items():
  for line in (z/(k+'.tbl')).open():
   if line.startswith('#'):continue
   a=line.split();assert a[2]==k
   val=float(a[5 if h['score_type']=='full'else 8])
   if val>=float(h['threshold']):new.append(dict(aa_sha256=a[0],KO=k,score=val))
 write(z/'hits.tsv',new)
 pfs=[str(x)for x in Path('s5').glob('annotation*/KOfam/t*/records.parquet')]+['s5/nar/KOfam/t7/records.parquet']
 e(f"""create table pos as select distinct aa_sha256,KO,score from read_parquet({pfs}) semi join ups using(aa_sha256)where native_pass=1 and KO in {tuple(lib)} union all select *from read_csv('{z}/hits.tsv',header=true,delim='\t')""")
 assert not e("select *from pos semi join todo using(aa_sha256)group by all having count(*)>1 limit 1").fetchall()
 dump(c,'from pos',z/'calls.parquet')
 e("""create table matrix as with y as (select aa_sha256,string_agg(distinct KO,'|'order by KO)mark from pos group by 1)
 select wid,string_agg(case when mark is null then '.' when contains(mark,'|')then '?' else if(same_strand=1,tag,lower(tag)) end,''order by relative_ORF) path10,
 list(if(same_strand=1,1,-1)*fid order by relative_ORF) ids,list(adjacent_gap_bp order by relative_ORF) gap,
 list(neighbor_id order by relative_ORF) members,countif(partial<>'00') n_partial
 from (select *,case mark when 'K02575'then 'K'when 'K00370'then 'G'when 'K00371'then 'H'when 'K00373'then 'J'when 'K00374'then 'I'end tag from ups left join y using(aa_sha256))group by wid""")
 e("""create table fullset as select p.*,m.*exclude(wid),contains(path10,'GHJI') ghji,contains(path10,'KKGHJI') kkghji,
 regexp_matches(path10,'KKGHJI.$') one_gap,ends_with(path10,'KKGHJI') adjacent,regexp_matches(path10,'GHJI.$') four_one,
 ids[6]=__CA_FAMILY_007__ and ids[7]=__CA_FAMILY_007__ has__CA_PATTERN_008__ from pop p join matrix m using(wid)""")
 dump(c,'from fullset',z/'all.parquet')
 dump(c,"""select design,stratum,t,count(*)n,count(distinct mag_key)mags,countif(ghji) GHJI_n,countif(kkghji) KKGHJI_n,countif(one_gap) twoK_one_spacer,countif(adjacent)n_adjacent,countif(four_one)four_one_n,countif(has__CA_PATTERN_008__)pair_n,countif(has__CA_PATTERN_008__ and four_one)pair_four_one,countif(has__CA_PATTERN_008__ and one_gap)pair_twoK_one,
 countif(contains(path10,'?'))conflicts from fullset group by 1,2,3 order by 1,2,3""",z/'summary.tsv')
 dump(c,"""select * from fullset where ghji or has__CA_PATTERN_008__ or contains(path10,'?')order by design,stratum,t desc,q""",z/'carriers.tsv')
 dump(c,"""select r.*,f.path10,if(contains(f.path10,'GHJI')=(r."G" is not null)and (r.consecutive_K>=2)=f.kkghji,'same','review') as check_212
 from read_csv('s5/nar/motif.tsv',header=true,delim='\t',nullstr='NA')r join fullset f on f.q=r.query_id where design='side98'order by 1""",z/'verify.tsv')
 dump(c,"""with b as (select distinct pid from 's4/atlas/support.parquet' s semi join (select q query_id from fullset where design='side98'and t=1 and one_gap) u using(query_id))
 select f.pid,f.stratum,f.n_t,f.pos_t,f.n_b,f.pos_b,f.info,f.delta_pp,f.ci_lo,f.ci_hi,f.p,f.bh,f.by_q,f.genera_t,f.projects_t,f.zero_type,
 h.full_arrangement from 's5/fixed/book.parquet'f join b using(pid)join 's5/functional/titles.parquet'h using(pid,stratum) where f.stratum='beta' and h.t=1 and f.leftmost=-7 and f.rightmost=0 and f.n_core=7 order by f.pos_t desc,f.pid""",z/'seven.tsv')
 print(e("select design,t,count(*),countif(one_gap),countif(ghji)from fullset where stratum='beta'group by 1,2").fetchall())
 put(z/'DONE.json',dict(utc=now(),windows=e("select count(*),count(distinct wid)from fullset").fetchone(),sha=digest(z/'all.parquet'),code='K=K02575 G=K00370 H=K00371 J=K00373 I=K00374. uppercase same strand; lowercase opposite; dot none of these profiles; question mark more than one of these. Positions -10 to -1. Only exploratory evidence. Profiles not competitive vs all KOs for the newly checked proteins.'))
target();faa=fetch()
with ThreadPoolExecutor(5)as ex:list(ex.map(run,lib))
count()
