from core import *
d=Path("panel/controls");d.mkdir(exist_ok=True)
c=db(12,27);e=c.execute
def tab(n,s):
 p=d/(n+'.parquet')
 if not p.exists():sqlcopy(e,s,p)
 e(f"create view {n} as from '{p}'")
tab('c07',f"""select s.*,v.f1,v.f2 from '{B}/s5/controls/sbtA_scopes.parquet' s join 'panel/sbt_variants.parquet' v using(new1,new2)
 where s.scope0='primary_70' and s.is_anchor=1 and has_both""")
assert e('select count(*),count(distinct wid), count(distinct (f1,f2))from c07').fetchone()==(190,190,26)
tab('panel_ids',"""select panel,unnest(string_split(trim(pids),' '))::bigint pid from read_csv('inputs/01_panels.tsv',all_varchar=true,delim='\t',header=true) where trim(pids)!=''""")
assert e("select count(distinct pid) from panel_ids").fetchone()[0]==82
tab('markers',f"""select m.fid, m.aa_sha256,m.tags,m.ko_pass,m.pfam_domains,m.member_label
 from '{B}/s5/members/ledger.parquet' m where regexp_matches(concat_ws('|',tags,member_label,pfam_domains),'(?i)\\b(purK|purE|cobW|Bestrophin\\w*|TerC|CynS|cyanase|SbtA_family|DabB_Ndh_shared_antiporter|CupAB|RbcL|CsoS2|NdhF3|NdhD3_shared_NDH_M|PF03328|PF03741|PF02492)\\b')""")
tab('families',f"""with a as (select fid, 'C24_prior' reason from 'panel/history_keys.parquet'where fid is not null
 union select t.fid, i.panel from 'panel/tokens.parquet't join panel_ids i using(pid)
 union select f1,'C07' from c07 union select f2,'C07'from c07
 union select fid,'C24_direct' from markers)
 select a.fid,f.family_id,string_agg(distinct a.reason,','order by a.reason) controls,any_value(g.fid is null) supplemental
 from a join '{B}/s2/union/dict.parquet'f using(fid) left join 'panel/family_map.parquet'g using(fid)group by 1,2""")
tab('direct',f"""with a as (from '{B}/s3/union/primary/class/single.parquet' union all from '{B}/s3/union/primary/class/single_pos.parquet'),
 b as (select pid,t.relative_ORF rel,t.token,abs(t.token) fid from '{B}/s2/union/patterns.parquet'p join '{B}/s2/union/tokens.parquet't on p.rep=t.wid and 1::bigint<<(if(t.relative_ORF<0,t.relative_ORF+10,t.relative_ORF+9))::bigint=p.mask where p.kind in (1,2))
 select a.*,b.rel,b.token,c.* from b join families c using(fid) join a using(pid)""")
tab('direct_loci',f"""select d.stratum,d.pid,d.fid,d.kind,w.t,l.*exclude(fid)
 from '{B}/s5/members/local.parquet' l join 'panel/membership.parquet'w using(wid)
 join direct d on d.fid=l.fid and w.stratum=d.stratum and (d.kind=1 or (d.rel=l.relative_ORF and d.token=d.fid*if(l.same_strand,1,-1)))where w.key_level='main'""")
err=e("""select count(*) from direct left join(select pid,stratum,count(distinct wid)filter(where t=1) nt,count(distinct wid)filter(where t=0) nb from direct_loci group by 1,2)using(pid,stratum) where nt is distinct from pos_t or nb is distinct from pos_b""").fetchone()[0];print('direct_err',err)
assert not err
tab('added',f"""select m.*,m.aa_sha256=f.family_id representative,k.aa_sha256 is not null known_member from '{B}/s5/members/ledger.parquet'm join families f using(fid)left join (select distinct aa_sha256 from direct_loci union select aa_sha256 from markers) k using(aa_sha256) where supplemental""")
tab('full_map',f"""select m.fid,m.family_id,m.controls,f.* exclude(fid) from families m join '{B}/s5/members/families.parquet'f using(fid)""")
tab('full_refs',"""with b as (select a.*,row_number()over(partition by fid order by aa_sha256) rn from added a),
 x as (select aa_sha256,fid,representative,known_member from b where representative or known_member or rn<=16),
 y as (select r.*exclude(role0),case when s.fid is not null then 'family'else r.role0 end role0 from 'query/reference.parquet' r left join families s using(fid))
 select * from y union all by name select 829204+row_number()over(order by aa_sha256) ref_id,aa_sha256,fid,'family' role0,representative,known_member source_member,false near_primary,true focal from x anti join y using(aa_sha256)""")
assert e('select count(*),count(distinct aa_sha256),max(ref_id) from full_refs').fetchone()[0]==e('select count(distinct aa_sha256)from full_refs').fetchone()[0]
lookup={i[0].encode():i[1]for i in e('select aa_sha256,ref_id from full_refs where ref_id>829204').fetchall()}
p=Path('query/combined.faa')
if not p.exists():
 with open('query/refs.faa','rb')as inj,open('query/combined.tmp','wb')as dest:
  shutil.copyfileobj(inj,dest,2**21)
  # whole v4 read-only protein file, FASTA records, no new MAG search
  h=hashlib.sha256();match=False
  with (B/'s2/dictionary/pool.faa').open('rb',buffering=4*1024**2)as f:
   for line in f:
    h.update(line)
    if line.startswith(b'>'):
     i=lookup.pop(line[1:].split()[0],None);match=i is not None
     if match:dest.write(b'>%d\n'%i)
    elif match:dest.write(line)
   assert not lookup and h.hexdigest()==load('query/QUERY.json')['sha']
 Path('query/combined.tmp').replace(p)
exe=os.environ['TA']+'/diamond'
subprocess.run([exe,'makedb','-p','10','--in',str(p),'--db','query/combined'],check=True)
a={name:e('select count(*) from '+name).fetchone()[0]for name in 'panel_ids c07 families markers added direct direct_loci full_refs'.split()}
a.update(utc=now(),errs=err,sha=sha(p),files={str(x):sha(x)for x in d.glob('*.parquet')});put(d/'SUMMARY.json',a);print(a)
