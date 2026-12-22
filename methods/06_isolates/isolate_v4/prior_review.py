from statlib import *
d=Path('prior_exposure');d.mkdir(exist_ok=True);c,e,save=setup(7,18)
s7=load(V/'s7/isolates/FROZEN.json');s8=load(V/'s8/isolates/FROZEN.json')
for i in (7,8):
 j=list(read(V/f's{i}/isolates/results.tsv'))
 assert len(j)==(29 if i==7 else 12)
 write(d/f'v31_s{i}_retained.tsv',j)
q=[]
def h(s):return hashlib.sha256(s.upper().strip('*').encode()).hexdigest()
for n,r in list(s7.items())+list(s8.items()):
 v=r['query_sequences'];q.append(dict(panel=7 if n in s7 else 8,query_key=n,window_id=r['window_id'],partner_locus=r.get('partner_locus_id',''),code=r.get('query_CA_class','beta'),side=r['partner_transcription_order'],same=int(r['same_strand']),anchor_sha=h(v['Q_CA']),partner_sha=h(v.get('Q_candidate',v.get('Q_SbtA'))),third_sha=h(v['Q_PII'])if 'Q_PII'in v else ''))
write(d/'frozen.tsv',q)
e("create table q as from read_csv('prior_exposure/frozen.tsv',delim='\t')")
q2=f"""select q.*,m.family_id,m.fid,k.fid third_fid,exists(select 1 from 'panel/controls/full_refs.parquet' f where f.fid=m.fid and role0='family') included from q left join
 (select aa_sha256,fid,family_id from '{B}/s2/dictionary/union/members.parquet' join '{B}/s2/union/dict.parquet'using(family_id))m on m.aa_sha256=q.partner_sha left join
 (select aa_sha256,fid from '{B}/s2/dictionary/union/members.parquet' join '{B}/s2/union/dict.parquet'using(family_id))k on k.aa_sha256=q.third_sha"""
e('create temp table o as '+q2)
assert e('select count(*)from o').fetchone()[0]==41
e("""create table a as select x.*,l.aid,l.rid,l.ord0,l.lo,l.hi_lift,l.oid,l.strand,l.qid,l.fid,l.tier,l.total,l.circ,f.central,y.reason,ff.bits,ff.runner_bits,ff.best_fid,ff.runner_fid
 from (select oid,aa_sha256,protein_id from 'genomes/prior/cds.parquet')x join 'calls/G000/ledger.parquet'l using(oid)
 join 'derived/G000/flags.parquet'f using(oid) left join 'derived/G000/domains.parquet'y on l.qid=y.qid
 left join 'align/G000/family.parquet'ff on l.qid=ff.qid""")
out=[]
for rec in load(V/'s8/isolates/UNION.json'):
 acc=rec['assembly']
 ro={k:rec[k]for k in 'assembly record_id anchor_partner_gap_bp partner_third_gap_bp anchor_AA_SHA256 partner_AA_SHA256 third_AA_SHA256'.split()}
 z=e("""select i.oid,i.protein_id,b.protein_id,t.protein_id,i.central,i.reason,b.fid,t.fid,t.tier,t.best_fid,t.runner_fid,t.bits,t.runner_bits,
 if(i.strand=1,b.lo-i.hi_lift-1,i.lo-b.hi_lift-1)g1,if(i.strand=1,t.lo-b.hi_lift-1,b.lo-t.hi_lift-1)g2,
 (select count(*)from fhits where oid=i.oid and pid=-701 and orig) domain_pair,
 (select count(*)from basehits where oid=i.oid and pid=__CA_PATTERN_007__ and orig) fid_pair
 from a i join a b using(rid)join a t using(rid)join cohort v on i.aid=v.aid
 where i.aa_sha256=?and b.aa_sha256=?and t.aa_sha256=?and i.strand=b.strand and b.strand=t.strand and (b.ord0-i.ord0)*i.strand=1 and (t.ord0-b.ord0)*i.strand=1 and v.accession=?""",[rec[k+'_AA_SHA256']for k in ('anchor','partner','third')]+[acc]).fetchall()
 z=list(set(z));assert len(z)==int(acc!='__CA_ACCESSION_012__'),(acc,z)
 fields='oid anchor_protein partner_protein third_protein status decision partner_fid third_fid third_tier third_first third_second bits runner_bits checked1 checked2 PF_pair anon_pair'.split()
 if z:assert z[0][13:15]==(int(rec['anchor_partner_gap_bp']),int(rec['partner_third_gap_bp']))
 row=ro|dict(zip(fields,z[0]if z else ['']*len(fields)))
 row['result']='scope_conflict' if not z else 'center_not_recovered'if row['status']!='beta'else 'third_competing'if not row['anon_pair']else 'recovered'
 out.append(row)
print(collections.Counter(r['result']for r in out),flush=True)
write(d/'prior_triples.tsv',out)
# Check earlier source contrasts against the new family mapping, retaining distinct exposure.
e("""create table k as select oid,fid from 'calls/*/ledger.parquet'anti join 'qc/discordant.parquet'using(qid) where fid in (select fid from o)and is_full=1""")
e("""create table offsets as select x.oid,x.code,x.aid,x.exposure,z.rel,x.strand,
 x.oid-x.ord0+((x.ord0+l.total+x.strand*z.rel)%l.total)as partner_oid
 from centers x join 'calls/*/ledger.parquet'l using(oid)cross join range(-10,11)z(rel)where z.rel<>0 and x.callable""")
e("""create table vv as select j.query_key,p.oid,p.aid,p.code,p.rel,p.partner_oid,p.exposure from offsets p join k on p.partner_oid=k.oid
 join o j on j.code=p.code and j.fid=k.fid and sign(p.rel)=j.side join 'calls/*/ledger.parquet'w on p.partner_oid=w.oid where j.panel=7 and (p.strand=w.strand)::int=j.same""")
sqlcopy(e,'from vv',d/'panel7_member_hits.parquet')
rows=e("""select o.*,z.positive,z.old_pos,z.other_pos from o left join (select query_key,count(distinct oid)positive,count(distinct oid)filter(where exposure='panel')old_pos,count(distinct oid)filter(where exposure='other_source')other_pos from vv group by 1)z using(query_key) order by panel,query_key""")
f=[x[0]for x in rows.description];rr=[dict(zip(f,r))for r in rows.fetchall()];write(d/'prior_query_map.tsv',rr)
j=dict(utc=now(),n=len(rr),prior7=sum(k['old_pos']or 0 for k in rr),mapped7=sum(k['included']for k in rr if k['panel']==7),old_triples=collections.Counter(r['result']for r in out))
print(j);put(d/'DONE.json',j)
