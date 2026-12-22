from ca_tree import *
from post import waitstage
z=Path('s5/nar');waitstage('nar_pfam');waitstage('nar_ko')
c=db(4,8);e=c.execute
e("""create table m as select aa_sha256,accepted_ko,accepted_defs,architecture,labels,positions_aa,min_hmm_cov from 's5/functional/members.parquet' union all select aa_sha256,accepted_ko,accepted_defs,architecture,labels,positions_aa,min_hmm_cov from 's5/nar/requests.parquet'left join 's5/nar/Pfam/t7/by_member.parquet' using(aa_sha256)left join 's5/nar/KOfam/t7/by_member.parquet' using(aa_sha256)""")
e("""create table loc as select l.*,m.*exclude(aa_sha256),f.family_id as anon_group,b.family_id bilateral from 's5/nar/loc.parquet'l join m using(aa_sha256)join 's2/union/dict.parquet'f using(fid) left join 's2/dictionary/bilateral/members.parquet'b using(aa_sha256)""")
assert e("select count(*),count(bilateral)from loc").fetchone()==(4240,4240)
dump(c,'from loc order by a desc,query_id,relative_ORF',z/'members.tsv')
dump(c,"""select fid,anon_group,relative_ORF,accepted_ko,count(*)n,mode(architecture)mode_arch,count(distinct architecture) n_domains,min(aa_len)min_len,max(aa_len)max_len,count(distinct bilateral)bidir_ids,mode(bilateral)modal_cluster from loc where fid in (__CA_FAMILY_008__,__CA_FAMILY_009__,__CA_FAMILY_007__,__CA_FAMILY_010__,__CA_FAMILY_011__)group by 1,2,3,4 order by fid,n desc""",z/'splits.tsv')
dump(c,"""select a,relative_ORF,same_strand,accepted_ko,count(*) n,count(distinct fid)anon_clusters,mode(labels)major_arch,min(adjacent_gap_bp)min_gap,median(adjacent_gap_bp)median_gap,max(adjacent_gap_bp)max_gap
 from loc where relative_ORF<0 group by 1,2,3,4 order by 1,2,5 desc""",z/'positions.tsv')
e("""create table profiles as select query_id,a,any_value(pos) pos,
 list(if(same_strand=1,coalesce(accepted_ko,'?'),'rev:'||coalesce(accepted_ko,'?'))order by relative_ORF) filter(where relative_ORF<0)up,
 countif(same_strand=1 and relative_ORF<0 and accepted_ko='K02575')n_nark,countif(same_strand=1 and relative_ORF=-1 and accepted_ko='K00374') direct_i,
 max(if(relative_ORF=-1,coalesce(accepted_ko,labels,'?'),null)) minus1,
 countif(partial<>'00') n_partial from loc group by 1,2""")
dump(c,"""select *,array_to_string(up,' ') as ordered_KO from profiles order by a desc,query_id""",z/'profiles.tsv')
def types():
 for r in tsv(z/'profiles.tsv'):
  v=r['ordered_KO'].split()
  assert len(v)==10
  i=[i for i in range(7)if v[i:i+4]==['K00370','K00371','K00373','K00374']]
  pos=max(i)if i else None
  n=0
  if i:
   while pos-n-1>=0 and v[pos-n-1]=='K02575':n+=1
  yield dict(query_id=r['query_id'],a=r['a'],hit=int(bool(r['pos']!='NA')),upstream=r['ordered_KO'],nK=r['n_nark'],minus1=r['minus1'],G=-10+pos if i else '',I=-7+pos if i else '',consecutive_K=n,downstream_spacer=6-pos if i else '',group=('K'*n+'GHJI'+'·'*(6-pos)+'β')if i else '未见完整同向四亚基架构')
write(z/'motif.tsv',types())
dump(c,"""select a,hit,"group",count(*)n,mode(minus1)modal_last from read_csv('s5/nar/motif.tsv',header=true,delim='\t') group by 1,2,3 order by 1,2,4 desc""",z/'motif_summary.tsv')
dump(c,"""select a,hit,count(*)n,countif("G" is not null) complete_GHJI,countif("G" is not null and consecutive_K>=1) KGHJI,countif(consecutive_K>=2) KKGHJI,countif("I"=-1) adjacent,countif("I"=-2) one_spacer,countif("G" is not null and "I"< -2) more_spacers from read_csv('s5/nar/motif.tsv',header=true,delim='\t')group by 1,2 order by 1,2""",z/'motif_totals.tsv')
dump(c,"""select a,bilateral,count(distinct accepted_ko) ko_count,string_agg(distinct accepted_ko,';'order by accepted_ko) canonical_KO,count(*)n from loc where fid=__CA_FAMILY_007__ and relative_ORF in(-5,-4) group by 1,2 order by n desc""",z/'bidir.tsv')
f=fa(z/'tier7.faa')
for p in ['annotation','annotation_extra']:
 f.update(dict(e(f"""select aa_sha256,protein from 's5/{p}/sequences.parquet' semi join loc using(aa_sha256)""").fetchall()))
assert all(H(s)==k for k,s in f.items())
pfs=[str(x)for x in Path('s5').glob('annotation*/Pfam/t*/records.parquet')]+[str(z/'Pfam/t7/records.parquet')]
e(f"""create table records as select *from read_parquet({pfs}) semi join loc using(aa_sha256)""")
# Separate paralogous transporters by retaining all full domains, without merging their copies within each MAG.
for name,ko,pf in [('NarK','K02575','PF07690'),('NarG','K00370','PF00384'),('NarH','K00371','PF14711'),('NarI','K00374','PF02665')]:
 d=z/name;d.mkdir(exist_ok=True)
 records=dicts(e(f"""with y as (select *, (hmm_to-hmm_from+1)/model_length cov from records where pfam='{pf}')
 select l.query_id,l.mag_key,l.aa_sha256,l.neighbor_id,l.relative_ORF,l.fid,l.leaf ca_leaf,l.a,l.accepted_ko,l.architecture,y.pfam,y.ali_from,y.ali_to,y.cov
 from loc l left join y using(aa_sha256) where l.accepted_ko='{ko}'and relative_ORF<0 and same_strand=1 order by l.query_id,l.relative_ORF,y.ali_from"""))
 seq={}
 for t in records:
  k=t['aa_sha256'];t['leaf']=''
  if t['cov'] is not None and t['cov']>=.6:
   s=f[k][t['ali_from']-1:t['ali_to']];t['leaf']='D'+H(s)[:24];seq[t['leaf']]=s
 write(d/'loci.tsv',records);writefa(d/'backbone.faa',sorted(seq.items()))
 put(d/'INPUT.json',dict(utc=now(),domain=pf,ko=ko,records=len(records),tips=len(seq),n_eligible=sum(bool(t['leaf'])for t in records),criterion='All detected upstream co-oriented instances, native KO and GA model coverage >=60% within this descriptive sample. Partial, multiple and missing records retained.'))
 print(name,len(seq),flush=True)
put(z/'PARSED.json',dict(utc=now(),profiles=212,positions=4240,source=digest(z/'members.tsv'),warning='KO names denote homologs only. Symbol K=K02575, G=K00370, H=K00371, J=K00373, I=K00374, dot=one intervening ORF. Require unique accepted KO per position. Duplicate NarK not presumed to share specificity.'))
