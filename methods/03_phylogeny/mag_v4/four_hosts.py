"""Follow the closest hosts of the phosphate example without changing hypothesis definitions."""
from common import *
from Bio import SeqIO
from tree_compare import rows
d=Path('s5/regions');w=Path('s6/four_hosts');w.mkdir(exist_ok=True)
env=Path('__CA_CLINKER_ENVIRONMENTS__/mag_mining/bin')
c=db(2,6);e=c.execute
a=['__CA_LOCUS_002__','__CA_LOCUS_003__','__CA_LOCUS_004__','__CA_LOCUS_005__']
b={r['mag_key']for r in rows('s4/hosts/blocks.tsv') if r['broad']=='__CA_MAG_002__'}
assert b=={v.split('_')[0]for v in a}
q=tuple(a)
inputs=[str(d/'gbk'/(x+'.gbk'))for x in a];assert all(Path(i).exists() for i in inputs)
cmd=[str(env/'clinker'),*inputs,'-j','2','-i','0.3','-s',str(w/'session.json'),'-p',str(w/'index.html'),'-o',str(w/'alignments.tsv'),'-dl','\t','-dc','6','-ufo']
if not (w/'native.json').exists():
 assert not (w/'session.json').exists()
 with (w/'native.log').open('w')as f:subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,check=True,env=dict(os.environ,PATH=str(env)+':'+os.environ['PATH'],MPLCONFIGDIR=str(N/'tmp')))
 put(w/'native.json',dict(utc=now(),cmd=cmd,inputs={k:digest(k)for k in inputs},sha={k:digest(w/k) for k in ['session.json','alignments.tsv','index.html']},version='0.0.31'))
j=load(w/'session.json')
g={}
for l in j['loci'].values():
 k=l['name'];gs=[j['genes'][u]for u in l['genes']];rec=SeqIO.read(d/'gbk'/(k+'.gbk'),'genbank')
 assert len(gs)==len(rec.features)and any(r['label']==k for r in gs)
 for x,y in zip(gs,rec.features):
  u=y.qualifiers['locus_tag'][0]
  assert x['label']==u and x['start']==int(y.location.start)and x['end']==int(y.location.end)
  g[k,u]=1
dump(c,f"""select a.query_id,a.mag_key,a.genus,a.study_id,a.CA_class,a.full_window,a.completeness,a.contamination,
 a.GUNC_status,a.species_cluster,t.branch,t.assignment_status,t.mobile_n, t.partial_n,t.aa_sha256
 from 's1/anchors.parquet'a join 's4/atlas/loci.parquet't using(query_id) where a.query_id in {q} order by 1""",w/'loci.tsv')
dump(c,f"""select l.*exclude(sequence),l.strand=l.center_strand as forward,l.rel=0 is_center,u.family_id,
 a.member_label,a.tags,m.accepted_ko,m.accepted_defs,m.architecture from 's5/regions/contexts.parquet'l
 left join 's2/union/dict.parquet'u using(fid) left join 's5/members/ledger.parquet'a using(aa_sha256)
 left join 's5/functional/members.parquet'm using(aa_sha256) where l.anchor in {q} order by l.anchor,l.rel""",w/'positions.tsv')
coord={(v['anchor'],v['query_id']):v for v in rows(w/'positions.tsv')}
assert set(coord)==set(g)
detail=[]
for row in (w/'alignments.tsv').read_text().splitlines():
 if ' vs 'in row:i,k=row.split(' vs ');continue
 if '\t'not in row or row.startswith('Query'):continue
 x,y,ident,sim=row.split('\t')[:4];l=coord[i,x];r=coord[k,y]
 detail.append(dict(a=i,b=k,x=x,y=y,p=int(l['rel']),q=int(r['rel']),direction=l['forward']==r['forward'],fid_a=l['fid'],fid_b=r['fid'],identity=float(ident),similarity=float(sim)))
write(w/'pair_links.tsv',detail)
from statistics import mean
s=[]
for x,y in sorted({(r['a'],r['b'])for r in detail}):
 h=[r for r in detail if r['a']==x and r['b']==y and r['direction']and r['p']!=0 and r['q']!=0]
 eq=[r for r in h if r['p']==r['q']]
 trip=[r for r in h if r['fid_a'] in ['__CA_FAMILY_001__','__CA_FAMILY_002__','__CA_FAMILY_003__'] and r['fid_a']==r['fid_b']]
 s.append(dict(a=x,b=y,flanks=len(eq),mean_id=mean(r['identity']for r in eq)if eq else None,core_links=len(trip),core_pos=','.join(str(r['p'])+'>'+str(r['q'])for r in trip),core_id=','.join(str(r['identity'])for r in trip)))
assert len(s)==6;write(w/'review.tsv',s)
# Same anonymous adjacent triplet vs fixed position mask. Search all 110679 target loci by original role.
e("""create table marks as select l.wid,l.query_id,l.CA_class,l.mag_key,l.genus,l.study_id,l.full_window,l.branch,
 min(x.relative_ORF)filter(where x.token=__CA_FAMILY_001__)as example9,
 bool_or(x.relative_ORF=-9 and x.token=__CA_FAMILY_001__)and bool_or(x.relative_ORF=-7 and x.token=__CA_FAMILY_003__) exact_pair
 from 's4/atlas/loci.parquet'l join 's2/union/tokens.parquet'x using(wid)group by 1,2,3,4,5,6,7,8""")
dump(c,"""select m.*,a.relative_ORF as first_pos,b.relative_ORF as middle_pos,u.relative_ORF as last_pos
 from marks m join (from 's2/union/tokens.parquet'where token=__CA_FAMILY_001__)a using(wid)
 join (from 's2/union/tokens.parquet'where token=__CA_FAMILY_002__)b using(wid)join (from 's2/union/tokens.parquet'where token=__CA_FAMILY_003__)u using(wid)
 where b.relative_ORF=a.relative_ORF+1 and u.relative_ORF=a.relative_ORF+2 order by 3,2,11""",w/'triplets.tsv')
assert {r['query_id']for r in rows(w/'triplets.tsv')}>=set(a)
dump(c,"""select CA_class,count(*)loci,countif(full_window)n_full,countif(had)visible_triplet,countif(full_window and had)as full_triplet,
 countif(full_window and exact_pair)full_pair,countif(full_window and had and exact_pair)full_both
 from (select l.*,m.exact_pair,t.query_id is not null had from 's4/atlas/loci.parquet'l left join marks m using(query_id)
 left join (select distinct query_id from read_csv('s6/four_hosts/triplets.tsv',delim='\t',header=true))t using(query_id)) group by 1 order by 1""",w/'prevalence.tsv')
put(w/'DONE.json',dict(utc=now(),n=len(a),n_cds=len(g),n_links=len(detail),n_pairs=len(s),selection='4 MAGs in broad host block of __CA_MAG_002__. All were already in 208 MAG audit. Extra descriptive analysis, unrestricted triplet offset in ±10. No inference or new class.'))
