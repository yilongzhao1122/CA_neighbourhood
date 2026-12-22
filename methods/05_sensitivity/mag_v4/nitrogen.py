from ca_tree import *
from post import waitstage
z=Path('s5/nar');z.mkdir(exist_ok=True)
def main():
 c=db(4,9);e=c.execute
 e("""create table six as select s.*,k.pid,b.stratum,b.tree,b.j,b.split_id from 's4/sisters/main.parquet's join 's4/sisters/keys.parquet'k using(sid)
 join read_csv('s4/sisters/contrasts.tsv',delim='\t',header=true)b using(contrast,stratum)
 where s.joint_q<=0.05""")
 assert e('select count(*),count(distinct contrast),min(contrast),max(split_id) from six').fetchone()==(6,1,98,'beta_0b3813ba2a8a65fb')
 dump(c,"""select s.*,b.pos_t,b.pos_b,b.n_t,b.n_b,b.delta_pp,b.bh,b.by_q,t.full_arrangement from six s join 's5/fixed/book.parquet'b using(pid,stratum) join 's5/functional/titles.parquet't using(pid,stratum)where t.t=1 order by pid""",z/'six.tsv')
 e("""create table occ as select target,list(pid order by pid)pos from 's3/union/blocks/events.parquet's semi join six using(pid)where y>0 and stratum='beta'group by 1""")
 e("""create table pop as with b as (select d.*,o.pos,k.wid from 's4/sisters/design.parquet'd left join occ o on o.target=d.query_id join 's2/union/key.parquet'k on k.center_query_id=d.query_id where contrast=98)
 select b.*,m.leaf,m.domain_sha,m.start_aa,m.end_aa,f.partial_n,f.mobile_n,f.gc_local,r.GUNC_status from b join 's4/domain_map.parquet'm using(query_id,tree)join 's5/assembly/flags.parquet'f using(wid)join 's1/anchors.parquet'r using(query_id) where a=1 or pos is not null""")
 dump(c,"from pop order by a desc,query_id",z/'focal.tsv')
 e("""create table loc as select p.query_id,p.a,p.pos,p.leaf,l.*from pop p join 's5/members/local.parquet' l using(wid)""")
 dump(c,"from loc",z/'loc.parquet')
 # The focus was chosen after testing by all joint study × genus adjusted hits. Include all members in that side, without conditioning on occurrence, and every carrier on the other side.
 dump(c,"""select distinct aa_sha256,7 tier from loc anti join 's5/functional/members.parquet'using(aa_sha256)""",z/'requests.parquet')
 keys=dict(e(f"select aa_sha256,aa_sequence from 's2/dictionary/full/?.parquet' semi join '{z}/requests.parquet' using(aa_sha256)").fetchall())
 assert len(keys)==e(f"select count(*)from '{z}/requests.parquet'").fetchone()[0] and all(H(s)==k for k,s in keys.items())
 writefa(z/'tier7.faa',sorted(keys.items()))
 d=z/'CA';d.mkdir(exist_ok=True);bet=Path('s4/beta')
 x=fa(bet/'domains.faa');y=fa(bet/'references.faa')
 required=set(u for u, in e("select distinct leaf from pop").fetchall());assert required<=x.keys()
 writefa(d/'backbone.faa',sorted({**{k:x[k] for k in required},**y}.items()))
 put(z/'REQUEST.json',dict(utc=now(),tiers={'7':[len(keys),digest(z/'tier7.faa')]},focus=e("select a,count(*),count(pos),count(distinct leaf) from pop group by 1").fetchall(),references=len(y),design='All six project by genus adjusted hits, one terminal strong side and every corresponding carrier on the adjacent side in their selected contrast, plus all beta references. Post-hoc. Full matched denominators remain in design.parquet.'))
 print(load(z/'REQUEST.json'))
def ca():
 d=z/'CA';model=load('s4/beta/core50.result.json')['BIC']
 if not (d/'masks.json').exists():align(d,4)
 run(d,'ml',['%s'%IQ,'-s','core50.afa','-st','AA','-m',model,'-B',1000,'--alrt',1000,'-bnni','-T',4,'-seed',20261219,'--prefix','core50'],expected=['core50'+s for s in ['.treefile','.iqtree','.log']])
 assert {p.name for p in Phylo.read(d/'core50.treefile','newick').get_terminals()}==set(fa(d/'core50.afa'))
 put(d/'DONE.json',dict(utc=now(),model=model,n=len(fa(d/'core50.afa')),sha=digest(d/'core50.treefile')))
if __name__=='__main__':
 if sys.argv[1]=='prepare':main()
 else:
  waitstage('nar_prepare')
  if sys.argv[1]=='CA':ca()
  else:
   import anno_ko_extra as native,annotate_parse as ag
   k=sys.argv[1];native.root=ag.root=z;native.main(k,'7')
   assert digest(z/k/'models.tsv')==digest(Path('s5/annotation')/k/'models.tsv')
   ag.parse(k,7)
