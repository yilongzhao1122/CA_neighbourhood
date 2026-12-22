from core import *
D=Path('results')
def setup(t,gb):
 c=db(t,gb);e=c.execute
 assert (D/'MASTER.json').exists()
 for n in 'keys0 cohort centers targets pairs0 pairs members pools hosts fhits basehits unionhits target_hits paired_hits pair_counts qmap'.split():
  e(f"create view {n} as from '{D}/{n}.parquet'")
 e("create view h as from basehits union all from unionhits")
 def save(s,n):
  dest=D/(n+'.parquet')
  if not dest.exists():sqlcopy(e,s,dest)
  e(f"create view {n} as from '{dest}'")
 return c,e,save
def sizes(prefix='',unit='oid'):
 p=prefix
 return f"""count(distinct {unit}) {p}sites,count(distinct aid){p}assemblies,count(distinct sid){p}strains,count(distinct named_species){p}species,
 count(distinct genus){p}genera,count(distinct project){p}projects,countif(sid is null){p}no_strain,
 countif(named_species is null){p}no_species,countif(genus is null){p}no_genus,countif(project is null){p}no_project"""
def export(e,q,name):
 p=D/(name+'.tsv.gz');t=p.with_name(p.name+'.writing')
 n=e(f"""copy ({q}) to '{t}' (format csv,delimiter '\t',header,compression gzip)""").fetchone()[0]
 t.replace(p);print(now(),p,n,flush=True)
