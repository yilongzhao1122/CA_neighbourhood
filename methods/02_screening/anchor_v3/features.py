from panel import *
import math
def classify(l,v,d,remove=set(),rm_templates=set()):
 geom=collections.defaultdict(list)
 for j,z in v.items():
  if j in rm_templates:continue
  if z[2]>=100 and z[3]>=60 and z[5].startswith('HHH:' if l=='gamma' else 'CHC:'):geom[z[5][4:]].append(j)
 allowed={'beta':{'3TEN','3VQJ'},'gamma':{'9QEV'}}.get(l,set())
 ge=sorted([(len(y),len(set(y)-allowed),x)for x,y in geom.items()],reverse=True)
 nv,np,tri=ge[0]if ge else(0,0,'')
 agree=nv>=(3 if l=='gamma'else 2) and np>=(2 if l=='gamma'else 1) and not(len(ge)>1 and ge[0][:2]==ge[1][:2])
 pos=[];neg=[]
 for j,z in d.items():
  if j in remove or z[2]<70 or z[3]<50:continue
  role,src=cat[l][j]
  if role=='pos' and z[0]>=(.35 if l=='beta'else .40) and z[1]>=(.7 if l=='beta'else .8):
   pos.append((z[3],j,z[0],z[1]))
  elif role in ('nd','other','rival'):neg.append((z[3],j,z[0],z[1]))
 a,pa,pid,cov=max(pos,default=(0,'',0,0));b,pb,nid,ncov=max(neg,default=(0,'',0,0))
 margin=bool(a and 10*a>=11*b)
 return dict(votes=nv,active_templates=np,sites=tri,site_ok=agree,best_positive=pa,pos_score=a,identity_pos=pid,coverage_pos=cov,best_competitor=pb,comp_score=b,identity_comp=nid,coverage_comp=ncov,support=margin,sensitivity50=any(i[2]>=.5 and i[0]*10>=11*b for i in pos),sensitivity60=any(i[2]>=.6 and i[0]*10>=11*b for i in pos),site_conflict=len(ge)>1)
def each(l):
 wtfix=iter(rows('gamma/cad_WT.tsv'))if l=='gamma' else None
 if wtfix:assert Path('gamma/CORRECTION.json').exists()
 for z in rows(l+'/comparisons.tsv'):
  v=json.loads(z['geometry']);d=json.loads(z['panel'])
  if wtfix:
   t=next(wtfix);assert t['id']==z['aa_sha256']
   d.pop('CAD',None)
   if int(t['span'])>=70 and int(t['score'])>=50:d['CAD']=[float(t['identity']),float(t['coverage']),int(t['span']),int(t['score'])]
  yield dict(aa_sha256=z['aa_sha256'],lane=l,**classify(l,v,d))
 if wtfix:assert next(wtfix,None)==None
def work(l):
 y=Path(l)/'features.tsv'
 if y.exists():return
 tab(str(y)+'.part',each(l));os.replace(str(y)+'.part',y)
if __name__=='__main__':
 with multiprocessing.get_context('fork').Pool(4)as pool:pool.map(work,list(template))
 c=db(3)
 dump(c,"select * from read_csv_auto('*/features.tsv',header=true,delim='\t',sample_size=-1,types={'sites':'VARCHAR','best_positive':'VARCHAR','best_competitor':'VARCHAR'})",'features.parquet')
 print(c.execute("select lane,count(*),countif(site_ok),countif(support),countif(site_ok and support) from 'features.parquet' group by all").fetchall())
