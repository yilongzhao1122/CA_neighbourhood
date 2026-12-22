from features import *
d=Path('deliverables')
assert not (d/'dependence_DONE.json').exists()
src=list(rows(d/'source_blocked.tsv'))
c=db(4);e=c.execute
e("create view a as select * from 'deliverables/anchors_v3.parquet' where partial='00'and lane in ('gamma','beta')")
for l in ('gamma','beta'):
 y=d/('dependence_'+l+'.tsv')
 if y.exists():continue
 j={i['id']:i['held_block']for i in src if i['lane']==l}
 x={k:(cr,tag)for k,cr,tag in e(f"select aa_sha256,max(extra_competing),bool_or(strict_context) from a where lane='{l}' and (strict_context or (site_ok and result='no_positive_margin')) group by 1").fetchall()}
 def extract():
  h=iter(rows('gamma/cad_WT.tsv'))if l=='gamma'else None
  for v in rows(l+'/comparisons.tsv'):
   k=v['aa_sha256'];r=next(h) if h else None
   if h:assert k==r['id']
   if k not in x:continue
   comp_more,strict=x.pop(k)
   panel=json.loads(v['panel'])
   if h:
    panel.pop('CAD',None)
    if int(r['span'])>=70 and int(r['score'])>=50:panel['CAD']=[float(r['identity']),float(r['coverage']),int(r['span']),int(r['score'])]
   pos=[];compet=[];filtered=[];support=[]
   for name,(pid,cov,span,score) in panel.items():
    role,source=cat[l][name]
    if role=='pos':
     pos.append((score,name,pid,cov))
     if pid>=(.4 if h else .35)and cov>=(.8 if h else .7):filtered.append((score,name,pid,cov))
    if role in ['rival','other','nd']:compet.append((score,name))
   bs=max([p[0] for p in compet]+[comp_more])
   support=sorted(t[1]for t in filtered if 10*t[0]>=11*bs)
   blocks=sorted(set(j[a]for a in support))
   if strict:assert blocks,k
   contrast='supported' if support else 'loses_competition' if filtered else 'no_local_positive'if not pos else 'below_identity_and_or_coverage'
   yield dict(aa_sha256=k,lane=l,comparison=contrast,filtered_n=len(filtered),support_n=len(support),block_n=len(blocks),supporting_parents='|'.join(support),supporting_blocks='|'.join(blocks),single_block=blocks[0]if len(blocks)==1 else '',max_identity=max([p[2]for p in pos],default=0),max_covered_identity=max([p[2]for p in pos if p[3]>=(.8 if h else .7)],default=0),non_scaffold_untrained=sum(i not in ['BP-1','UNP_P40881','CamH']for i in support)if h else None)
 tab(str(y)+'.part',extract());assert not x
 os.replace(str(y)+'.part',y)
e("create view dd as select * from read_csv_auto(['deliverables/dependence_beta.tsv','deliverables/dependence_gamma.tsv'],delim='\t',header=true,union_by_name=true,sample_size=-1)")
e("""create temp table info as select * from a join dd using(aa_sha256,lane)""")
assert e("select count(*)from info where strict_context").fetchone()[0]==81603+3436
if not (d/"reference_dependency.tsv").exists():dump(c,"select lane,result,block_n,single_block,count(*)loci,count(distinct aa_sha256)aa,countif(r70 and full_window)w70,countif(r90 and full_window)w90 from info where strict_context group by all order by 1,2,3,4",'deliverables/reference_dependency.tsv')
if not (d/"margin_loss.tsv").exists():dump(c,"""select lane,comparison,extra_support,count(*)loci,count(distinct aa_sha256)aa,countif(r70 and full_window)w70,countif(r90 and full_window)w90 from info where result='no_positive_margin' and site_ok group by all order by 1,2,3""",'deliverables/margin_loss.tsv')
if not (d/"dependence_summary.tsv").exists():dump(c,"""select lane,count(*)loci,countif(block_n=1)single_block,countif(block_n>1)multiple_block,countif(support_n=1)single_parent,countif(non_scaffold_untrained>0)beyond_cam_or_bp,countif(block_n>1 and r70 and full_window)multi_w70 from info where strict_context group by all order by 1""",'deliverables/dependence_summary.tsv')
dump(c,"select * from dd",'deliverables/reference_dependence.parquet')
print((d/'dependence_summary.tsv').read_text());print((d/'margin_loss.tsv').read_text())
put(d/'dependence_DONE.json',dict(utc=now(),definition='The existing comparison filtered at the locked thresholds after the YrdA competitor check. A block counts if removing all other positive blocks still leaves competition support. Structural guides held fixed. Not a specificity estimate or threshold adjustment. The special gamma column excludes Cam/CamH and BP-1 only, not all possible historical exposure.'))

