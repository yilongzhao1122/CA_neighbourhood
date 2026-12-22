from panel import *
assert sha(g['CAD'])==next(i['sequence_sha256']for i in rows(D/'exact_construct_activity.tsv')if i['construct_id']=='CAD_WT_tagged')
def job(u):
 k,s=u
 x=pair(s,g['CAD'])if s.count('H')>=3 else (0,0,0,0)
 return (k,*x[:4])
if not Path('gamma/cad_WT.tsv').exists():
 a={**dict(fasta(V2/'gamma_selected.faa')),**dict(fasta('gamma/more.faa'))}
 with multiprocessing.get_context('fork').Pool(24)as pool,open('gamma/cad.part','w')as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow('id identity coverage span score'.split());w.writerows(pool.imap(job,a.items(),chunksize=500))
 os.replace('gamma/cad.part','gamma/cad_WT.tsv')
fas('gamma/reference_WT.faa',g)
tab('gamma/roles_WT.tsv',[dict(id=k,role=cat['gamma'][k][0],source=cat['gamma'][k][1],hash=sha(s),length=len(s))for k,s in g.items()])
put('gamma/CORRECTION.json',dict(utc=now(),reason='CAD lookup M01 resolves to a derivative. All downstream analyses must use WT override, including when score is absent. No prior classifications used.',previous=sha(wt['M01']),WT=sha(g['CAD']),join='aa_sha256=id',overrides='gamma/cad_WT.tsv'))
