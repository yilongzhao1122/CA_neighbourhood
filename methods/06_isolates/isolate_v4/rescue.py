from parse_fix import *
def repair(n):
 d=Path('genomes',n)
 if (d/'DONE.json').exists():return
 if not (d/'PARTIAL.json').exists():return
 f=load(d/'failures.json')
 if not f['failures']or not all(x['error']=="'length'"for x in f['failures']):print(n,'other',f['unchecked'][:3]);return
 for fn in ['failures.json','PARTIAL.json','checksums.tsv','coverage.tsv','replicons.tsv']:
  if not (d/(fn+'.attempt1')).exists():shutil.copyfile(d/fn,d/(fn+'.attempt1'))
 batch(n)
if __name__=='__main__':
 names=[p.parent.name for p in Path('genomes').glob('*/PARTIAL.json')if not p.with_name('DONE.json').exists()]
 with ft.ProcessPoolExecutor(4)as ex:list(ex.map(repair,names))
