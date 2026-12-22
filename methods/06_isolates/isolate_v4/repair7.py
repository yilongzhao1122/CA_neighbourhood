from core import *
import fit_homology as f
g='G007'
assert 'G007' in load('align/lane0.json')['errors']
def modest(threads,gb):return db(min(threads,4),min(22,gb))
f.db=modest
p=Path('align/G007/unique.parquet.writing')
if p.exists():p.rename(p.with_name('unique.parquet.interrupted_'+str(int(time.time()))))
f.process(g,32,load('align/plan.json')[g])
