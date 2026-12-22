import anno_ko_extra as native,annotate_parse as ag
from post import *
k=sys.argv[1];d=Path('s5/annotation_extra')
native.root=ag.root=d
waitstage('extra_members')
native.main(k,'56')
assert digest(d/k/'models.tsv')==digest(Path('s5/annotation')/k/'models.tsv')
for j in (5,6):ag.parse(k,j)
