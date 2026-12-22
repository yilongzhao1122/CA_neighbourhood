from anno_hmm import main as compute
from annotate_parse import parse,root,load,digest
x=root/'KOfam'
b=digest(x/'models.tsv')
assert b==load(x/'t1/DONE.json')['version_sha']
compute('KOfam','234')
assert b==digest(x/'models.tsv')
for t in [2,3,4]:parse('KOfam',t)
