from base import *
src=(J/'code/missing_map.py').read_text().split('# Resolve')[1]
src='# Resolve'+src
src=src.replace("wd/'map_gap'","wd/'projected'").replace("v['decision']=='unplaced'","v['decision']!='unplaced'").replace("print('insufficient',len(todo))", """if lane=='iota':
 todo&={q for q, in e("select distinct qid from 'classify/iota/valid.parquet'join 'classify/iota/domains.parquet'using(qid)where competitive::bool and starts_with(pt,'TY') and lc_recall::bool").fetchall()}
put(tree/'PLAN.json',dict(utc=now(),reason='Many comparable domains had too few residues projected through a de novo hand-built HMM. Use the legacy MAFFT fragment projection for all eligible domains consistently. Preserve both. Opposite strong calls on HMM projection veto. Do not union hits, do not use neighborhood information.'))
print('eligible complete projection check',len(todo))""").replace('project previously insufficient (<40) focus regions','project all remaining relevant regions')
exec(compile(src,'check_projection.py','exec'))

