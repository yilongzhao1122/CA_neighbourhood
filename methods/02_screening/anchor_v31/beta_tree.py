from base import *
s=(J/'code/place.py').read_text()
s=s.replace('min(8,nc//3)','min(36,nc//2-2)')
i=s.index(" native(['hmmalign'");j=s.index("def setting(job)",i)
s=s[:i]+""" native([mafft,'--addfragments',p/'query.fa','--keeplength','--thread','1',d/'ref.afa'],p,'add',p/'out.afa')
 ss=fasta_dict(p/'out.afa')
 for k,v in fasta(d/'ref.afa'):assert ss.pop(k)==v
 assert set(ss)==set(queries)
 return ss
"""+s[j:]
s=s.replace('min(nc-2,16)','min(nc//2,32)').replace('hmmalign frozen RF','MAFFT fragments keeplength').replace('all domains with >=70 paired >=50 score; focus withdrawals only','all beta regions length>=70, local beta D legacy veto/alternate/extension/unresolved. Withdrawals focus putative conflicts in either functional direction plus previous vetoes').replace("main=place('core',keep,aa.keys(),True);checks={}", """main=place('core',keep,aa.keys(),True)
veto={q for q, in e("select distinct qid from 'inputs/beta_cross.parquet' where v3_member='direct_veto' and strict::bool").fetchall()}
hyd={q for q, in e("select distinct qid from 'inputs/beta_cross.parquet' where hyd::bool").fetchall()}
focus={k for k,v in main.items()if (v=='alternative'and k not in hyd) or (v=='CA' and k in hyd) or k in veto}
put(tree/'challenge.json',dict(n=len(focus),directions='CA core vs hydrolase, hydrolase vs CA and original 23',veto=len(veto)))
checks={}""")
exec(compile(s,'beta_placement','exec'))

