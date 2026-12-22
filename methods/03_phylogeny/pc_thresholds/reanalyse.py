"""Read two MMseqs2 representative/member TSVs (FASTA IDs are SHA256). Usage in README."""
from pathlib import Path
import sys,os,subprocess,pandas as pd,numpy as np
from math import comb
from collections import Counter
here=Path(__file__).resolve().parent
v=pd.read_csv(here/'server_input.tsv.gz',sep='\t').drop_duplicates('aa_sha256')
assert len(v)==71237
if len(sys.argv)!=4:sys.exit('python reanalyse.py NEW_OUTPUT_DIR alpha.tsv beta.tsv')
out=Path(sys.argv[1]).resolve();out.mkdir(exist_ok=False,parents=True)
def countpairs(cnt):return sum(comb(x,2) for x in Counter(cnt).values())
def ari(a,b):
    t=countpairs(zip(a,b));m=countpairs(a);n=countpairs(b)
    e=m*n/comb(len(a),2);h=(m+n)/2
    return (t-e)/(h-e) if h!=e else 1.
reports=[];merged=[]
for ca,path in zip(['alpha','beta'],sys.argv[2:]):
    m=pd.read_csv(path,sep='\t',header=None,names=['new_PC','aa_sha256'],dtype=str)
    x=v[v.CA_class==ca]
    assert m.aa_sha256.is_unique and set(m.aa_sha256)==set(x.aa_sha256)
    assert set(m.new_PC)==set(m.loc[m.new_PC==m.aa_sha256,'aa_sha256'])
    merged.append(m)
    r=x.merge(m,on='aa_sha256',validate='1:1')
    reports.append(dict(CA_class=ca,n_full_sequences=len(r),v4_PCs=r.CA_subgroup.nunique(),new_PCs=r.new_PC.nunique(),
    old_split=(r.groupby('CA_subgroup').new_PC.nunique()>1).sum(),new_mixed=(r.groupby('new_PC').CA_subgroup.nunique()>1).sum(),
    ARI=ari(r.CA_subgroup,r.new_PC)))
pd.DataFrame(reports).to_csv(out/'mapping_check.csv',index=False)
f=out/'membership.tsv.gz';pd.concat(merged).to_csv(f,index=False,sep='\t')
env=dict(os.environ,PC_OUT=str(out/'results'),PC_INPUT=str(f),OPENBLAS_NUM_THREADS='1')
subprocess.run([sys.executable,str(here/'analysis.py')],env=env,check=True)
