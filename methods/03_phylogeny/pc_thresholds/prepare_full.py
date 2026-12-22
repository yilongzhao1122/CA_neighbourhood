"""Verify the full-length amino-acid strings against the v4 locus ledger, then export one of each."""
from pathlib import Path
import os,sys,hashlib,gzip,itertools
import pandas as pd
os.chdir(Path(__file__).resolve().parent)
v=pd.read_csv('server_input.tsv.gz',sep='\t')
def fasta(fh):
    hdr=None;buf=[]
    for line in fh:
        if line.startswith('>'):
            if hdr is not None:yield hdr,''.join(buf).upper().rstrip('*')
            hdr=line[1:].strip().split()[0];buf=[]
        elif line.strip():buf.append(''.join(line.split()))
    if hdr is not None:yield hdr,''.join(buf).upper().rstrip('*')
if len(sys.argv)<3:sys.exit('python prepare_full.py NEW_OUTPUT_DIR /absolute/path/to/s4/all_full.faa [more fasta files]') 
out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=False)
assert len(v)==96873 and v.query_id.is_unique and v.aa_sha256.nunique()==71237
assert v.groupby('aa_sha256').aa_len.nunique().max()==1
lengths=v.drop_duplicates('aa_sha256').set_index('aa_sha256').aa_len.to_dict()
seqs={}
for f in sys.argv[2:]:
    with (gzip.open if f.endswith('.gz') else open)(f,'rt') as fh:
        for k,s in fasta(fh):
            h=hashlib.sha256(s.encode('ascii')).hexdigest()
            if h in lengths:
                assert len(s)==lengths[h],h
                if h in seqs:assert seqs[h]==s
                seqs[h]=s
    print(f,len(seqs),'matched hashes')
missing=v[~v.aa_sha256.isin(seqs)]
if len(missing):
    missing.to_csv(out/'missing.tsv.gz',sep='\t',index=False)
    sys.exit('Incomplete full-length sequences. See missing.tsv.gz. Do not cluster partial input.')
for lab,g in v.groupby('CA_class'):
    ids=sorted(g.aa_sha256.unique())
    assert len(ids)=={'alpha':11619,'beta':59618}[lab]
    with open(out/(lab+'.faa'),'w') as file:
        for k in ids:file.write('>'+k+'\n'+seqs[k]+'\n')
    print(lab,len(ids),'verified')
