from pathlib import Path
from Bio.SeqIO.FastaIO import SimpleFastaParser
import sys,os,io,json,csv,hashlib
from pyhmmer import easel,plan7,hmmer
p=Path(sys.argv[1]);g=Path(sys.argv[2]);sys.path.insert(0,str(g/'runner'));import search_backend as sb
def read(f):return list(csv.DictReader(open(f),delimiter='\t'))
r=read(p.with_suffix('.in'));profiles=[]
for f in read(p.parent/'models.tsv'):
 with plan7.HMMFile(f['path'])as hf:profiles.append(next(hf))
sb.PROFILES['supp']=profiles;sb.DESCRIPTIONS['supp']={sb.native_text(h.name):sb.native_text(h.description)for h in profiles}
buf=io.BytesIO();total=0
for x in r:
 n=0
 with open(x['cache_path'])as fi:
  for n,(h,s)in enumerate(SimpleFastaParser(fi),1):
   s=s.upper().removesuffix('*')
   buf.write(('>'+x['mag_key']+'_'+str(n).zfill(6)+'\n'+s+'\n').encode())
 assert n==int(x['cds']),(n,x)
 total+=n
buf.seek(0);os.environ['CA_HMMSEARCH_THREADS']='2'
with easel.SequenceFile(buf,format='fasta',digital=True,alphabet=sb.ALPHABET)as fh:seqs=fh.read_block()
assert len(seqs)==total
sb.search('supp',seqs,1000,p.with_suffix('.dom'))
rows=[]
for l in open(p.with_suffix('.dom')):
 if l.startswith('#')or not l.strip():continue
 a=l.split();rows.append(a[:22])
keep={a[3]for a in rows}
with p.with_suffix('.tsv').open('w')as f:
 f.write('model\tmodel_accession\tmodel_length\tquery_id\tquery_accession\tquery_length\tfull_e\tfull_bit\tfull_bias\tdomain_index\tdomain_count\tc_e\ti_e\tdomain_bit\tdomain_bias\thmm_from\thmm_to\tali_from\tali_to\tenv_from\tenv_to\taccuracy\n')
 for row in rows:f.write('\t'.join(row)+'\n')
with p.with_suffix('.faa').open('w')as out:
 for i in seqs:
  key=sb.native_text(i.name)
  if key in keep:out.write('>'+key+'\n'+i.textize().sequence+'\n');keep.remove(key)
 assert not keep
p.with_suffix('.tmp').write_text(json.dumps(dict(proteins=total,domains=len(rows),batches=1)));p.with_suffix('.tmp').replace(p.with_suffix('.json'))
