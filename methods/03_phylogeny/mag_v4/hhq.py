from common import *
from Bio import Align,AlignIO
from Bio.Align import substitution_matrices
from Bio.SeqIO.FastaIO import SimpleFastaParser
def fasta(p,keep=None):
 with open(p) as f:return {i.split()[0]:s.upper().rstrip('*') for i,s in SimpleFastaParser(f) if not keep or i.split()[0] in keep}
aa=O/'s1_anchors/coverage_pass_AA.faa';pf=O/'s1_anchors/models/PF00194.hmm';ref=V.parent/'public_evidence_20261214/reference_tests.faa'
assert 'PF00194.28' in pf.read_text()[:200]
R0=fasta(ref);pos={'PDB_3B1B':(163,165,182),'PDB_4X5S':(96,98,115),'PDB_4G7A':(112,114,131),'PDB_4XIX':(89,91,108)}
a=Align.PairwiseAligner(mode='local');a.substitution_matrix=substitution_matrices.load('BLOSUM62');a.open_gap_score=-11;a.extend_gap_score=-1
def norm(s):return re.sub('[^ACDEFGHIKLMNPQRSTVWYX]','X',s)
c=db(2)
rows=dicts(c.execute(f"select * from '{V}/results/eta_sites.parquet' where prior_call='alpha_like_HHQ_not_eta' order by query_id"))
assert len(rows)==109
keys={r['aa_sha256'] for r in rows};S=fasta(aa,keys)
loc={}
for f in sorted((V/'inputs/hhq').glob('p*.sto')):
 # Original Stockholm match columns, not a new realignment
 aln=AlignIO.read(f,'stockholm');cols=[i for i,x in enumerate(aln.column_annotations['reference_annotation']) if x not in '.- ']
 assert len(cols)==255
 for seq in aln:
  if seq.id in keys:loc[seq.id]=(str(seq.seq),[cols[i-1] for i in [86,88,111]],f.name,digest(f))
assert keys==set(loc)==set(S)
proof=[];tout=[]
for r in rows:
 k=r['aa_sha256'];s=S[k];assert H(s)==k
 start=int(r['env_from'])-1;seg=s[start:int(r['env_to'])];al,col,fn,fd=loc[k]
 assert ''.join(x for x in al if x.isalpha()).upper()==seg
 coords=tuple(start+sum(x.isalpha() for x in al[:i+1]) for i in col)
 letters=''.join(s[i-1] for i in coords)
 assert ','.join(map(str,coords))==r['model_coords'] and letters==r['model_letters']=='HHQ'
 td=json.loads(next(csv.reader([r['templates']],delimiter='\t'))[0])
 if isinstance(td,str):td=json.loads(td)
 vote=collections.Counter()
 for name,p in pos.items():
  refseq=R0[name];assert ''.join(refseq[ix-1] for ix in p)=='HHH'
  aln=a.align(norm(refseq),norm(seg))[0]
  mapper={int(u)+1:int(v)+1+start for u,v in zip(*aln.indices) if u>=0 and v>=0}
  pp=tuple(mapper.get(t,0) for t in p);lt=''.join(s[i-1] if i else '-' for i in pp)
  assert [list(pp),lt,int(aln.score),len(mapper)]==td[name],(name,k,pp,td[name])
  if len(mapper)>=100 and aln.score>=60 and all(pp):vote[(pp,lt)]+=1
  tout.append(dict(query_id=r['query_id'],template=name,template_sha256=H(refseq),reference_positions=p,mapped=pp,letters=lt,score=aln.score,paired=len(mapper),agrees=pp==coords))
 nv=vote[(coords,letters)];passed=nv>=2 and sum(v>=2 for v in vote.values())==1 and r['partial']=='00' and min(r['sequence_score'],r['domain_score'])>=27 and r['HMM_coverage']>=.6
 assert nv==r['matching_votes'] and passed==r['HHQ_eligible']
 proof.append(dict(query_id=r['query_id'],aa_sha256=k,stockholm=fn,sto_sha=fd,columns_1based=tuple(i+1 for i in col),coords=coords,motif_status=letters,matching_votes=nv,included=passed,lineage_support=r['stable'],activity_evidence='unknown',calibrated_profile=r['dedicated_calibrated']))
assert [r['query_id'] for r in proof if not r['included']]==['__CA_LOCUS_006__']
write('s1/HHQ_audit.tsv',proof);write('s1/HHQ_templates.tsv',tout)
put('state/HHQ_QA.json',dict(utc=now(),n=len(proof),aa=len(keys),accepted=sum(r['included'] for r in proof),disputed=[r for r in proof if not r['included']],lineage=collections.Counter(r['lineage_support'] for r in proof if r['included']),inputs={str(p):digest(p) for p in (aa,pf,ref,V/'results/eta_sites.parquet')}))
print(load('state/HHQ_QA.json'))
