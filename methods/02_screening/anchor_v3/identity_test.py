from features import *
import gzip,itertools
from collections import defaultdict
from Bio import SeqIO,AlignIO,Phylo
from io import StringIO
import concurrent.futures as ft
u=B/'identity_review';u.mkdir(exist_ok=True);os.chdir(u)
assert not Path('CHECKED.json').exists()
xmeta={
'HtCA':('__CA_ACCESSION_008__','alpha','10.3390/ijms27167498','published_positive_parent','249 aa full reference; mature assayed species not verified here. 560 WAU/mg'),
'BloCA':('__CA_ACCESSION_009__','beta','10.1002/ardp.70333','published_positive_length_dispute','Table 1 WP sequence 227 aa; article prose 229. Activity 2.43e5/s Table 2 belongs to preparation.'),
'Q8G6M3':('Q8G6M3','beta','10.1002/ardp.70333','alternative_not_truth','Model cited in same paper. Not a separately measured beta.'),
'Q47YG3':('Q47YG3','gamma','PMID26778292','accession_conflict','BRENDA 747258 maps this accession to CpsCA. Check fold, do not transfer assay to a gene.'),
'Q48AV3':('Q48AV3','gamma','PMID26778292','alternative_not_truth','Colwellia 34H, same organism only. No verified sequence-to-assay link.'),
'Q482R8':('Q482R8','gamma','PMID26778292','alternative_not_truth','Colwellia 34H, same organism only. No verified sequence-to-assay link.'),
'Q3IDI4':('Q3IDI4','gamma','PMID26174556','alternative_not_truth','Sequence differs from published PhaCA alignment. No transfer of endpoint.')}
q=dict(fasta(B/'sources/challenge2.faa'));assert set(q)==set(xmeta)
a=[dict(id=k,parent=v[0],family=v[1],study=v[2],endpoint=v[3],scope=v[4],length=len(q[k]),sha=sha(q[k])) for k,v in xmeta.items()]
s=(B/'code/controls.py').read_text()
exec(s[s.index('ref={**dict'):s.index("for k in ['PtLCIB3'")])
for k,h in itertools.product(q,dict(fasta(B/'controls/all.faa'))):
 t=dict(fasta(B/'controls/all.faa'))[h];compare(k,h,t,'v3panel')
for r in a:
 k=r['id'];grp=components[k];why=sorted({j for m in grp for j in reason[m]if not j.startswith('new_')})
 r.update(component=min(grp),exposure='|'.join(why),split='post_lock_identity_challenge_only',training_unknown='CDD; no full independence claim')
tab('identity_inputs.tsv',a)
if edges:tab('exposure_edges.tsv',edges)
assert not any(sha(s)in ref for s in q.values())
fas('new.faa',q)
code=(B/'code/check.py').read_text()
if not Path('FROZEN.json').exists():put('FROZEN.json',dict(utc=now(),checksums={i:hashlib.sha256(Path(i).read_bytes()).hexdigest()for i in ['new.faa','identity_inputs.tsv','../code/check.py','../code/identity_test.py']},source='https://brenda-enzymes.org/literature.php?e=4.2.1.1&r=747258',purpose='parent, alternative accession and study provenance, never added to training, no new independent true negative'))
for i,z in json.load(open('FROZEN.json'))['checksums'].items():assert hashlib.sha256(Path(i).read_bytes()).hexdigest()==z
allseq=q;cands=q;x=a;hits=collections.defaultdict(dict);rps=collections.defaultdict(list)
exec(compile(code[code.index('def run(cmd'):],str(B/'code/check.py'),'exec'))
for n in ['outcomes.tsv','external_placements.tsv','exposure_edges.tsv']:
 if Path(n).exists():(B/'deliverables'/('identity_'+n)).write_bytes(Path(n).read_bytes())

