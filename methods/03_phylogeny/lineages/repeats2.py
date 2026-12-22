"""Check repeat coordinates against SHA-256-matched protein translations and a pruned backbone.
Run with --fetch to re-translate the public SPIRE assemblies. Add --epa to re-run EPA-ng.
"""
from core import *
import hashlib,io,re,sys,subprocess,tempfile,gzip,json
from Bio import SeqIO,Phylo
from Bio.Align import PairwiseAligner,substitution_matrices
from pyhmmer import plan7,hmmer,easel
D=root/'inputs'
def fa(file):
 return {x.id:str(x.seq) for x in SeqIO.parse(file,'fasta')}
def h(s):return hashlib.sha256(s.encode()).hexdigest()
def write(p,seq):p.write_text(''.join('>'+k+'\n'+v+'\n' for k,v in seq.items()))
g=rd('S19_outside').query('not has_another_matching_copy')
u=g.merge(rd('S6_loci')[['query_id','contig','cds_from','cds_to','strand','mag_key']],on='query_id').merge(rd('genomes')[['mag_key','genome_id']],on='mag_key')
assert len(u)==4 and u.full_sha.nunique()==2
seq=fa(D/'SPIRE_two_translations.faa')
full={h(s):s for s in seq.values()}
assert set(full)==set(u.full_sha)
source={}
for row in u[u.genome_id.str.startswith('spire_speci_v4')].itertuples():
 key=row.genome_id.split('__')[1];url='https://spire.embl.de/download_file/'+key
 assert seq[key]==full[row.full_sha]
 if '--fetch' in sys.argv:
  import requests
  resp=requests.get(url,timeout=65);resp.raise_for_status()
  contigs=fa(io.StringIO(gzip.decompress(resp.content).decode()))
  from Bio.Seq import Seq
  cds=Seq(contigs[row.contig][row.cds_from-1:row.cds_to])
  if row.strand=='-':cds=cds.reverse_complement()
  assert len(cds)==2016
  protein=str(cds.translate(table=11,cds=True))
  assert protein==seq[key] and h(protein)==row.full_sha
 source[row.full_sha]=[key,url,row.query_id]
keys=['SPIRE_id','source_URL','retrieved_query_id']
meta=pd.DataFrame([dict(zip(keys,source[k]))|dict(full_sha=k)for k in full])
save(u[['query_id','mag_key','genome_id','contig','cds_from','cds_to','strand','full_sha','domain_sha','kind','mapped_residues']].merge(meta,on='full_sha'),'S19_SPIRE.tsv')
a=PairwiseAligner(mode='local',substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-11,extend_gap_score=-1)
p=root/'protein'/'alignments'
ref=fa(p/'gamma_references.faa')['R_UNP_P40881'];assert len(ref)==213
lig=[81,117,122]
assert ''.join(ref[i-1]for i in lig)=='HHH'
regions={};reports=[]
for key,protein in seq.items():
 assert len(protein)==671
 old=protein[481:664]
 assert (u.loc[u.full_sha==h(protein),'domain_sha']==h(old)).all()
 # Use precisely the interval on Cam covered by the archived 183-aa fragment.
 aln=a.align(old,ref)[0]
 a0,b0=aln.aligned[1][0][0],aln.aligned[1][-1][1]
 assert (a0,b0)==(25,209)
 target=ref[a0:b0]
 todo=[(1,len(protein))];found=[]
 while todo:
  left,right=todo.pop()
  if right-left+1<100:continue
  m=a.align(protein[left-1:right],target)[0]
  if m.aligned[1][0,0]!=0 or m.aligned[1][-1,1]!=len(target):continue
  lo,hi=int(left+m.aligned[0][0,0]),int(left+m.aligned[0][-1,1]-1)
  found.append((lo,hi))
  todo.extend([(left,lo-1),(hi+1,right)])
 assert sorted(found)==[(68,250),(275,457),(482,664)]
 for i,(l,r)in enumerate(sorted(found),1):
  s=protein[l-1:r];tag=key+'_part'+str(i);regions[tag]=s
  m=a.align(s,ref)[0];cols=[m.inverse_indices[1][k-1] for k in lig];indices=[m.indices[0,j] for j in cols]
  assert min(indices+cols)>=0
  triad=''.join(s[j]for j in indices)
  assert triad=='HHH'
  reports.append([tag,key,i,l,r,','.join(str(j+l)for j in indices),triad,m.counts().identities,m.length,m.counts().identities/m.length*100,m.score,h(s),h(protein)])
z=pd.DataFrame(reports,columns='query source unit start end positions residues identical aligned identity_pct BLOSUM62_score domain_sha full_sha'.split())
save(z,'S19_repeats.tsv')
print(z.iloc[:,:10].to_string(index=False))
assert z.domain_sha.nunique()==6
# Remove the original fragment before placing any of the six queries.
leaf=u.loc[u.kind=='backbone','leaf'].unique();assert len(leaf)==1
tree=Phylo.read(root/'protein/trees/gamma_core50.nwk','newick')
tree.prune(leaf[0])
for nd in tree.get_nonterminals():nd.name=None;nd.confidence=None
back=fa(p/'gamma_core50.afa');back.pop(leaf[0]);assert set(back)=={t.name for t in tree.get_terminals()}
assert len(back)==118
abc=easel.Alphabet.amino()
msa=easel.TextMSA(name=b'gamma',sequences=[easel.TextSequence(name=k.encode(),sequence=v)for k,v in back.items()])
msa.reference='x'*len(next(iter(back.values())))
hmm,_,_=plan7.Builder(abc,architecture='hand',seed=42).build_msa(msa.digitize(abc),plan7.Background(abc))
query=[easel.TextSequence(name=k.encode(),sequence=v).digitize(abc) for k,v in regions.items()]
aligned=hmmer.hmmalign(hmm,query,all_consensus_cols=True)
keep=[i for i,k in enumerate(aligned.reference) if k not in ' .-']
assert len(keep)==165
query_aln={s.name:''.join(seq[i].upper().replace('.','-') for i in keep) for s,seq in zip(aligned.sequences,aligned.alignment)}
assert set(query_aln)==set(regions)
assert min(len(s.replace('-',''))for s in query_aln.values())>130
raw=json.loads((D/'gamma_model.json').read_text())['epa_model']
v=raw.split('{')[1].rstrip('}').split(',')
model='LG+R6{'+'/'.join(v[1::2])+'}{'+'/'.join(v[::2])+'}'
if '--epa' in sys.argv:
 with tempfile.TemporaryDirectory() as tmp:
  td=Path(tmp)
  write(td/'ref.afa',back);write(td/'query.afa',query_aln)
  Phylo.write(tree,td/'pruned.nwk','newick',format_branch_length='%1.12f')
  subprocess.run(['epa-ng','--ref-msa','ref.afa','--tree','pruned.nwk','--query','query.afa','--model',model,'--threads','2','--outdir','.','--no-heur','--no-pre-mask','--filter-min-lwr','0','--filter-max','500','--precision','12'],cwd=tmp,check=True)
  res=json.loads((td/'epa_result.jplace').read_text())
  res['metadata']={'model':model,'query_sha':h((td/'query.afa').read_text()),'ref_sha':h((td/'ref.afa').read_text()),'program':'EPA-ng v0.3.8'}
  (D/'repeat_test.jplace').write_text(json.dumps(res))
res=json.loads((D/'repeat_test.jplace').read_text())
for seq,key in [(query_aln,'query_sha'),(back,'ref_sha')]:
 assert h(''.join('>'+k+'\n'+v+'\n'for k,v in seq.items()))==res['metadata'][key]
t=Phylo.read(io.StringIO(re.sub(r'\{(\d+)\}',r'[E\1]',res['tree'])),'newick')
sets={int(i.comment[1:]):{v.name for v in i.get_terminals()} for i in t.find_clades() if i.comment}
assert len(sets)==233
groups={r.column:set(r.tips.split(',')) for r in rd('S7_groups').query("tree=='gamma'").itertuples()}
def inside(edge,members):
 return (sets[edge]<members)or((set(back)-sets[edge])<members)
d=[]
for pl in res['placements']:
 wt={int(x[res['fields'].index('edge_num')]):x[res['fields'].index('like_weight_ratio')] for x in pl['p']}
 assert abs(sum(wt.values())-1)<1e-6 and len(wt)==233
 best=max(wt,key=wt.get);side=sets[best]
 if len(side)>len(back)/2:side=set(back)-side
 mass={n:sum(w for k,w in wt.items()if inside(k,m))for n,m in groups.items()}
 for name in pl['n']:
  d.append([name,query_aln[name].count('-'),best,wt[best],','.join(sorted(side)),mass[65],mass[68],max(mass.values()),next((k for k,v in mass.items() if v>=.7),None)])
d=pd.DataFrame(d,columns='query gaps edge best_lwr smaller_side Cam_mass CamH_mass max_inside group_at_70'.split())
assert set(d['query'])==set(regions)
d=d.sort_values('query').reset_index(drop=True)
save(d,'S19_pruned.tsv')
print(d.drop(columns='smaller_side').to_string(index=False))
