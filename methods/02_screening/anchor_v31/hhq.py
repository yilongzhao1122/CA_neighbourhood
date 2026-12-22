from base import *
from Bio import Align,AlignIO
from Bio.Align import substitution_matrices
import multiprocessing as mp,fcntl
t=I/'hhq';t.mkdir(exist_ok=True)
lk=open(t/'lock','a');fcntl.flock(lk,fcntl.LOCK_EX|fcntl.LOCK_NB)
assert not(t/'DONE.json').exists()
ag=Align.PairwiseAligner();ag.mode='local';ag.substitution_matrix=substitution_matrices.load('BLOSUM62');ag.open_gap_score=-11;ag.extend_gap_score=-1
def clean(s):return re.sub('[^ACDEFGHIKLMNPQRSTVWYX]','X',s)
refs=dict(fasta(P/'reference_tests.faa'));pos={'PDB_3B1B':(163,165,182),'PDB_4X5S':(96,98,115),'PDB_4G7A':(112,114,131),'PDB_4XIX':(89,91,108)}
for k,v in pos.items():assert ''.join(refs[k][j-1]for j in v)=='HHH'
def mapping(s,ref,idx,off):
 try:a=ag.align(clean(ref),clean(s))[0]
 except IndexError:return [],'',0,0
 z,q=a.aligned;pair={};span=0
 for (i,j),(l,h)in zip(z,q):
  span+=int(j-i)
  for b in idx:
   if i<b<=j:pair[b]=int(l+b-i)
 return ([pair[b]+off if b in pair else 0 for b in idx],''.join(s[pair[b]-1]if b in pair else '-'for b in idx),int(a.score),span)
def part(i):
 p=t/f'p{i:03d}';rst=p.with_suffix('.tsv')
 if rst.exists():return i
 slice0=items[250*i:250*(i+1)];seqs={k:seq[k][lo-1:hi] for k,lo,hi,obs in slice0}
 fa=p.with_suffix('.faa');fa.write_text(''.join('>'+k+'\n'+s+'\n'for k,s in seqs.items()))
 sto=p.with_suffix('.sto')
 if not sto.exists():
  with p.with_suffix('.log').open('w')as f:subprocess.run(['__CA_ENVIRONMENTS__/annot-test/bin/hmmalign','--outformat','Stockholm','-o',str(sto),str(S/'models/PF00194.hmm'),str(fa)],check=True,stdout=f,stderr=f)
 aln=AlignIO.read(sto,'stockholm');col=[j for j,r in enumerate(aln.column_annotations['reference_annotation'])if r not in '.- ']
 mapped={r.id:str(r.seq)for r in aln};out=[]
 for k,lo,hi,obs in slice0:
  s=seqs[k];m=mapped[k];indices=[col[v-1]for v in [86,88,111]]
  letters=''.join(m[j].upper().replace('.','-')for j in indices)
  coords=[lo-1+sum(u.isalpha() for u in m[:j+1]) if m[j].isalpha()else 0 for j in indices]
  assert all(not i or seq[k][i-1]==a for i,a in zip(coords,letters))
  votes=collections.Counter();detail={}
  for key,v in pos.items():
   pts,tri,score,span=mapping(s,refs[key],v,lo-1);detail[key]=[pts,tri,score,span]
   if pts and all(pts)and score>=60 and span>=100:votes[(tuple(pts),tri)]+=1
  mp0=votes[(tuple(coords),letters)];conflict=sum(v>=2 for v in votes.values())>1
  corrected=letters!='HHQ'and any(n==4 and a=='HHQ'for (p1,a),n in votes.items())
  ok=letters=='HHQ' and mp0>=2 and not conflict
  out.append(dict(aa_sha256=k,env_from=lo,env_to=hi,S1_obs=obs,model_letters=letters,model_coords=','.join(map(str,coords)),matching_votes=mp0,distinct_sites=len(votes),position_conflict=conflict,HHQ_eligible=ok,corrected_HHQ=corrected,templates=json.dumps(detail,separators=(',',':'))))
 tab(p.with_suffix('.tmp'),out);p.with_suffix('.tmp').replace(rst);return i
c=db(4);e=c.execute
items=e(f"select distinct aa_sha256,env_from::int,env_to::int,ligand_observed from '{S}/s1_anchor_layers.parquet'where model='PF00194' and partial='00'order by 1").fetchall()
seq=dict(fasta(S/'coverage_pass_AA.faa'));assert len(items)==13111 and all(sha(seq[k])==k for k,*_ in items)
with mp.get_context('fork').Pool(12) as pool:list(pool.imap_unordered(part,range((len(items)+249)//250)))
e(f"""create table calls as select s.shard,s.query_id,s.mag_key,s.contig,s.cds_from,s.cds_to,s.strand,s.aa_sha256,s.partial,s.sequence_score,s.domain_score,s.HMM_coverage, h.*exclude(aa_sha256),a.prior_call,a.r70,a.r90,a.full_window,a.strict_deconflicted,b.exclude_background,
 case when h.HHQ_eligible then 'HHQ_verified'when h.corrected_HHQ then 'corrected_HHQ'when a.prior_call='alpha_like_HHQ_not_eta'then 'position_review'else 'other' end review
 from '{S}/s1_anchor_layers.parquet' s join read_csv_auto('{t}/p*.tsv',delim='\t',header=true,quote='',all_varchar=false) h using(aa_sha256)
 left join '{A3}/site_comparison_all.parquet'a using(shard,query_id,aa_sha256,mag_key)left join '{A3}/anchors_v3.parquet'b using(shard,query_id,aa_sha256,mag_key)
 where s.model='PF00194' and s.partial='00'""")
res=e("""select count(*),countif(prior_call='alpha_like_HHQ_not_eta'),countif(model_letters<>S1_obs),countif(HHQ_eligible),countif(corrected_HHQ),countif(sequence_score<27 or domain_score<27 or HMM_coverage<.60)from calls""").fetchone();print(res)
assert res[:2]==(17207,109)and res[-1]==0
dump(c,"select * from calls",str(t/'mapped.parquet'))
dump(c,"select * from calls where review<>'other' or model_letters='HHQ' order by shard,query_id",str(t/'HHQ.tsv'))
dump(c,"select review,prior_call,count(*)loci,count(distinct aa_sha256)aa,count(distinct mag_key)mags,countif(r70 and full_window)full70,countif(r90 and full_window)full90,countif(exclude_background)excluded from calls where review<>'other' or model_letters='HHQ'group by all",str(t/'summary.tsv'))
put(t/'DONE.json',dict(utc=now(),n=res[0],historical_HHQ=res[1],letter_mismatch=res[2],HHQ=res[3],corrected=res[4],invalid_GA=res[5],scope='position evidence only; keep family branch, source and competing labels separate'))
print((t/'summary.tsv').read_text())
