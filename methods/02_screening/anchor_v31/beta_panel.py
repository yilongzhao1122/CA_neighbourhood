from base import *
from Bio.SeqIO.FastaIO import SimpleFastaParser
from zipfile import ZipFile
import io
from Bio import Phylo
p=R.parent/'CA8_JGI_MAG_v3_20261128/franco_figshare_v1';z=ZipFile(p/'additional_file_4.zip')
t=Phylo.read(io.StringIO(z.read('additional_file_4/beta_ca_-_phylogenetic_tree.nwk').decode()),'newick')

fseq={k:s.replace('-','').upper()for k,s in SimpleFastaParser(io.StringIO(z.read('additional_file_4/beta_ca_-_edited_msa.fasta').decode()))}
names=[k.name for k in t.get_terminals()]
assert len(names)==525 and names[130].startswith('2509836348')and names[270].startswith('AAC00234')and names[405].startswith('Monneg')
v3=dict(fasta(T/'reference_domains.faa'));raw=dict(fasta(V2/'challenge.faa'))
cas=next(r for r in rows(J/'public_refs/cas.tsv')if 'SMAC_03179' in r['Gene Names']);raw['CAS3']=cas['Sequence']
assert len(raw['CAS3'])==174 and ''.join(raw['CAS3'][i-1]for i in (41,93,96))=='CHC'
cmd=['hmmsearch','--cpu','1','--domtblout','/dev/stdout','-o','/dev/null',str(H/'models/pfam_PF00484.hmm'),'-']
p0=subprocess.run(cmd,input=''.join(f'>{k}\n{raw[k]}\n'for k in ['CAS3','CynT','Can']),text=True,capture_output=True,check=True)
slices={k[0]:(int(k[19]),int(k[20]))for l in p0.stdout.splitlines()if not l.startswith('#')and(k:=l.split()) and float(k[13])>=20}
for k,(a,b)in slices.items():v3['CAref_'+k]=raw[k][a-1:b]
assert 'CAref_CAS3'in v3 and 'CAref_CynT'in v3
old={r['id']:r for r in rows(B/'beta/roles.tsv')}
c=db(8);e=c.execute
e(f"""create table av as select q.*,v.member_call from '{A3}/anchors_v3.parquet'q left join '{A3}/beta_members.parquet'v using(query_id) where q.lane='beta' and (q.strict_context or q.extra_support or q.hydrolase_control)""")
aa=dict(fasta(I/'selected.faa'))
doms={};mappings=[]
for q,h,i,j,model,hyd,strict,extra,call in e("select query_id,aa_sha256,env_from,env_to,model,hydrolase_control,strict_context,extra_support,member_call from av order by query_id").fetchall():
 s=aa[h][i-1:j];assert len(s)==j-i+1
 k='Q'+sha(s)[:20];doms[k]=s
 mappings.append(dict(query_id=q,qid=k,aa_sha256=h,aa_from=i,aa_to=j,model=model,hyd=hyd,strict=strict,extension=extra,v3_member=call))
tab(I/'beta_cross.tsv',mappings)
dump(c,f"from {tsv(I/'beta_cross.tsv')}",'inputs/beta_cross.parquet')
assert not e(f"select count(*)from 'inputs/beta_cross.parquet'b join '{A3}/beta_members.parquet'v using(query_id) where substring(qid,2)!=left(v.domain,20)").fetchone()[0]
# S9 circular order cross-checked against the submitted tree, landmarks inside labelled sectors, not assignment of every leaf.
idx={'A':[32,87],'B':[432,455],'C':[175,206],'D1':[283,292],'D2':[316,345],'D3':[371,396],'E':[132,136]}
tab(I/'franco_leaf_index.tsv',({'position_zero':i,'original_label':n,'diversity_index':next((g for g,ids in idx.items()if i in ids),''),'domain_sha':sha(fseq[n])} for i,n in enumerate(names)))
for lane in ['beta_broad','beta_D']:
 wd=J/'classify'/lane;wd.mkdir(exist_ok=True)
 (wd/'probe.domtbl').write_text(p0.stdout)
 regs=[];panel={};known=set(doms.values())
 def add(k,s,r,label,pa,scope,activity):
  if s in known or s in panel.values():
   print('reference excluded exact overlap',k);return
  regs.append(dict(leaf=k,clade=r,record=label,parent=pa,scope=scope,activity=activity,domain_sha=sha(s),length=len(s)))
  panel[k]=s
 for k,s in v3.items():
  if lane=='beta_D'and not(any(x in k for x in ('COS','CS2','Cab','CAS3','KR1','CynT','CAS1','CcaA'))):continue
  alt=k.startswith(('COS','CS2'));pa=old[k]['source']if k in old else k
  add(k,s,'alternative'if alt else 'CA',k,pa,'T/reference_domains, v2 challenge, or F7VU04' ,('reported alternative substrate, hydration not excluded'if alt else 'CA reference, evidence by parent'))
 for g,ix in idx.items():
  if lane=='beta_D' and not g.startswith('D'):continue
  for i in ix:
   k=names[i];s=fseq[k]
   add(f'Fr{g}x{i}',s,'uncertain',k,k,'Franco Fig S9 and additional file 4, interior tree order proxy '+g,'not used as functional label')
 tab(wd/'references.tsv',regs)
 (wd/'panel.faa').write_text(''.join('>'+k+'\n'+s+'\n'for k,s in panel.items()))
 put(wd/'withdraw.json',['CAref_CAS3','CAref_Cab','COS_Thiobacillus_3VQJ','CS2_Acidianus_3TEN'])
 print(lane,len(panel),[r['leaf'] for r in regs])
 if lane=='beta_broad':keys=set(doms)
 else:
  keys={r['qid']for r in mappings if r['hyd']or r['extension']or (r['model']=='PF00484'and r['v3_member'] in ('direct_veto','unresolved_both'))}
 (wd/'regions.faa').write_text(''.join('>'+k+'\n'+doms[k]+'\n'for k in sorted(keys)))
 put(wd/'selection.json',dict(utc=now(),n=len(keys),all_loci=len(mappings),description='broad full or local beta D difficulty challenge. Domain exact match against v3. No forced substrate labels for diversity leaves.'))
 print(wd.name,len(keys),len(mappings))

