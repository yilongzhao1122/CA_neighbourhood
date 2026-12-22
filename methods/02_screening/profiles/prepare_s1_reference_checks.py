"""Map stated reference residues to HMM states and curate hydrolase controls."""
from pathlib import Path
from Bio import AlignIO, SeqIO
import csv,json,subprocess
O=Path('__CA_WORK__')
D=O/'s1_anchors';H=Path('__CA_ENVIRONMENTS__/annot-test/bin')

def main():
 refs={r.id:str(r.seq) for r in SeqIO.parse(D/'reference_modelling_selected.faa','fasta')}
 models={m['model']:m for m in json.loads((D/'MODEL_PREPARATION.json').read_text())['models']}
 rules={
 'PF00194':('hCA2',[(94,'H'),(96,'H'),(119,'H')],[],['https://www.rcsb.org/structure/2CBA']),
 'PF00484':('CcaA',[(76,'C'),(135,'H'),(138,'C')],[(78,'D'),(80,'R')],['https://digital.library.unt.edu/ark:/67531/metadc840980/m2/1/high_res_d/1023373.pdf','https://pubmed.ncbi.nlm.nih.gov/27729545/']),
 'PF20686':('HnCsoSCA',[(173,'C'),(242,'H'),(253,'C')],[(175,'D'),(177,'R')],['https://www.pnas.org/doi/10.1073/pnas.2523723122']),
 'NF040597':('Cam',[(115,'H'),(151,'H'),(156,'H')],[],['https://rest.uniprot.org/uniprotkb/P40881.json','https://www.ebi.ac.uk/thornton-srv/m-csa/entry/516/'])}
 out={};work=D/'reference_ligands';work.mkdir(exist_ok=True)
 for model,(ident,ligands,dyad,sources) in rules.items():
  seq=refs[ident]
  for pos,aa in ligands+dyad:assert seq[pos-1]==aa,(ident,pos,seq[pos-1],aa)
  fa=work/(model+'_reference.faa');fa.write_text('>'+ident+'\n'+seq+'\n')
  sto=work/(model+'_reference.sto')
  cmd=[str(H/'hmmalign'),'--outformat','Stockholm','-o',str(sto),models[model]['path'],str(fa)]
  subprocess.run(cmd,check=True,stdout=subprocess.DEVNULL)
  aln=AlignIO.read(sto,'stockholm');rf=aln.column_annotations['reference_annotation'];aligned=str(aln[0].seq)
  state=position=0;mapping={}
  for c,flag in zip(aligned,rf):
   if flag not in '.- ':state+=1
   if c not in '.-':
    position+=1
    if flag not in '.- ':mapping[position]=state
  assert position==len(seq)
  def entries(sites):
   result=[]
   for p,a in sites:
    assert p in mapping,('reference_ligand_not_in_match_state',model,p)
    result.append({'reference_position':p,'expected_AA':a,'HMM_match_state':mapping[p]})
   return result
  out[model]={'reference_id':ident,'reference_length':len(seq),'ligands':entries(ligands),'Asp_Arg_dyad':entries(dyad),'sources':sources,
    'numbering':'1-based exact provided full reference; Cam mature positions81/117/122 correspond to115/151/156 here',
    'method':'hmmalign Stockholm RF match-state mapping, reference AA identity asserted',
    'CsoSCA_spacing_note':'C173/H242/C253 supported; do not force conventional beta HxxC spacing' if model=='PF20686' else None,
    'command':cmd}
 (D/'REFERENCE_LIGAND_MAP.json').write_text(json.dumps(out,indent=2)+'\n')
 # Source records were downloaded directly into the new server directory.
 neg=D/'reference_hydrolases';controls={};rows=[]
 for pdb,ident,kind,doi in [('3TEN','CS2_Acidianus_3TEN','CS2','10.1038/nature10464'),('3VQJ','COS_Thiobacillus_3VQJ','COS','10.1021/ja307735e')]:
  j=json.loads((neg/(pdb+'_entity1.json')).read_text());seq=j['entity_poly']['pdbx_seq_one_letter_code_can'].replace('\n','')
  assert not j['rcsb_polymer_entity'].get('pdbx_mutation') or j['rcsb_polymer_entity']['pdbx_mutation'] in ['?','No','NO']
  controls[ident]=seq;rows.append({'id':ident,'function':kind,'source_record':str(neg/(pdb+'_entity1.json')),'accession':pdb+':1','length':len(seq),'experimental_source':'https://doi.org/'+doi,'sequence_type':'deposited unmutated polymer entity'})
 for acc,kind,doi in [('KC902814','CS2','10.1128/JB.00627-13'),('KC902815','CS2','10.1128/JB.00627-13'),('LC499780','COS','10.1264/jsme2.ME20058'),('LC847126','COS','10.1002/1873-3468.15098')]:
  record=SeqIO.read(neg/(acc+'.gb'),'genbank');features=[f for f in record.features if f.type=='CDS' and 'translation' in f.qualifiers];assert len(features)==1
  f=features[0];seq=f.qualifiers['translation'][0];pid=f.qualifiers['protein_id'][0];ident=kind+'_'+acc
  controls[ident]=seq;rows.append({'id':ident,'function':kind,'source_record':str(neg/(acc+'.gb')),'accession':pid,'length':len(seq),'experimental_source':'https://doi.org/'+doi,'sequence_type':'annotated translated CDS from stated experimental accession'})
 (neg/'experimental_hydrolases.faa').write_text(''.join('>'+k+'\n'+v+'\n' for k,v in controls.items()))
 (neg/'HYDROLASE_REFERENCES.json').write_text(json.dumps({'references':rows,'n_CS2':3,'n_COS':3,'scope':'environmental sulfur-metabolism experimental references, not CA-negative assay constructs inferred from homology'},indent=2)+'\n')
 # Expose the curated reference ligand check in an easily readable small table.
 with (D/'reference_ligand_positions.tsv').open('w') as f:
  w=csv.writer(f,delimiter='\t');w.writerow(['model','reference','role','reference_position','expected_AA','HMM_match_state'])
  for m,x in out.items():
   for role in ['ligands','Asp_Arg_dyad']:
    for a in x[role]:w.writerow([m,x['reference_id'],role,a['reference_position'],a['expected_AA'],a['HMM_match_state']])
 print(json.dumps({'ligand_reference_models':list(out),'experimental_CS2_references':3,'experimental_COS_references':3}),flush=True)

if __name__=='__main__':main()
