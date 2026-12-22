"""Prepare specified and approved profiles; no reference-label projection or MKL."""
from pathlib import Path
import csv,json,shutil,subprocess
O=Path('__CA_WORK__')
R=O.parent;D=O/'s1_anchors';M=D/'models'
H=Path('__CA_ENVIRONMENTS__/annot-test/bin')
MAFFT=Path('__CA_ENVIRONMENTS__/ca-hmm/bin/mafft')

def fasta(path):
    out={};key=None
    for line in path.read_text().splitlines():
        if line.startswith('>'):key=line[1:].split()[0];out[key]=''
        elif key:out[key]+=''.join(line.split())
    return out

def run(cmd,out=None):
    with (M/'commands.log').open('a') as f:f.write(json.dumps(list(map(str,cmd)))+'\n')
    if out:
        with out.open('w') as stream:r=subprocess.run(list(map(str,cmd)),stdout=stream,stderr=subprocess.PIPE,text=True)
    else:r=subprocess.run(list(map(str,cmd)),stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    assert r.returncode==0,(cmd,r.stderr if out else r.stdout)

def main():
    M.mkdir(exist_ok=True);assert not (D/'MODEL_PREPARATION.json').exists(),'read prepared profiles, do not rebuild'
    original=Path('__CA_REFERENCES__/CA8_FULL_MAG_RESURVEY_20261202/reference/exported_models')
    models=[]
    for family,acc,rule in [('alpha','PF00194','GA'),('beta','PF00484','GA'),('DabA','PF10070','GA'),('theta_LCIB','PF18599','GA'),('beta_CsoSCA','PF20686','GA'),('gamma','NF040597','TC')]:
        src=original/(('ncbifam_' if acc.startswith('NF') else 'pfam_')+acc+'.hmm');target=M/(acc+'.hmm');shutil.copyfile(src,target)
        models.append({'class':family,'model':acc,'path':str(target),'cutoff_rule':rule,'source':str(src),'user_approved_CsoSCA_addition':acc=='PF20686'})
    refs=fasta(D/'reference_modelling_selected.faa')
    for family,ident in [('delta','TWCA1'),('zeta','CDCA1')]:
        source=M/(family+'_experimental_refs.faa');source.write_text('>'+ident+'\n'+refs[ident]+'\n')
        aln=M/(family+'_refs.aligned.faa');run([MAFFT,'--auto','--thread','4',source],aln)
        target=M/(family+'_self.hmm');run([H/'hmmbuild','--cpu','4','-n',family+'_self',target,aln])
        dom=M/(family+'_reference_scores.domtblout');tbl=M/(family+'_reference_scores.tblout')
        run([H/'hmmsearch','--cpu','4','--max','--domtblout',dom,'--tblout',tbl,target,source])
        hits=[l.split() for l in tbl.read_text().splitlines() if l and not l.startswith('#')];assert len(hits)==1
        score=float(hits[0][5]);threshold=.8*score
        models.append({'class':family,'model':family+'_self','path':str(target),'cutoff_rule':'0.8_minimum_experimental_reference_full_sequence_bitscore',
                       'full_sequence_bitscore_threshold':threshold,'minimum_reference_full_sequence_bitscore':score,'reference_ids':[ident],
                       'reference_count':1,'HMM_coverage_minimum':.6,'source':'provided original core experimental reference; not claimed independent validation'})
    # COG4337 native alignment was already recovered; its consensus pseudo-row
    # is excluded. This is a self-built profile, not a falsely named native HMM.
    native=R/'00_inventory/public_CDD_model_FASTA_sources_v1/extracted_UID_matched_models/COG4337__COG4337.FASTA'
    raw=fasta(native);members={k:v.replace('-','').replace('.','').upper() for k,v in raw.items() if 'consensus' not in k.lower()}
    assert len(members)==41
    source=M/'COG4337_native_members.faa';source.write_text(''.join('>COG4337_member_'+str(i)+'\n'+v+'\n' for i,v in enumerate(members.values(),1)))
    aln=M/'COG4337_members.aligned.faa';run([MAFFT,'--auto','--thread','4',source],aln)
    target=M/'iota_COG4337_self.hmm';run([H/'hmmbuild','--cpu','4','-n','iota_COG4337_self',target,aln])
    positive=M/'COG4337_experimental_reference_check.faa';positive.write_text(''.join('>'+x+'\n'+refs[x]+'\n' for x in ['All2909','Bn86287']))
    tbl=M/'COG4337_experimental_reference_scores.tblout';dom=M/'COG4337_experimental_reference_scores.domtblout'
    run([H/'hmmsearch','--max','--cpu','4','--tblout',tbl,'--domtblout',dom,target,positive])
    hits=[l.split() for l in tbl.read_text().splitlines() if l and not l.startswith('#')];scores={h[0]:float(h[5]) for h in hits};assert set(scores)=={'All2909','Bn86287'}
    models.append({'class':'iota_COG4337','model':'iota_COG4337_self','path':str(target),'cutoff_rule':'pending_explicit_iota_cutoff_selection',
        'native_source':str(native),'native_source_release':'CDD/COG3.22, UID443478; self-built HMM, not native COG2024 HMM',
        'training_alignment_members':41,'consensus_excluded':True,'experimental_reference_scores':scores,
        'proposed_0_8_minimum_reference_score':.8*min(scores.values()),'no_bulk_iota_search_before_cutoff_defined':True})
    result={'models':models,'coverage_minimum':.6,'complete_ORF_partial_code':'00','all_requested_models_prepared':True,
            'iota_cutoff_pending':True,'main_MAG_search_or_step_QA_complete':False}
    (D/'MODEL_PREPARATION.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    print(json.dumps(result),flush=True)

if __name__=='__main__':main()
