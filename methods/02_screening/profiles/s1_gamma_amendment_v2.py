"""Actual v2 gamma supplement: experimental Cam/CamH HMM, fixed0.8 cutoff.
Reuse old NF040597 calls and the existing production ligand-envelope checker.
No old nine-model scan/QA or downstream development is repeated.
"""
from pathlib import Path
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv,datetime,json,os,re,subprocess,sys,multiprocessing,psutil
from Bio import AlignIO
from Bio.SeqIO.FastaIO import SimpleFastaParser
import filter_s1_hmm_hits as filtering
O=Path('__CA_WORK__')
S=O/'s1_anchors';D=S/'gamma_supplement';H=Path('__CA_ENVIRONMENTS__/annot-test/bin')
MAFFT='__CA_ENVIRONMENTS__/ca-hmm/bin/mafft';MODEL='gamma_experimental_v2'
now=lambda:datetime.datetime.now(datetime.timezone.utc).isoformat()

def atomic(p,v):
    q=p.with_suffix(p.suffix+'.pending');q.write_text(json.dumps(v,ensure_ascii=False,indent=2)+'\n');os.replace(q,p)

def main():
    os.sched_setaffinity(0,range(224,256));D.mkdir(exist_ok=True)
    assert not (D/'INTEGRATED.json').exists(),'reuse the completed gamma supplement'
    refs={k.split()[0]:s for k,s in SimpleFastaParser((S/'reference_modelling_selected.faa').open())}
    sources=json.loads((S/'reference_modelling_sources.json').read_text())['selected']
    gamma_refs=[r for r in sources if r['id'] in ['Cam','CamH']]
    assert len(gamma_refs)==2 and all(r['class']=='gamma' and r['label']=='positive' for r in gamma_refs)
    assert all(refs['Cam'][i-1]=='H' for i in [115,151,156])
    commands=json.loads((D/'NATIVE_SCAN_DONE.json').read_text())['commands'] if (D/'NATIVE_SCAN_DONE.json').exists() else []
    def run(cmd,label):
        with (D/(label+'.log')).open('ab') as f:
            p=subprocess.Popen(list(map(str,cmd)),stdout=f,stderr=subprocess.STDOUT)
            item={'utc':now(),'label':label,'PID':p.pid,'created':psutil.Process(p.pid).create_time(),'command':list(map(str,cmd))}
            commands.append(item);atomic(D/'CURRENT_NATIVE.json',item);code=p.wait();assert code==0,(label,code)
    native_pf=(D/'Cam_PF00132.domtblout').read_text()
    pf_hits=[l for l in native_pf.splitlines() if l.strip() and not l.startswith('#')]
    assert not pf_hits,'the documented route choice assumed real Cam is missed by PF00132 native GA'
    inp=D/'experimental_gamma_references.faa';inp.write_text(''.join('>'+k+'\n'+refs[k]+'\n' for k in ['Cam','CamH']))
    aln=D/'experimental_gamma_references.aligned.faa'
    if not aln.exists():
        with aln.open('w') as out,(D/'reference_mafft.log').open('ab') as err:
            cmd=[MAFFT,'--auto','--thread','4',str(inp)];subprocess.run(cmd,stdout=out,stderr=err,check=True);commands.append({'utc':now(),'command':cmd})
    model=D/(MODEL+'.hmm')
    if not model.exists():run([H/'hmmbuild','--cpu','4','-n',MODEL,model,aln],'build_experimental_HMM')
    ref_tbl=D/'reference_scores.tblout';ref_dom=D/'reference_scores.domtblout'
    if not ref_tbl.exists():run([H/'hmmsearch','--max','--cpu','4','--tblout',ref_tbl,'--domtblout',ref_dom,'-o',D/'reference_scores.output',model,inp],'reference_score_calibration')
    hits=[l.split() for l in ref_tbl.read_text().splitlines() if l.strip() and not l.startswith('#')]
    scores={a[0]:float(a[5]) for a in hits};assert set(scores)=={'Cam','CamH'}
    threshold=.8*min(scores.values())
    spec={'class':'gamma','model':MODEL,'path':str(model),'cutoff_rule':'0.8_minimum_experimental_reference_full_sequence_bitscore',
          'full_sequence_bitscore_threshold':threshold,'reference_ids':['Cam','CamH'],'experimental_reference_scores':scores,
          'HMM_coverage_minimum':.6,'three_His_positions_in_Cam':[115,151,156],'reference_sources':gamma_refs,
          'choice_reason':'PF00132 nativeGA misses the actual positive Cam reference; choose the explicitly authorized experimental-reference HMM alternative without lowering any cutoff'}
    atomic(D/'MODEL_PREPARATION.json',{'utc':now(),'models':[spec],'PF00132_Cam_GA_hits':0,'original_NF040597_retained':True})
    sto=D/'Cam_model_position_map.sto';cam=D/'Cam_reference_for_HMM.faa';cam.write_text('>Cam\n'+refs['Cam']+'\n')
    if not sto.exists():run([H/'hmmalign','--outformat','Stockholm','-o',sto,model,cam],'Cam_His_mapping')
    alignment=AlignIO.read(sto,'stockholm');rf=alignment.column_annotations['reference_annotation'];aligned=str(alignment[0].seq);position=state=0;mapping={}
    for aa,flag in zip(aligned,rf):
        if flag not in '.- ':state+=1
        if aa not in '.-':
            position+=1
            if flag not in '.- ':mapping[position]=state
    rule={'reference_id':'Cam','ligands':[{'reference_position':i,'expected_AA':'H','HMM_match_state':mapping[i]} for i in [115,151,156]],'Asp_Arg_dyad':[]}
    atomic(D/'REFERENCE_LIGAND_MAP.json',{MODEL:rule})
    dom=D/'broad_gamma.domtblout';done=D/'NATIVE_SCAN_DONE.json'
    if not done.exists():
        run([H/'hmmsearch','--cpu','32','--seed','42','--noali','-Z','11954931','-T',str(threshold),'--domT','0',
             '--domtblout',dom,'-o',D/'broad_gamma.output',model,S/'broad_environment_unique.faa'],'actual_gamma_broad_scan')
        atomic(done,{'utc':now(),'unique_AA_input':11954931,'score_threshold':threshold,'native_domtblout':str(dom),'commands':commands})
    selected=defaultdict(list)
    for line in dom.open():
        if not line.strip() or line.startswith('#'):continue
        a=line.split();coverage=(int(a[16])-int(a[15])+1)/int(a[5])
        if coverage<.6:continue
        selected[a[0]].append({'aa_sha256':a[0],'model':MODEL,'CA_class':'gamma','hit_id':MODEL+'__'+a[0]+'__'+a[9],
            'protein_length':int(a[2]),'HMM_length':int(a[5]),'sequence_score':float(a[7]),'domain_score':float(a[13]),
            'domain_i_Evalue':float(a[12]),'HMM_coverage':coverage,'hmm_from':int(a[15]),'hmm_to':int(a[16]),
            'ali_from':int(a[17]),'ali_to':int(a[18]),'env_from':int(a[19]),'env_to':int(a[20])})
    sequences={}
    with (S/'broad_environment_unique.faa').open() as handle:
        for key,seq in SimpleFastaParser(handle):
            if key in selected:sequences[key]=seq
    assert set(sequences)==set(selected)
    fields=['aa_sha256','model','CA_class','hit_id','protein_length','HMM_length','sequence_score','domain_score','domain_i_Evalue','HMM_coverage','hmm_from','hmm_to','ali_from','ali_to','env_from','env_to','ligand_observed','ligand_status','dyad_observed','dyad_status']
    tsv=D/'gamma_best_model_hits.tsv'
    if not tsv.exists():
        items=[]
        for key,rows in selected.items():
            for row in rows:items.append({**row,'sequence':sequences[key][row['env_from']-1:row['env_to']]})
        filtering.T=O/'tmp/s1_gamma_v2_ligands';filtering.T.mkdir(exist_ok=True)
        jobs=[(MODEL,i,items[i:i+500],str(model),rule) for i in range(0,len(items),500)]
        all_rows=[]
        with ProcessPoolExecutor(max_workers=8,mp_context=multiprocessing.get_context('fork')) as pool:
            for rows in pool.map(filtering.batch,jobs):all_rows.extend(rows)
        fields=['aa_sha256','model','CA_class','hit_id','protein_length','HMM_length','sequence_score','domain_score','domain_i_Evalue','HMM_coverage','hmm_from','hmm_to','ali_from','ali_to','env_from','env_to','ligand_observed','ligand_status','dyad_observed','dyad_status']
        best={}
        for row in all_rows:
            rank=(row['ligand_status']=='retained',row['domain_score'],row['HMM_coverage'])
            if row['aa_sha256'] not in best or rank>best[row['aa_sha256']][0]:best[row['aa_sha256']]=(rank,row)
        tsv=D/'gamma_best_model_hits.tsv'
        with tsv.open('w') as handle:
            w=csv.DictWriter(handle,fieldnames=fields,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(v[1] for k,v in sorted(best.items()))
    sys.path.insert(0,'__CA_REFERENCES__/CA8_PUBLIC_THRESHOLD_AUDIT_20261206/dependencies');import duckdb
    c=duckdb.connect();c.execute('SET threads=32');c.execute("SET memory_limit='64GiB'")
    c.read_parquet(str(S/'pre_tree_anchor_loci.parquet')).create_view('old_loci')
    c.read_csv(str(tsv),delimiter='\t',header=True,dtype={k:('DOUBLE' if k in ['sequence_score','domain_score','domain_i_Evalue','HMM_coverage'] else 'BIGINT') for k in ['protein_length','HMM_length','sequence_score','domain_score','domain_i_Evalue','HMM_coverage','hmm_from','hmm_to','ali_from','ali_to','env_from','env_to']}).create_view('new_hits')
    paths=[r['broad_locus_parquet'] for r in csv.DictReader((S/'ENVIRONMENT_INPUT_SOURCES.tsv').open(),delimiter='\t')]
    c.read_parquet(paths,filename=True).create_view('broad')
    c.read_parquet(str(O.parent/'01_anchor_registry/full_release_ORF_source_registry_v1/MAG_ORF_source_registry.parquet')).create_view('registry')
    oldcols=[x[0] for x in c.execute('DESCRIBE old_loci').fetchall()]
    projections=[]
    for col in oldcols:
        if col=='provisional_tier':value="CASE WHEN h.ligand_status<>'retained' THEN 'ligand_incomplete_or_unresolved' WHEN b.partial<>'00' THEN 'partial_recall' ELSE 'pre_tree_strict' END"
        elif col in fields and col not in ['aa_sha256']:value='h."'+col+'"'
        else:value='b."'+col+'"'
        projections.append(value+' AS "'+col+'"')
    c.execute('CREATE TABLE new_loci AS SELECT '+','.join(projections)+" FROM broad b JOIN new_hits h USING(aa_sha256) SEMI JOIN registry r ON b.mag_key=r.mag_key AND r.old_scope='include'")
    c.execute("CREATE TABLE gamma_union AS SELECT * FROM old_loci WHERE CA_class='gamma' UNION ALL BY NAME SELECT * FROM new_loci")
    c.execute("CREATE TABLE gamma_canonical AS SELECT * EXCLUDE(rn) FROM (SELECT *,row_number() OVER(PARTITION BY locus_id ORDER BY provisional_tier='pre_tree_strict' DESC,ligand_status='retained' DESC,model='NF040597' DESC,domain_score DESC) rn FROM gamma_union) WHERE rn=1")
    merged=D/'pre_tree_anchor_loci_with_gamma.parquet';c.execute("COPY (SELECT * FROM old_loci WHERE CA_class<>'gamma' UNION ALL BY NAME SELECT * FROM gamma_canonical) TO ? (FORMAT PARQUET,COMPRESSION ZSTD)",[str(merged)])
    shas={r[0] for r in c.execute("SELECT DISTINCT aa_sha256 FROM gamma_canonical WHERE provisional_tier='pre_tree_strict'").fetchall()}
    for key,seq in SimpleFastaParser((S/'class_AA/gamma.faa').open()):sequences.setdefault(key,seq)
    assert shas<=set(sequences)
    fa=D/'gamma_full_strict_AA.faa';fa.write_text(''.join('>'+key+'\n'+sequences[key]+'\n' for key in sorted(shas)))
    cluster=D/'subgroups';cluster.mkdir(exist_ok=True);prefix=cluster/'gamma'
    original_gamma_shas={k for k,v in SimpleFastaParser((S/'class_AA/gamma.faa').open())}
    if shas==original_gamma_shas:
        cluster_path=S/'subgroups/gamma_cluster.tsv';subgroup_action='reused_existing_exact_AA_gamma_clusters'
    elif shas:
        run([H/'mmseqs','easy-cluster',fa,prefix,O/'tmp/s1_gamma_v2_clusters','--min-seq-id','0.5','-c','0.8','--threads','32','--remove-tmp-files','1'],'actual_expanded_gamma_subgroups')
        cluster_path=Path(str(prefix)+'_cluster.tsv');subgroup_action='new_expanded_AA_gamma_clusters'
    else:
        cluster_path=Path(str(prefix)+'_cluster.tsv');cluster_path.write_text('');subgroup_action='empty'

    counts=c.execute('SELECT provisional_tier,count(*),count(DISTINCT mag_key) FROM gamma_canonical GROUP BY1'.replace('BY1','BY 1')).fetchall()
    strict=c.execute("SELECT count(DISTINCT locus_id),count(DISTINCT mag_key) FROM gamma_canonical WHERE provisional_tier='pre_tree_strict'").fetchone()
    info={'utc':now(),'model_preparation':str(D/'MODEL_PREPARATION.json'),'reference_ligand_map':str(D/'REFERENCE_LIGAND_MAP.json'),
          'pre_tree_loci':str(merged),'gamma_cluster_tsv':str(cluster_path),'subgroup_action':subgroup_action,'gamma_class_AA':str(fa),
          'gamma_strict_loci_before':49,'gamma_strict_loci_after':strict[0],'gamma_strict_MAGs_after':strict[1],
          'strict_unique_AA':len(shas),'layer_counts':counts,'three_His_gating_required':True,'no_cutoff_lowering_if_below200':True,
          'below200_after_supplement':strict[0]<200,'raw_coverage_pass_AA':len(selected),'new_model_bitscore_threshold':threshold,
          'original_nine_model_outputs_preserved':True,'canonical_gamma_locus_dedup':'retained full candidate first, then existingNF040597; all alternate model evidence retained in separate original/new tables',
          'commands':commands,'single_S1_QA_pending':True}
    atomic(D/'INTEGRATED.json',info);print(json.dumps(info),flush=True)

if __name__=='__main__':main()
