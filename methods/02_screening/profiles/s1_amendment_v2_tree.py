"""Authorized route B, with a single six-hour wall deadline; no automatic retry."""
from pathlib import Path
import datetime,json,os,subprocess,sys,time,shutil,psutil
from Bio.SeqIO.FastaIO import SimpleFastaParser
O=Path('__CA_WORK__')
D=O/'s1_anchors';T=D/'beta_tree/amendment_v2';TRIMAL='__CA_ENVIRONMENTS__/ca-hmm/bin/trimal'
now=lambda:datetime.datetime.now(datetime.timezone.utc).isoformat()

def atomic(path,data):
    q=path.with_suffix(path.suffix+'.pending');q.write_text(json.dumps(data,ensure_ascii=False,indent=2)+'\n');os.replace(q,path)

def main():
    assert (O/'AMENDMENT_V2_VERBATIM.md').is_file()
    assert not (D/'BETA_TREE_COMPUTATION.json').exists() and not (T/'TREE_RUN_STARTED.json').exists()
    os.sched_setaffinity(0,range(160,224));T.mkdir(exist_ok=True)
    assert shutil.disk_usage(T).free>100*1024**3
    assert psutil.virtual_memory().available>max(.05*psutil.virtual_memory().total,32*1024**3)+16*1024**3
    started=time.monotonic();deadline=started+21600;commands=[]
    atomic(T/'TREE_RUN_STARTED.json',{'utc':now(),'route':'B','wall_limit_seconds':21600,'CPU_positions':list(range(160,224)),'threads':64})
    def run(command,label):
        left=deadline-time.monotonic();assert left>0,'six-hour wall limit exhausted'
        with (T/(label+'.log')).open('ab') as log:
            p=subprocess.Popen(command,stdout=log,stderr=subprocess.STDOUT)
            record={'utc':now(),'label':label,'PID':p.pid,'created':psutil.Process(p.pid).create_time(),'command':command,'wall_seconds_remaining':left}
            commands.append(record);atomic(T/'CURRENT_NATIVE.json',record)
            try:code=p.wait(timeout=left)
            except subprocess.TimeoutExpired:
                p.terminate()
                try:p.wait(timeout=20)
                except subprocess.TimeoutExpired:p.kill();p.wait()
                raise TimeoutError('amendment v2 six-hour wall limit')
            assert code==0,(label,code)
    source=D/'beta_tree/beta_refs_mafft.faa';trim=T/'beta_refs_mafft.trim.afa'
    try:
        run([TRIMAL,'-in',str(source),'-out',str(trim),'-gt','0.5','-cons','30'],'trimal_gt05')
        def dimensions(path):
            with path.open() as h:rows=list(SimpleFastaParser(h))
            sizes={len(s) for k,s in rows};assert len(sizes)==1
            return len(rows),sizes.pop()
        nseq,ncols=dimensions(trim);attempts=[{'gt':.5,'sequences':nseq,'columns':ncols}]
        if ncols<80:
            shutil.copy2(trim,T/'beta_refs_mafft.gt05.afa')
            run([TRIMAL,'-in',str(source),'-out',str(trim),'-gt','0.3','-cons','30'],'trimal_gt03')
            nseq,ncols=dimensions(trim);attempts.append({'gt':.3,'sequences':nseq,'columns':ncols})
        atomic(T/'TRIM_SUMMARY.json',{'utc':now(),'input':str(source),'output':str(trim),'input_dimensions':dimensions(source),'attempts':attempts,'final_columns':ncols,'sequence_count':nseq})
        print('TRIM_COMPLETE',json.dumps({'sequences':nseq,'columns':ncols,'attempts':attempts}),flush=True)
        if ncols<80:
            atomic(D/'AMENDMENT_V2_TREE_STOP.json',{'utc':now(),'reason':'still_fewer_than80_columns_after_one_authorized_retry','commands':commands,'no_further_parameter_retry':True});return
        iq=O/'tools/iqtree-2.4.0-Linux-intel/bin/iqtree2';prefix=T/'beta_trim'
        command=[str(iq),'-s',str(trim),'-m','LG+G4','--alrt','1000','--ninit','10','--ntop','5','-T','64','--seed','42','--prefix',str(prefix)]
        run(command,'iqtree_beta_trim')
        tree=Path(str(prefix)+'.treefile');assert tree.is_file() and Path(str(prefix)+'.iqtree').is_file()
        atomic(D/'BETA_TREE_COMPUTATION.json',{'utc':now(),'method_amendment':'v2_route_B','route':'B','leaf_sequences':nseq,'alignment':str(trim),'tree':str(tree),
            'IQtree_command':command,'model':'LG+G4','SH_aLRT_replicates':1000,'required_hydrolase_branch_support':80,
            'initial_trees':10,'top_initial_trees':5,'IQtree_threads':64,'commands':commands,'elapsed_wall_seconds':time.monotonic()-started,
            'old_beta_LG_G4_outputs_preserved':True,'hydrolase_branch_assignment_and_step_QA_or_gate_complete':False})
        # Existing S1 assignment entry will be changed to the authorized support
        # rule before this marker is supplied; never call the old UFBoot reader.
        while not (D/'AMENDMENT_V2_BRANCH_READER_READY.json').exists():
            if time.monotonic()>=deadline:raise TimeoutError('six-hour route deadline before branch reader ready')
            time.sleep(5)
        run([sys.executable,'-u',str(O/'scripts/assign_s1_tree_and_loci.py'),'--branch-only'],'supported_hydrolase_clades')
        atomic(T/'ROUTE_COMPLETE.json',{'utc':now(),'route':'B','elapsed_wall_seconds':time.monotonic()-started,'branch_summary':str(D/'BETA_BRANCH_ADJUDICATION.json'),'S1_gamma_integration_and_single_QA_pending':True})
    except TimeoutError as error:
        atomic(D/'AMENDMENT_V2_TREE_STOP.json',{'utc':now(),'reason':'six_hour_wall_limit','actual_elapsed_seconds':time.monotonic()-started,'last_commands':commands,'no_further_parameter_retry':True,'detail':str(error)})
        print('SIX_HOUR_LIMIT_STOPPED_NO_RETRY',flush=True)

if __name__=='__main__':main()
