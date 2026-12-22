"""Reuse real environmental broad AA; create unique input for strict CA models."""
from pathlib import Path
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor,as_completed
import csv,gzip,hashlib,json,multiprocessing,os,psutil,resource,sys,time

ROOT=Path('__CA_PARENT__')
OUT=ROOT/'20_redirect_v1';S1=OUT/'s1_anchors'
BASE=Path('__CA_REFERENCES__')
FULL=BASE/'CA8_FULL_MAG_RESURVEY_20261202'
DELIVERY=FULL/'delivery/project__public_hmm__panther_subfamilies__prosite__hamap__smart__rps_probe__rps__cath_full__ssf_full'
now=lambda:__import__('datetime').datetime.now(__import__('datetime').timezone.utc).isoformat()

def atomic(path,value):
    tmp=path.with_suffix(path.suffix+'.pending');tmp.write_text(json.dumps(value,ensure_ascii=False,indent=2)+'\n');os.replace(tmp,path)

def part(item):
    shard,selected=item
    target=OUT/'tmp/s1_input_parts'/(shard+'.faa');target.parent.mkdir(parents=True,exist_ok=True)
    wanted={qid:(sha,int(length)) for qid,sha,length in selected}
    source=DELIVERY/shard/'candidates.faa.gz';pending=target.with_suffix('.faa.pending')
    n=0;residues=0;identifier=None;sequence=[]
    with gzip.open(source,'rt') as stream,pending.open('w') as dest:
        def commit():
            nonlocal n,residues
            if identifier not in wanted:return
            seq=''.join(sequence).upper().removesuffix('*');sha,length=wanted.pop(identifier)
            assert len(seq)==length and hashlib.sha256(seq.encode()).hexdigest()==sha,('source_AA_identity',shard,identifier)
            dest.write('>'+sha+'\n'+seq+'\n');n+=1;residues+=len(seq)
        for line in stream:
            if line.startswith('>'):
                commit();identifier=line[1:].split()[0];sequence=[]
            elif identifier in wanted:sequence.append(''.join(line.split()))
        commit()
    assert not wanted,('missing_selected_source_AA',shard,len(wanted))
    os.replace(pending,target)
    return {'shard':shard,'AA_sequences':n,'AA_residues':residues,'path':str(target)}

def main():
    S1.mkdir(exist_ok=True)
    (OUT/'tmp').mkdir(exist_ok=True)
    soft,hard=resource.getrlimit(resource.RLIMIT_NOFILE)
    desired=65536 if hard==resource.RLIM_INFINITY else min(65536,hard)
    if soft<desired:resource.setrlimit(resource.RLIMIT_NOFILE,(desired,hard))
    assert not (S1/'INPUT_SUMMARY.json').exists(),'input already complete; reuse it'
    assert psutil.disk_usage(OUT).free>100*1024**3
    ncpu=len(os.sched_getaffinity(0));threads=max(1,min(512,int(.9*ncpu)));reserve=max(int(.05*psutil.virtual_memory().total),32*1024**3)
    memory=max(2*1024**3,min(128*1024**3,psutil.virtual_memory().available-reserve))
    assert psutil.virtual_memory().available>reserve+memory*.1
    sys.path.insert(0,str(BASE/'CA8_PUBLIC_THRESHOLD_AUDIT_20261206/dependencies'))
    import duckdb
    con=duckdb.connect(str(OUT/'tmp/s1_input.duckdb'))
    con.execute('SET threads='+str(threads));con.execute("SET memory_limit='"+str(memory)+"B'")
    con.execute('SET preserve_insertion_order=false')
    source_registry=ROOT/'01_anchor_registry/full_release_ORF_source_registry_v1/MAG_ORF_source_registry.tsv'
    mags=con.execute("SELECT count(*),count(DISTINCT mag_key),count(DISTINCT genome_id) FROM read_csv(?,delim='\t',header=true,all_varchar=true) WHERE old_scope='include'",[str(source_registry)]).fetchone()
    assert mags==(216744,216744,216744),('environment_MAG_scope',mags)
    with (FULL/'inputs/full_release_shards.tsv').open() as f:
        parts=[r for r in csv.DictReader(f,delimiter='\t') if r['shard'].startswith('include.')]
    assert len(parts)==4044 and sum(int(r['proteins']) for r in parts)==634368760
    paths=[str(ROOT/'02_context_window10/shards'/r['shard']/'CA_anchor_locus_master.parquet') for r in parts]
    reps=S1/'unique_AA_representatives.parquet'
    if not reps.exists():
        atomic(S1/'INPUT_PROGRESS.json',{'utc':now(),'phase':'environment_broad_exact_AA_representatives','environment_MAGs':216744,'source_shards':4044,'DuckDB_threads':threads,'memory_limit_bytes':memory})
        con.read_parquet(paths,filename=True).create_view('source_broad')
        con.execute('CREATE OR REPLACE TEMP VIEW broad AS SELECT *,regexp_extract(filename,\'/shards/([^/]+)/\',1) source_shard FROM source_broad')
        counts=con.execute('SELECT count(*),count(DISTINCT mag_key),count(DISTINCT aa_sha256) FROM broad').fetchone()
        con.execute('CREATE OR REPLACE TABLE representatives AS SELECT aa_sha256,query_id,length,source_shard FROM broad QUALIFY row_number() OVER(PARTITION BY aa_sha256 ORDER BY (partial=\'00\') DESC,query_id)=1')
        destination=str(reps).replace("'","''")
        con.execute("COPY (SELECT * FROM representatives ORDER BY source_shard,query_id) TO '"+destination+"' (FORMAT PARQUET,COMPRESSION ZSTD)")
        atomic(S1/'INPUT_COUNTS.json',{'environment_MAGs':216744,'environment_ORFs':634368760,'environment_source_shards':4044,'broad_candidate_loci':counts[0],'MAGs_with_broad_candidates':counts[1],'unique_broad_AA':counts[2]})
    else:
        counts0=json.loads((S1/'INPUT_COUNTS.json').read_text());counts=(counts0['broad_candidate_loci'],counts0['MAGs_with_broad_candidates'],counts0['unique_broad_AA'])
    selected=defaultdict(list)
    cur=con.execute('SELECT query_id,aa_sha256,length,source_shard FROM read_parquet(?) ORDER BY source_shard,query_id',[str(reps)])
    while True:
        rows=cur.fetchmany(100000)
        if not rows:break
        for qid,sha,length,shard in rows:selected[shard].append((qid,sha,length))
    con.close()
    # Input extraction is I/O bound; this is part of the common 90% budget,
    # not an inherited 8/24-core ceiling. No old guarded module is imported.
    workers=min(64,max(1,threads//2));done=[]
    with ProcessPoolExecutor(max_workers=workers,mp_context=multiprocessing.get_context('spawn')) as pool:
        tasks={pool.submit(part,item):item[0] for item in sorted(selected.items())}
        for future in as_completed(tasks):
            done.append(future.result())
            atomic(S1/'INPUT_PROGRESS.json',{'utc':now(),'phase':'recover_real_unique_AA_from_existing_candidate_files','completed_parts':len(done),'planned_parts':len(tasks),'AA_sequences_written':sum(r['AA_sequences'] for r in done),'workers':workers})
    fasta=S1/'broad_environment_unique.faa';pending=fasta.with_suffix('.faa.pending');digest=hashlib.sha256()
    with pending.open('wb') as dest:
        for r in sorted(done,key=lambda x:x['shard']):
            with Path(r['path']).open('rb') as src:
                while data:=src.read(8*1024**2):dest.write(data);digest.update(data)
    os.replace(pending,fasta)
    assert sum(r['AA_sequences'] for r in done)==counts[2]
    with (S1/'ENVIRONMENT_INPUT_SOURCES.tsv').open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['source_shard','broad_locus_parquet','existing_candidate_fasta'])
        w.writerows((r['shard'],paths[i],str(DELIVERY/r['shard']/'candidates.faa.gz')) for i,r in enumerate(parts))
    result={'utc':now(),**json.loads((S1/'INPUT_COUNTS.json').read_text()),'unique_AA_sequences_written':sum(r['AA_sequences'] for r in done),
        'AA_residues_written':sum(r['AA_residues'] for r in done),'fasta':str(fasta),'representatives':str(reps),'final_output_SHA256':{fasta.name:digest.hexdigest(),reps.name:hashlib.file_digest(reps.open('rb'),'sha256').hexdigest()},
        'source_policy':'documented_environmental_catalog include only; no excluded/clinical candidate files read',
        'new_ORF_prediction_or_old_whole_scan_repeated':False,'strict_anchors_or_ligands_or_step_QA_complete':False,
        'command':sys.argv,'software':{'python':sys.version,'duckdb':duckdb.__version__},'threads_budget':threads,'input_extraction_workers':workers}
    atomic(S1/'INPUT_SUMMARY.json',result)
    # Only this step's own scratch files, after final output was committed.
    for r in done:Path(r['path']).unlink()
    print(json.dumps(result),flush=True)

if __name__=='__main__':main()
