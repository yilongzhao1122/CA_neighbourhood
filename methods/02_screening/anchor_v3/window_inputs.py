from base import *
import shutil
assert Path('REVIEW.json').exists() and json.load(open(S/'STEP1_GATE.json'))['pass'] and json.load(open(O/'s2_mags/STEP2_GATE.json'))['pass']
root=B/'context';d=root/'s1_anchors';m=root/'s2_mags'
for x in [root/'tmp',d,m,root/'s3_families']:x.mkdir(exist_ok=True,parents=True)
c=db(6);e=c.execute
e("create view a as select * from 'deliverables/anchors_v3.parquet'")
for l in ['gamma','alpha']:
 need={k for k, in e(f"select distinct aa_sha256 from a where lane='{l}' and strict_context").fetchall()}
 if not (d/(l+'_cluster.tsv')).exists():
  src=[S/'coverage_pass_AA.faa']if l=='alpha'else[V2/'gamma_selected.faa',B/'gamma/more.faa']
  seq={k:s for p in src for k,s in fasta(p)if k in need}
  assert need==seq.keys() and all(sha(s)==k for k,s in seq.items())
  f=d/(l+'.faa');f.write_text(''.join('>'+k+'\n'+seq[k]+'\n'for k in sorted(seq)))
  cmd=[json.load(open(S/'subgroups/gamma.json'))['command'][0],'easy-cluster',f,d/l,root/'tmp'/('subgroup_'+l),'--min-seq-id','0.5','-c','0.8','--threads',str(len(os.sched_getaffinity(0))),'--remove-tmp-files','1']
  with open(d/(l+'.log'),'w')as fp:subprocess.run(cmd,stdout=fp,stderr=fp,check=True)
  put(d/(l+'.json'),dict(utc=now(),cmd=cmd,input=len(need)))
e("""create temp table groups_new as select if(contains(filename,'alpha_cluster.tsv'),'alpha','gamma') lane,column0 representative,column1 aa_sha256 from read_csv('context/s1_anchors/*_cluster.tsv',delim='\t',header=false,all_varchar=true,filename=true)""")
assert e('select count(*)=count(distinct(lane,aa_sha256)) from groups_new').fetchone()[0]
dump(c,"select shard,query_id,mag_key,aa_sha256 from a where exclude_background",'context/s1_anchors/s1_anchor_layers.parquet')
q="""select a.shard,a.mag_key,a.query_id,'MAGdb_v1.0.0:'||a.query_id locus_id, a.contig,a.cds_from,a.cds_to,a.strand,a.partial,a.aa_len as length,a.aa_sha256,a.ord0,a.n_after,
a.full_window full_window_both_sides, a.model,a.lane CA_class,
case when a.lane='beta' and a.model='PF20686'then 'beta_CsoSCA' else a.lane end CA_model_subclass,
coalesce(a.model='PF20686',false) CsoSCA_control_stratum,
coalesce(a.lane||'_50pct_'||g.representative,a.CA_subgroup) CA_subgroup,
coalesce(g.representative,subgroup_representative_AA) subgroup_representative_AA,
case when strict_context then 'strict_main' else 'hydrolase_negative'end anchor_tier,a.result,
a.genus,a.phylum,a.study_id,a.species_cluster,a.species_cluster_sensitivity90_5,
coalesce(a.quality_70_5,false) quality_70_5,coalesce(a.quality_90_5,false)quality_90_5,
coalesce(a.r70,false)representative_main70_5,coalesce(a.r90,false)representative_sensitivity90_5,
a.GUNC_evaluable,a.GUNC_sensitivity_flag from a left join groups_new g using(lane,aa_sha256) where strict_context or hydrolase_control"""
dest='context/s2_mags/S2_anchor_windows.parquet'
dump(c,q,dest)
e(f"create view w as select * from '{dest}'")
print(e("select CA_class,anchor_tier,count(*),count(distinct CA_subgroup),countif(CA_subgroup is null),countif(full_window_both_sides and representative_main70_5) from w group by all").fetchall())
assert e("select count(*)=count(distinct locus_id) and count(*)=104468 and countif(CA_subgroup is null)=0 from w").fetchone()[0]
dump(c,"""select CA_class,anchor_tier,count(*) loci,count(distinct mag_key) mags,count(distinct CA_subgroup) subgroups,countif(quality_70_5) eligible70,countif(quality_90_5) eligible90,
countif(representative_main70_5) rep70,countif(representative_sensitivity90_5) rep90,
countif(full_window_both_sides and representative_main70_5) full70,countif(full_window_both_sides and representative_sensitivity90_5) full90
from w group by all order by 1,2""",'deliverables/anchor_windows.tsv')
put(m/'INPUT.json',dict(utc=now(),r226=W,quality=O/'s2_mags/environment_quality_input.parquet',rows=104468,subgroups='beta reuse all S1, changed alpha and gamma mmseqs 50% 0.8 bidirectional, parent identities by exact AA',MAG_quality_counts=[216744,162597,96886,111381,69882]))
