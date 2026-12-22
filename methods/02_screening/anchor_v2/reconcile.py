from base import *
from scipy.stats import beta
from collections import defaultdict,Counter
import itertools
c=db(2);e=c.execute
v=lambda n,q:e(f'create or replace view {n} as '+q)
v('a',"select * from 'anchors_v2.parquet'")
v('d',"select * from 'domains.parquet'")
v('b',"select * from 'tmp/ingest/b*.parquet'")
# Transparent complement. No negative inferred for proteins without a targeted signal.
if not Path('broad_index.parquet').exists():
 dump(c,"""select b.shard,b.query_id,b.aa_sha256,coalesce(a.decision,'no_targeted_call') review_status from b left join a using(shard,query_id,aa_sha256)""",'broad_index.parquet')
v('s',f"select * from '{S}/s1_anchor_layers.parquet'")
qa={}
qa['broad_rows']=e("select count(*),countif(review_status='no_targeted_call'),count(distinct shard) from 'broad_index.parquet'").fetchone()
assert qa['broad_rows'][0]==15753123
qa['v1_missing_or_different']=e("""select count(*) from s anti join a on a.shard=s.shard and a.query_id=s.query_id and a.mag_key=s.mag_key and a.aa_sha256=s.aa_sha256 and a.v1_class=s.CA_class and a.model=s.model and a.v1_tier=s.anchor_tier and s.cds_from::int=a.cds_from and s.cds_to::int=a.cds_to and s.strand=a.strand""").fetchone()[0]
qa['v1_duplicate_or_extra']=e('select count(*)-191060 from a where v1_class is not null').fetchone()[0]
qa['v1_strict']=e('select count(*) from a where v1_strict').fetchone()[0]
qa['core_failures']=e("""select count(*) from a where v2_core and (partial!='00' or hmm_coverage<.60 or (lane='beta' and (old_lwr<.7 or new_lwr<.7 or ligand_observed!='CHC')) or (lane='alpha' and n_concordant<2) or (lane='gamma' and (ligand_observed!='HHH' or not gamma_dual)))""").fetchone()[0]
qa['rep_totals']=e(f"select countif(representative_main70_5),countif(representative_sensitivity90_5) from '{W}/MAG_quality_taxonomy_species.parquet'").fetchone()
qa['window_mismatch']=e(f"""select count(*) from a join '{W}/S2_anchor_windows.parquet' s2 using(shard,query_id,mag_key,aa_sha256) where a.full_window<>s2.full_window_both_sides and (a.r70 or a.r90)""").fetchone()[0]
qa['gamma_tuple_errors']=e("""select count(*) from a join 'structure_map.parquet' z using(aa_sha256) where gamma_dual and (z.m1<>a.m1 or z.m2<>a.m2 or z.lane!='gamma')""").fetchone()[0]
qa['reference_count']=sum(1 for _ in rows('reference_evidence.tsv'))+sum(1 for _ in rows('supplement/reference_evidence.tsv'))
qa['conflicting_family_signals']=e("select count(*) from a where n_lanes>1").fetchone()[0]
qa['recovered_alpha']=e('select count(*),sum(register_flag),countif(ps00162>0),sum(cog_alpha) from a where not v1_strict and v2_core').fetchone()
qa['HHQ']=e("select count(*) from a where decision='alpha_like_HHQ_not_eta'").fetchone()[0]
qa['COG_only_beyond_S1']=e("select countif(cog_alpha and v1_class is null),countif(cog_beta and v1_class is null)from a").fetchone()
qa['cup_outside_broad']=e("select count(*) from (select * from a where model='PF10216') z anti join 'broad_index.parquet' b using(shard,query_id,aa_sha256)").fetchone()[0]
qa['no_unmeasured_as_activity']=e("select count(*) from a where activity_evidence<>'unmeasured_in_MAG'").fetchone()[0]
qa['gamma_expanded']=e("select count(*),count(distinct aa_sha256),count(distinct mag_key),sum(transferase_alert),sum(ccmM_signal),countif(n_concordant=3),sum(r70),sum(r90) from a where gamma_dual").fetchone()
qa['all_v2_transitions']=e("select transition,count(*) from a group by all order by all").fetchall()
put('LOCUS_QA.json',dict(utc=now(),**qa));print(qa,flush=True)
assert qa['v1_missing_or_different']==qa['v1_duplicate_or_extra']==qa['core_failures']==qa['window_mismatch']==qa['gamma_tuple_errors']==0
dump(c,"""select sig,count(*) domains,count(distinct(shard,query_id)) loci,count(distinct(shard,query_id))filter(ok) ga60_loci,count(*)filter(ok and (full_bits=ga or dom_bits=ga)) at_threshold,countif(ok and partial='00') complete_domains,count(distinct(shard,query_id))filter(ok and partial='00') complete_loci
from (select d.*,ga,dom_bits>=ga and full_bits>=ga and cov>=.60 ok,partial from d join (values ('PF10563',26.3),('PF18484',29.2),('PF27546',27)) t(sig,ga) using(sig) left join a using(shard,query_id)) group by all""",'ga_recovery.tsv')
dump(c,"""select lane,decision,model,count(*) loci,count(distinct mag_key) MAGs,countif(same_ORF_SulP) SulP_same_ORF,countif(same_ORF_SulP and stas_hit) SulP_STAS,countif(beta_domains>1) beta_multiple,countif(iota_domains>1) iota_multiple,countif(zeta_domains>1) zeta_multiple,countif(ccmM_signal) PIRSF037250_signal,countif(length_architecture_review) length_review,countif(dyad_observed='DR') DR,countif(transferase_alert) competitor,countif(hmm_coverage<.6) short_primary_span from a where v2_extended group by all order by all""",'architecture_summary.tsv')
dump(c,"""select aa_sha256,model,ali_from,ali_to,env_from,env_to,sequence_score,domain_score,ligand_observed,dyad_observed from """+tsv(S/'coverage_and_ligand_domains.tsv')+""" where model in ('PF00484','PF20686') and aa_sha256 in (select aa_sha256 from a where beta_domains>1) order by aa_sha256,ali_from::int""",'beta_multidomain.tsv')
# Alignments were clipped to the HMM envelope. The flank proxy is only a flag, not a cleavage site prediction.
kept={h:(l,r,n,v) for h,l,r,n,v in e("select distinct aa_sha256,env_from,env_to,aa_len,decision from a where v1_class='alpha' and partial='00'").fetchall()}
def scan():
 for k,s in fasta(S/'coverage_pass_AA.faa'):
  if k not in kept:continue
  l,r,n,dc=kept[k];assert len(s)==n and sha(s)==k
  left=s[:min(l-1,40)];mx=max([sum(t in 'AILMFWVY' for t in left[i:i+15])for i in range(len(left)-14)]or[0])
  yield dict(aa_sha256=k,decision=dc,domain_length=r-l+1,n_flank=l-1,c_flank=n-r,hydrophobic_count_best15=mx,n_flank_signal_like=int(mx>=11),flank_over120=int(n-r+l-1>120))
tab('alpha_architecture.tsv',scan())
dump(c,"""select lane,case when decision='core_retained' then 'core' else decision end tier, count(*) loci, countif(register_flag=1) original_shift,countif(ps00162>0) prosite_domain,countif(cog_alpha) COG3338, countif(n_flank_signal_like=1) signal_like, countif(flank_over120=1) long_flanks from a join read_csv_auto('alpha_architecture.tsv',delim='\t') using(aa_sha256,decision) where v1_class='alpha' and partial='00' group by all""",'alpha_diagnostics.tsv')
# Read back pairwise consensus and quantify unobserved receptor-specific effects without looking at unknown neighbor families.
dump(c,"""select v1_strict,n_concordant,count(*) loci,count(distinct aa_sha256) proteins,count(distinct mag_key) MAGs,countif(ccmM_signal) CcmM_profile,countif(transferase_alert) competitor from a where gamma_dual group by all order by all""",'gamma_structural_support.tsv')
dump(c,"""select lane,model,v1_strict,v2_core,v2_inclusive,v2_extended,decision,count(*) loci,count(distinct aa_sha256) AA,count(distinct mag_key) MAGs,countif(r70) rep70,countif(r90) rep90,countif(full_window and r70) full70,countif(full_window and r90) full90 from a where v2_extended or v1_strict group by all order by all""",'class_decisions.tsv')
print('reconciled')

