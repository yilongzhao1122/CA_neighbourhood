from base import *
import shutil
d=J/'delivery';c=db(12);e=c.execute;e("set memory_limit='24GiB'")
e("create view a as from 'delivery/anchors.parquet'")
dump(c,"""select a.*replace(coalesce(a.CA_subgroup,s.canonical) as CA_subgroup),a.CA_subgroup as inherited_subgroup,coalesce(n.exact_training_AA,false) as exact_project_training_hash,case when a.CA_class in ('iota_LCIP','iota_MICAH') then 'COG4875 and COG4337 separate, no ion assignment' when a.CA_class in ('DabA','CupAB')then 'complex center only'else 'MAG activity not assayed'end evidence_scope from a left join 'subgroups/assignments.parquet's using(CA_class,aa_sha256) left join (select distinct training_sequence_sha256 aa_sha256,true as exact_training_AA from """+tsv(A/'project_HMM_training_members_v2/project_HMM_training_member_registry.tsv')+""")n using(aa_sha256)""",'delivery/anchors_v31.parquet')
e("create view z as from 'delivery/anchors_v31.parquet'")
assert e("select count(*),count(distinct query_id),countif(CA_subgroup is null),countif(strict_deconflicted)from z").fetchone()==(149664,149664,0,100309)
assert not e("select *from 'results/complete_pairs.parquet'm join z using(query_id)where z.CA_subgroup<>m.CA_subgroup limit 1").fetchone()
dump(c,"select *from z order by query_id",'delivery/anchors_v31.tsv')
dump(c,"select *from z where CA_class in ('iota_LCIP','HHQ')order by 1,2",'delivery/focus_v31.tsv')
dump(c,"""select w.*replace(coalesce(w.CA_subgroup,z.CA_subgroup)as CA_subgroup)from 'delivery/windows.parquet'w join z using(query_id)""",'delivery/windows_v31.parquet')
dump(c,"""select CA_class,analysis_layer,CA_subgroup,count(*)loci,count(distinct aa_sha256)aa,countif(r70)rep70,countif(r70 and full_window)full70,countif(r70 and paired)paired70,countif(comparable70)comparable70,countif(r90)rep90,countif(r90 and full_window)full90,countif(r90 and paired)paired90,countif(comparable90)comparable90 from z group by 1,2,3 order by 1,2,3""",'delivery/subgroups.tsv')
dump(c,"""select *from 'results/eta_sites.parquet'where review<>'other'""",'delivery/hhq109.tsv')
dump(c,"""select k.* from 'results/iota_domains.parquet'k semi join (select query_id from z where CA_class='iota_LCIP')using(query_id)""",'delivery/lcip_details.tsv')
dump(c,"""select b.*from 'delivery/domains.parquet'b semi join (select query_id from z where CA_class in ('HHQ','iota_LCIP'))using(query_id)""",'delivery/focus_domains.tsv')
dump(c,"""select *from 'delivery/domains.parquet'where origin='eta_profiles'and cov>=.6""",'delivery/eta_covered.tsv')
# preserve both coordinate systems and all conflicting votes
g={}
for lane in ['theta_LCIB','zeta']:
 for x in rows(B/lane/'comparisons.tsv'):g[lane,x['aa_sha256']]=x['geometry']
dets=[]
def decode(s):return json.loads(next(csv.reader([s],delimiter='\t'))[0])
for x in e("select query_id,lane,aa_sha256,dom,aa_from,aa_to,positions,v3_mapped,v3_conflict,v3_sites,tie,chc_groups from 'results/chc_domains.parquet' order by 2,1,4").fetchall():
 id,lane,h,dom,a,b,mp,old,conf,oldsites,tie,ng=x
 votes={k:([p+int(a)-1 if p else 0 for p in sites],s) for k,(sites,s)in decode(mp).items()}
 cnt=collections.Counter(','.join(map(str,v))for v,s in votes.values()if s=='CHC');groups=[v for v,n in cnt.items()if n>=2]
 assert len(groups)==int(ng)
 reason='agreement_no_two_votes'
 if old and not groups:reason='cooptimal_alignment_or_truncation' if tie else 'fewer_than_two_comparable_template_votes' if len(votes)<2 else 'domain_boundary_or_position_discordance'
 if groups:reason='same_coordinates'if oldsites in groups else 'domain_only_support'if not old else 'alternate_repeat_or_coordinate'
 dets.append(dict(query_id=id,lane=lane,sha=h,domain=dom,aa_from=a,aa_to=b,old_support=old,old_conflict=conf,old_sites=oldsites,old_geometry=g.get((lane,h)),new_support=len(groups)==1,new_sites='|'.join(groups),new_template_votes=json.dumps(votes,separators=(',',':')),ties=tie,reason=reason))
tab(d/'coordinates.tsv',dets)
# Match training sequence hashes without interpreting missing training provenance as absence.
registry=A/'project_HMM_training_members_v2/project_HMM_training_member_registry.tsv'
train=list(rows(registry));selected=[x for x in train if x['model_name'].startswith('iota4875')];assert len(selected)==59
tab(d/'training59.tsv',selected)
hashes=collections.defaultdict(set)
for r in train:
 for hh in [r['training_sequence_sha256'],r['upstream_raw_sequence_sha256']]:
  if hh:hashes[hh].add(r['model_name'])
refset={r['record']:r for r in rows(D/'reference_evidence.tsv')};pa={r['key']:r for r in rows(T/'parent_roles.tsv')}
records=[]
for path in sorted(J.glob('classify/*/references.tsv')):
 lane=path.parent.name
 for r in rows(path):
  k=r['record'];parent=r['parent'];meta=refset.get(k,{});label=pa.get(k,{})
  trainhs=hashes[r['domain_sha']]|hashes[r.get('full_sha','')]
  if k in ['PDB_3BOE','PDB_3UK8']:parent='CDCA1'
  if k=='UNP_B7FR29':parent='Pt43233 / PtLCIB3'
  if k=='CAref_CAS3':parent='F7VU04 / SMAC_03179'
  records.append(dict(panel=lane,leaf=r['leaf'],record=k,parent=label.get('parent',parent),role=r['clade'],domain_sha=r['domain_sha'],full_sha=r.get('full_sha'),first=r.get('domain_start'),last=r.get('domain_end'),offset=r.get('offset'),sites=r.get('indices'),letters=r.get('letters'),assay=r.get('activity'),study=meta.get('study',label.get('evidence')),origin=r.get('source',r.get('scope')),other_evidence=meta.get('locator',label.get('note')),training_exact_models=';'.join(sorted(trainhs)),exposure_limit='exact hash only; lack of match does not establish independence'))
tab(d/'references.tsv',records)
for orig,name in [(A3/'exposure.tsv','legacy_exposure'),(A3/'source_block_summary.tsv','source_blocks'),(T/'parent_roles.tsv','beta_parent'),(I/'eta_delta/models.tsv','eta_profiles'),(I/'franco_leaf_index.tsv','franco_index'),(A3/'metals.tsv','historic_metal_evidence')]:
 if orig.exists():shutil.copyfile(orig,d/(name+'.tsv'))
# Validation and index
dump(c,"""select a.query_id,a.aa_sha256,a.CA_class,a.analysis_layer,a.contig,a.cds_from,a.cds_to,a.strand,a.CA_subgroup,a.mag_key,a.genus,a.phylum,a.study_id,a.context_state,a.comparable70,a.comparable90 from z a order by 1""",'delivery/anchor_index.tsv')
dump(c,"""select matched_anchor_locus_id,max(center_query_id)filter(where is_anchor=1) as target_id,string_agg(center_query_id,',' order by window_id)filter(where is_anchor=0)controls,any_value(CA_class)CA_class,any_value(analysis_layer)analysis_layer,any_value(comparison)comparison,any_value(resolved)resolved,any_value(main70_5)main70_5,any_value(sensitivity90_5)sensitivity90_5 from 'results/complete_pairs.parquet' group by 1 order by 1""",'delivery/group_index.tsv')
print(collections.Counter((r['lane'],r['reason'])for r in dets))
put(d/'EVIDENCE.json',dict(utc=now(),rows=len(dets),ref_rows=len(records),training59=len(selected),distinct_training=len({x['training_sequence_sha256']for x in selected}),geometry_missing=sum(not r['old_geometry']for r in dets),anchors=e("select count(*),count(distinct query_id),countif(CA_subgroup is null),countif(strict_deconflicted)from z").fetchone()))

