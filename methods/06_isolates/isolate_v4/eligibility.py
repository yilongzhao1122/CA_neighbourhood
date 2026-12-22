from core import *
# the two domains are retrieved using Datasets, no pathogenic strain data are selected for assembly analysis
low={j['species']:j for j in read('inputs/scope_lookup.tsv')}
prior=load('inputs/prior.json')
clean=lambda s:re.sub(r'\s+',' ',str(s or '')).strip()
def present(s):
 return s and not re.search(r"^(?:n/?a|not (?:applicable|determined|available|collected|provided|recorded|specified|known)|none|unknown|missing|unavailable|unspecified|[.-]+|other|restricted access|not provided .*)$",clean(s),re.I)
def rx(s):return re.compile(s,re.I).search
env=rx(r'\b(?:plant nodules?|nodules?|root[- ]?nodules?|plant|roots?|leaf|leaves|woodland|grassland|agricultural field|rice field|legume|clover|plant endophyte|leguminous|soybean|sorghum|arboretum|vineyard|orchard|honeybee hive|iron ore mine|gold mine|copper mine|mine water|acid mine|oil[- ]production water|oil well|oil reservoir|alga[e]?|algal|microalga\w*|exorhizosphere|aquatic sediment|soil\w*|sands?|sandstone|permafrost|paddy|rhizo\w*|phyllosphere|peat\w*|compost\w*|sediment\w*|mud\w*|benthic|bentonite|mangrove\w*|spring\w*|stream\w*|river\w*|seawater|lake\w*|fresh\s*water|sea\b|ocean\w*|marine|brine\w*|saltern\w*|hypersaline|solar salt|salt mine|saltpan|salt pan|estuar\w*|tidal|intertidal|coastal|subsurface|hydrothermal|geothermal|deep[- ]sea|groundwater|underground water|wetlands?|reservoir|aquifer|pond\w*|salt marsh|marsh\w*|rock\w*|glacier\w*|glacial|snow|ice|tundra|desert\w*|karst|savanna|cave\w*|forest\w*|sedimentary|limestone|water column|water sample|oily water|oil field|oilfield|volcan\w*|coral reef|cyanobacterial mat|microbial mat|rocky|plant root|soil crust|root nodule\w*|rice roots?|mycorrhiz\w*|lichen\w*|moss|algal culture|diatom culture|seaweed|macroalga\w*|sponge surface|mining|mine drainage|basalt|coal|acid drainage|biocrust|antarctic|mudflat|seafloor|crustal|rainwater|rain water|atmospheric|outdoor air|aerosol\w*|air sample|dust|oceanic|springwater|lakewater|surf[ -]?water|irrigation water|littoral|field soil|estuary|sand dune|salt water|surface water|tideland|beach|rockpool|mangroves)\b')
industry=rx(r'\b(?:doenjang|baijiu|malt wort|wine|vinegar|dairy starter|starter culture|starter for|ferment\w*|bioreactor\w*|biogas|anaerobic digester|industrial|food production|silage|brewery|winery|dairy starter|koji|soy sauce|sourdough|kimchi|miso|sauerkraut|vinegar|cheese|yogu?rt|kefir|kombucha|bread dough|natto|tempeh|pickle\w*|rice wine|beer|white wine|red wine|biomass reactor|paper mill)\b')
risk=rx(r'\b(?:human\w*|homo sapiens|clinical\w*|patients?|pathogen\w*|nosocomial|medical|hospital\w*|patient-derived|diseas\w*|symptomatic|infection\w*|infected|inflamed|cancer|blood\w*|respiratory|ut[i]|oral cavity|buccal|mouth|sputum|skin|urinary|urine|pus|lung|vagina\w*|stool|fec\w*|faec\w*|intestinal|gut|sepsis|wound|abscess\w*|swab|dental|cystic fibrosis|bone marrow|clinical isolate|phytopath\w*|toxin\w*|toxic\b|toxicogenic|virulen\w*|lesion\w*|outbreak|diarrh\w*|saliva|veterinary|zoon\w*|tumou?r|colon|nasal|cattle|mouse|mice|poultry|swine|bovine|piglets?|pigs?|manure|sheep|goats?|chicken\w*|broiler\w*|pork|egg yolk|livestock|raw meat|dairy cow|raw milk|mouse|ragweed|blight\w*|wilt\w*|rotting tissue|root rot|necrotic|opportunistic|fish farm|aquaculture)\b')
mix=rx(r'\b(?:metagenom\w*|uncultur\w*|un-cultur\w*|metagenome[- ]assembled|environmental assembly|SAGs?|MAGs?|single[- ]cell|co[- ]?culture\w*|mixed[- ]?(?:culture|isolate|assembl\w*)|enrichment culture|consorti\w*|multiple strains?|non[- ]?cultivated|uncultivated|multi[- ]?isolate|amplicon|metagenomic bin)\b')
cult=rx(r'\b(?:pure culture|axenic|monoclonal culture|culture collection|cell culture|bacterial culture|cultured isolate|isolated (?:and|from|in|by|using|on)|isolates? (?:of |cultured |obtained |derived )?from|isolation (?:of (?:the |a |strain )?\S+ )?from|was cultured|was isolated|were isolated|was grown|grown in|grown on|cultivation of|cultivated (?:from|on|in)|single[- ]colony|colony[- ]purified|pure isolate|type strain of|deposited in|culture of|plated on|bacterial isolates?)\b')
collection=rx(r'\b(?:DSMZ?|ATCC|JCM|KCTC|KACC|NBRC|LMG|CIP|CCUG|CGMCC|CCTCC|CICC|NCTC|BCCM|CCRC|MTCC|BCRC|CBS|CCM|KEMB|VKM|PCC|UTEX|NIES|SAG\s*:|FACHB|BCC|RCAM|NCIMB|NRRL|IFO|HAMBI|MCCC|ACCC|UQM|CFBP|BCC|JCM|KMM|VTT|CENA|FERM|NCAIM|CIRM|DMSZ|KCCM|KCTC|NCCB|CCT|KCTC|NBIMCC|TISTR|IMET|CCBAU|CIP|CECT|CCALA|PCU|CCAP|INA|BKM|BacDive|BCCM)[ :_-]*[A-Z]{0,3}[ :_-]*[0-9]{2,}\w*')
unclear=rx(r'\b(sewage|waste\s*water|sewer|activated sludge|sludge|waste treatment|municipal|water treatment plant|waste disposal|barn|animal|wildlife|captive|feed|lab strain|laboratory strain|mutant|recombinant|engineered|transgenic|artificial construct|synthetic|biohazard|hospitalized|cell line|raw sewage|septic)\b')
def one(x,tax,pg,idx):
 i=x['assembly_info'];s=i.get('biosample',{});acc=x['accession'];org=x['organism'];taxname=clean(org.get('organism_name',''));spec=' '.join(taxname.split()[:2]).lower();lookup=low.get(spec)
 ann=x.get('annotation_info',{});stat=x.get('assembly_stats',{});proj=i.get('bioproject_accession','')
 bp=' | '.join(clean(b.get('title','')) for r in i.get('bioproject_lineage',[]) for b in r.get('bioprojects',[]))
 vals=collections.defaultdict(list)
 for z in s.get('attributes',[]):
  val=clean(z.get('value'))
  if present(val):vals[z['name'].lower().replace(' ','_').replace('-','_')].append(val)
 def get(*keys):return ' | '.join(dict.fromkeys(v for key in keys for v in vals.get(key,[])))
 title=clean(s.get('description',{}).get('title'));detail=clean(s.get('description',{}).get('comment'))
 if isinstance(s.get('description',{}).get('comment'),dict):detail=clean(s['description']['comment'].get('paragraphs',''))
 strain=get('strain') or clean(org.get('infraspecific_names',{}).get('strain'))
 if not present(strain):strain=''
 isol=get('isolate');cc=get('culture_collection','ref_biomaterial','culture_collection_number','strain_collection_number')
 src=get('isolation_source','isolate_source','isolation_source_of_host','source_of_isolation','habitat','sample_source','sample_material','sample_type_source','original_sample')
 loc=get('env_medium','env_broad_scale','env_local_scale','environmental_medium','environment_material','environment_biome','env_material','env_biome','env_feature')
 host=get('host','host_scientific_name','host_disease','host_health_state','host_common_name')
 typ=get('sample_type','investigation_type');pkg=s.get('package','')
 srcd=' | '.join([src,loc])
 desc=' | '.join([title,detail,bp,get('description','isolation_site','source','isolation','sample_title','note')])
 culture=get('isol_growth_condt','isolation_and_growth_condition','culture_medium','growth_medium','culture_conditions','growth_conditions','growth_medium_name','growth_medium_url','isolation_medium')
 type0=get('type_material');typeinfo=x.get('type_material',{}).get('type_label','')
 paired=x.get('paired_accession','')
 pr=next((k for k in (acc,paired) if k in prior),None)
 cur=i.get('assembly_level')=='Complete Genome' and i.get('assembly_status')=='current' and x.get('current_accession',acc)==acc
 text=' | '.join([pkg.replace('.',' '),typ,srcd,host,desc,taxname,cc,strain,isol,i.get('assembly_name',''),get('pathogenicity','pathovar','disease','source_type','host_body_site','host_tissue_sampled','isolation_type')])
 mixture=re.search('^(MISAG|MIMAG|MIMS|Metagenome)',pkg,re.I)or re.search(r'\bsing(?:le)?[-_ ]cell|single[- ]amplified|\b(meta|single)genome|uncultivable|coincubat|\bun[- ]cultivated|multispecies',text,re.I)or mix(text.replace('_',' ')) or any(k in vals for k in ['metagenome_source','metagenomic','single_cell_amplification']) or i.get('assembly_type')not in ('haploid','haploid-with-alt-loci')
 hazard=re.search(r'\b(?:probiotic\w*|mamma\w*|plant[- ]path\w*|opportunis\w*|toxigenic|symptom\w*|plant[- ]diseas\w*|rotted|rotting plant|orchitis|epidemic|OneHealthEnteric|gall\b|scab|canker|barnyard|rumen|sick|outbreaks|diagnostic|urinal|pharyn\w*|keratitis|dentist|periodont\w*|splenic|intravenous|endocarditis|pus|pneumonia|clinical|biopsy|carcass|cecal|caecal|hiv|dysentery|septicemia|bacteremia|mucosa\w*|sputum|placenta|sars|body site|H[.] sapiens|naso\w*|skin|mastitis|raw meat|animal feed|livestock|pathovar|anorectal)\b',text.replace('_',' '),re.I)or risk(text.replace('_',' ')) or re.search(r'^Pathogen',pkg,re.I)
 uncleartext=unclear(text.replace('_',' ')) or re.search(r'\b(?:duck\w*|dairy farm|flounder|seabass|gill\w*|insect\w*|tick|host animal|supplement|squid|coral\w*|sponge\w*|zooplankton|intestin\w*|freshwater fish|seabream|jellyfish|urchins?|tunicate\w*|anemone|fauna|oysters?|mussel\w*|turtle|shellfish|mammals?|invertebrate|alimentary|domestic|bovine|worm\w*|gut|hatchery|shrimp pond|shrimp farm|fish pond|tap water|kitchen|urinal|bathroom|dog|spider|cockroach|nematode\w*|mosquito\w*|marine snail|rotifer|facility environment|water supply|greenhouse gas reactor|built environment|gnotobiotic|indoor\w*|sewerage|landfill|garbage|refuse|dump\w*|pesticide factory)\b',text,re.I)
 if re.search('host-associated|symbiont-associated',pkg,re.I)and not re.search(r'rhizospher|root|plant|alga|legume|nodule|leaf',srcd,re.I):uncleartext=True
 if re.search(r'\b(?:fish|shrimp|prawn|milk)\b',srcd,re.I)and not industry(srcd):uncleartext=True
 codes=collection(' '.join([strain,isol,cc]));proof=cult(' '.join([typ,src,desc,type0]))
 cult_evidence='prior_review' if pr else 'registered_collection' if codes else 'type_material' if typeinfo in ('TYPE_MATERIAL','TYPE_MATERIAL_NEOTYPE','TYPE_MATERIAL_LECTOTYPE','TYPE_MATERIAL_REFERENCE') and strain else 'MIGS_cultured' if pkg.startswith('MIGS.ba.') else 'pure_cultivation' if re.search('^(?:culture|cultured|cultivated|pure strain|pure bacterial culture|single colony|pure isolate|isolate culture|bacterial culture|pure cell culture|pure isolate culture)$',typ,re.I) else 'cultivation_conditions' if culture and not re.search(r'none|not |unknown|^no$|^yes$|missing',culture,re.I) else 'isolation_or_culture_record' if proof else 'unresolved'
 if not (strain or isol or cc or pr):cult_evidence='unresolved_identity'
 if cult_evidence=='isolation_or_culture_record' and not cult(' '.join([typ,src,title,detail,type0,get('description','isolation_site','source','isolation','sample_title','note')])):cult_evidence='unresolved_study_only'
 if mixture:cult_evidence='nonisolate_or_conflict'
 hsource=env(srcd)or industry(srcd)
 # Supplement a missing isolation_source only with sample-specific text, never just a study title.
 bio_text=' '.join([title,detail,get('isolation_site','isolation','sample_title','description')])
 if not hsource and not src and (cult(bio_text)or re.search('sample (?:of|from)',bio_text,re.I)):hsource=env(bio_text)or industry(bio_text)
 if pr and not hsource:hsource=True
 source='prior_review' if pr else 'environment' if hsource and env(srcd) else 'industrial' if hsource and industry(srcd) else 'sample_text'if hsource else 'missing'
 if hazard:source='excluded_or_conflicting'
 elif uncleartext:source='ambiguous_source'
 if host and not hazard and not pr and not re.search('^(free[- ]living|not associated|environment|no host|no|none|not host.associated|soil|seawater|water|abiotic)$',host,re.I):
  if not re.search(r'(rhizo|root|plant|alga|diatom|lichen|phyllo|rice|pea |nodule|moss|seaweed|leaf|leaves|clover|legume)',srcd,re.I):source='host_associated_pending'
 if str(s.get('status',{}).get('status','live')).lower()not in ['live','public']:source='biosample_not_live'
 safe='prior_review' if pr else 'TRBA466_RG1_clear' if lookup else 'unresolved'
 if not cur:decision='not_current'
 elif mixture:decision='pending_prior_single_cell_conflict' if pr else 'excluded_nonisolate_or_mix'
 elif hazard:decision='excluded_or_conflict'
 elif source in ('missing','ambiguous_source','host_associated_pending','biosample_not_live'):decision='pending_source'
 elif not s.get('accession')or cult_evidence.startswith('unresolved'):decision='pending_culture'
 elif safe=='unresolved':decision='pending_scope'
 else:decision='eligible'
 return dict(domain=tax,accession=acc,paired=paired,current=int(cur),biosample=s.get('accession',''),project=proj,taxid=org.get('tax_id'),organism=taxname,species=spec,genus=spec.split()[0] if spec else '',strain=strain,isolate=isol,collection=cc,source_value=src,medium=loc,host=host,package=pkg,sample_type=typ,assembly=i.get('assembly_name'),release=i.get('release_date'),status=i.get('assembly_status'),division=i.get('assembly_type'),length=stat.get('total_sequence_length'),scaffolds=stat.get('number_of_scaffolds'),chromosomes=stat.get('total_number_of_chromosomes'),annotation=ann.get('name'),annotation_date=ann.get('release_date'),protein_coding=ann.get('stats',{}).get('gene_counts',{}).get('protein_coding'),sample_title=title,scope=safe,scope_id=lookup['rg1row']if lookup else '',source_match=clean(hsource[0] if hsource and hsource!=True else "prior" if pr else ""),culture_medium=culture,type_evidence=clean(typeinfo),source_call=source,culture_call=cult_evidence,proof=clean((codes or proof)[0]if codes or proof else typeinfo or culture)[:190],risk_flag=bool(hazard),old=pr or '',decision=decision,page=pg,idx=idx,assembly_level=i.get('assembly_level'),paired_status=i.get('paired_assembly',{}).get('status',''),review_url='https://www.ncbi.nlm.nih.gov/datasets/genome/'+acc+'/')
def materialize(item):
 t,p=item;out=Path('meta/parsed_v2')/str(t)/(p.stem+'.tsv.gz')
 if not out.exists():
  raw=json.load(gzip.open(p));write(out,(one(x,t,p.name,k)for k,x in enumerate(raw['reports'])))
 return out
def build(mode):
 import concurrent.futures as futures
 files=[(t,p)for t in (2157,2)for p in sorted(Path('meta',str(t)).glob('*.json.gz'))]
 if mode=='full':
  assert all(load(Path('meta',str(t),'DONE.json'))['total']>0 for t in (2157,2))
  checks={x['file']:x['sha256'] for x in map(json.loads,open('meta/requests.jsonl'))}
  for t,p in files:assert sha(p)==checks[str(p)]
 with futures.ProcessPoolExecutor(max_workers=6)as ex:paths=list(ex.map(materialize,files))
 raw={};active={};out=[];seen=set()
 for p in paths:
  for x in read(p):
   acc=x['accession'];assert acc not in raw,acc
   raw[acc]=x
   if x['current']=='1':active[acc]=x
 if mode=='full':assert len(raw)==sum(load(Path('meta',str(t),'DONE.json'))['total'] for t in (2157,2))
 for a,v in active.items():
  if a in seen:continue
  paired=v['paired'];pair=active.get(paired)
  if pair and pair['paired']!=a:pair=None;v['decision']='pending_asymmetric_pair'
  items=[v]+([pair]if pair else[])
  chosen=max(items,key=lambda r:(int(r['protein_coding']or 0)>0,r['accession'].startswith('GCF')))
  seen.update(r['accession'] for r in items)
  reason=chosen['decision']
  conflict=pair and (v['biosample']!=pair['biosample'] or len({j['decision']for j in items})>1)
  if conflict and any(j['decision']=='eligible' for j in items):reason='pending_pair_disagreement'
  if not pair and paired and chosen['paired_status']=='current'and paired not in raw:reason='pending_incomplete_pair'if reason=='eligible'else reason
  out.append(dict(**{**chosen,'decision':reason},pair_count=len(items),paired_in_scope=int(pair is not None),assembly_choice='prefer_annotated_then_RefSeq',request=chosen['accession']))
 assert sum(r['pair_count']for r in out)==len(active)
 good=[a for a in out if a['decision']=='eligible']
 top=Path('inventory_v2' if mode=='full'else 'qc/pre');top.mkdir(parents=True,exist_ok=True)
 write(top/'eligible.tsv',good)
 if mode=='full':
  write(top/'raw.tsv.gz',raw.values());write(top/'assembly_inventory.tsv.gz',out)
  write(top/'not_current.tsv',({k:v[k]for k in ('accession','paired','status','page','idx')}for v in raw.values()if v['current']=='0'))
  write(top/'outstanding.tsv.gz',({k:r[k]for k in ['accession','paired','biosample','project','decision','culture_call','source_call','scope','page','idx']}for r in out if r['decision']!='eligible'))
 j=dict(utc=now(),mode=mode,raw=len(raw),current=len(active),dedup=len(out),paired=len(active)-len(out),pages=len(paths),disposition=collections.Counter(i['decision']for i in out),domains=collections.Counter(i['domain']for i in good),culture=collections.Counter(i['culture_call']for i in good),source=collections.Counter(i['source_call']for i in good),old=collections.Counter(i['decision']for i in out if i['old']),bases=sum(int(i['length']or 0)for i in good),protein=sum(int(i['protein_coding']or 0)for i in good),no_annotation=sum(not int(i['protein_coding']or 0)for i in good),accessions=collections.Counter(i['accession'][:3]for i in good))
 print(j);put(top/'SUMMARY.json',j)
if __name__=='__main__':build(sys.argv[1])
