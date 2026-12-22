from features import *
c=db(6);e=c.execute
c.execute("create view decisions as select * from 'deliverables/anchor_decisions.parquet'")
e("create view f as select * from 'features.parquet'")
old=O/'s3_families'
gkeys=set(k for k, in e("select distinct aa_sha256 from decisions where lane='gamma' and site_ok and within_both and partial='00'").fetchall())
assert gkeys
checked=set(k for k, in e(f"select distinct aa_sha256 from '{old}/neighbor_unique_AA.parquet' semi join (select aa_sha256 from f where lane='gamma') using(aa_sha256)").fetchall())
sq={**dict(fasta('controls/all.faa')),**dict(fasta('controls/supplement.faa'))}
seqg={k:s for p in [V2/'gamma_selected.faa',B/'gamma/more.faa'] for k,s in fasta(p) if k in gkeys}
assert set(seqg)==gkeys
if not Path('gamma/scaffold_markers.tsv').exists():
 pending={k:s for k,s in seqg.items()if k not in checked}
 legacy=collections.defaultdict(set)
 for k,l in e(f"select aa_sha256,accession from '{old}/AA_profile_hits.parquet' where accession in ('PF00101','NF053794')").fetchall():
  if k in gkeys:legacy[k].add(l)
 fas('gamma/scaffold_pending.faa',pending)
 for r in json.load(open(O/'tools/known_marker_profiles/PROFILE_DEFINITIONS.json'))['models']:
  if r['accession']not in ('PF00101','NF053794'):continue
  dest=Path('gamma')/(r['accession']+'.dom')
  if not dest.exists():subprocess.run(['__CA_ENVIRONMENTS__/annot-test/bin/hmmsearch','--cpu','4','--noali','--cut_'+r['native_cutoff'].lower(),'--domtblout',dest,'-o',dest.with_suffix('.log'),r['path'],'gamma/scaffold_pending.faa'],check=True)
  for line in dest.read_text().splitlines():
   if line.startswith('#'):continue
   legacy[line.split()[0]].add(r['accession'])
 tab('gamma/scaffold_markers.tsv',[dict(aa_sha256=k,small='PF00101'in legacy[k],ccmm='NF053794'in legacy[k],reused=k in checked)for k in sorted(gkeys)])
 print('screened',len(pending),'reused',len(gkeys&checked),'markers',sum(bool(v)for v in legacy.values()),flush=True)
c.close()
def challenge(u):
 k,s=u
 more=[pair(s,sq[j])for j in alt]
 return [k,*[v for z in more for v in z[:4]]]
for l,alt in [('gamma',['PhaCA','NcoCA','YrdA']),('beta',['cah6','Co_betaCA','At_betaCA1_Dreyer_native_core'])]:
 p=Path(l)/'external_scores.tsv'
 if p.exists():continue
 sel=seqg if l=='gamma'else dict(fasta('beta/selected.faa'))
 with multiprocessing.get_context('fork').Pool(24)as pool,open(p.with_suffix('.part'),'w')as z:
  w=csv.writer(z,delimiter='\t',lineterminator='\n');w.writerow(['aa_sha256']+[n+'_'+j for n in alt for j in ('id','cov','span','score')])
  w.writerows(pool.imap(challenge,sel.items(),chunksize=150))
 os.replace(p.with_suffix('.part'),p);print(l,len(sel),now(),flush=True)
put('ADJUDICATION_INPUT.json',dict(utc=now(),description='Additional control transport sensitivity only. Distinct from the prelocked comparative panel. Explicit CcmM or RbcS-like fusion detected in same ORF is reported separately.'))

