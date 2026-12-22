"""Offline v3.1 index audit. No database writes. Python >=3.9, standard library only."""
import argparse
import csv
import gzip
import hashlib
import io
import json
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
CODES = {'alpha':'α-CA','beta':'β-CA','gamma':'γ-CA','delta':'δ-CA 样',
         'zeta':'ζ-CA 样','HHQ':'η-CA 样（HHQ 位点型）','theta_LCIB':'θ-CA / LCIB 样',
         'iota_MICAH':'ι-CA 样（MICAH）','iota_LCIP':'ι-CA 样（LCIP63）'}
SOURCE = {k:('strict_CA' if k in ('alpha','beta','gamma') else 'special') for k in CODES}

def rows(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        yield from csv.DictReader(f, delimiter='\t')

def write(path, items):
    items = iter(items)
    first = next(items)
    with path.open('wb') as raw:
        out = gzip.GzipFile(filename='',fileobj=raw,mode='wb',mtime=0) if path.suffix=='.gz' else raw
        with io.TextIOWrapper(out,encoding='utf-8',newline='') as text:
            w = csv.DictWriter(text,fieldnames=list(first),delimiter='\t',lineterminator='\n')
            w.writeheader()
            w.writerow(first)
            w.writerows(items)

def yes(value):
    if value not in ('1','0','true','false','True','False'):
        raise ValueError('Unexpected boolean '+str(value))
    return value.lower() in ('1','true')

def require(ok, msg):
    if not ok:
        raise ValueError(msg)

def validate_files(root, deep):
    for r in rows(HERE/'inputs/v31_checksums.tsv'):
        path = root/r['path']
        if not deep and path.name not in ('anchor_index.tsv','group_index.tsv','hhq109.tsv'):
            continue
        require(path.stat().st_size==int(r['bytes']),f'Size mismatch: {path}')
        h = hashlib.sha256()
        with path.open('rb') as f:
            for chunk in iter(lambda:f.read(4*1024*1024),b''):
                h.update(chunk)
        require(h.hexdigest()==r['sha256'],f'Hash mismatch: {path}')

def main():
    cli = argparse.ArgumentParser()
    cli.add_argument('--v31-root',type=Path,required=True)
    cli.add_argument('--out',type=Path,required=True)
    cli.add_argument('--deep',action='store_true',help='also hash server-side Parquet and provenance files')
    args = cli.parse_args()
    src = args.v31_root.resolve()
    dest = args.out.resolve()
    require(dest!=src and src not in dest.parents,'Choose a new output directory outside v3.1')
    validate_files(src,args.deep)
    dest.mkdir(parents=True,exist_ok=False)
    d = src/'delivery'
    registry = list(rows(d/'anchor_index.tsv'))
    a = {r['query_id']:r for r in registry if SOURCE.get(r['CA_class'])==r['analysis_layer']}
    require(len(registry)==len({r['query_id'] for r in registry})==149664,'Unexpected v3.1 index')
    require(len(a)==110679,'Unexpected class selection')
    del registry
    allpairs = list(rows(d/'group_index.tsv'))
    require(len(allpairs)==len({g['target_id'] for g in allpairs})==31282,'Check 1:5 groups')
    pairs = {g['target_id']:g for g in allpairs if g['target_id'] in a and yes(g['main70_5'])}
    bg = Counter()
    for q,g in pairs.items():
        controls = g['controls'].split(',')
        r = a[q]
        require(g['CA_class']==r['CA_class'] and g['analysis_layer']==r['analysis_layer'],q)
        require(len(set(controls))==len(controls)==5 and q not in controls,q)
        require(all(z.startswith(r['mag_key']+'_') for z in controls),q)
        require(yes(g['resolved'])==yes(r['comparable70']),q)
        bg.update(controls)
    require(len(pairs)==23826 and sum(yes(r['comparable70']) for r in a.values())==21278,'Check 70/5')
    require(all(q in pairs for q in a if yes(a[q]['comparable70'])),'Lost group')
    hhq = list(rows(d/'hhq109.tsv'))
    hk = {r['query_id']:r for r in hhq if yes(r['HHQ_eligible'])}
    require(len(hhq)==109 and len(hk)==108 and set(hk)=={q for q,r in a.items() if r['CA_class']=='HHQ'},'HHQ input differs')
    eta = []
    for q,r in sorted(hk.items()):
        b = a[q]
        require(r['model_letters']=='HHQ' and int(r['matching_votes'])>=2 and not yes(r['position_conflict']),q)
        require(r['partial']=='00' and min(float(r['domain_score']),float(r['sequence_score']))>=27 and float(r['HMM_coverage'])>=0.60,q)
        require(all(b[k]==r[k] for k in ['mag_key','aa_sha256','cds_from','cds_to','contig','strand']),q)
        e = {k:b[k] for k in ['query_id','mag_key','contig','cds_from','cds_to','strand','aa_sha256','genus','phylum','study_id','context_state','comparable70','comparable90']}
        e['analysis_name'] = CODES['HHQ']
        for k in ['model_coords','model_letters','matching_votes','domain_score','sequence_score','HMM_coverage','full_window','r70','r90','stable','dedicated_calibrated','eta_accepted']:
            e[k] = r[k]
        e['paired70'] = int(q in pairs)
        e['controls70'] = pairs[q]['controls'] if q in pairs else ''
        eta.append(e)
    write(dest/'eta_HHQ108.tsv',eta)
    write(dest/'eta_HHQ24_matched.tsv',(e for e in eta if e['paired70']))
    write(dest/'eta_HHQ15_legacy.tsv',(e for e in eta if yes(e['comparable70'])))
    write(dest/'locus_index.tsv.gz',({k:r[k] for k in ['query_id','mag_key','aa_sha256','contig','cds_from','cds_to','strand','CA_class','CA_subgroup','context_state','comparable70','comparable90']} for q,r in sorted(a.items())))
    write(dest/'paired70.tsv.gz',(dict(target_id=q,CA_class=g['CA_class'],matched_anchor_locus_id=g['matched_anchor_locus_id'],controls=g['controls'],legacy_comparable=g['resolved'],mag_key=a[q]['mag_key'],genus=a[q]['genus'],phylum=a[q]['phylum'],study_id=a[q]['study_id']) for q,g in sorted(pairs.items())))
    summary = []
    for k in list(CODES)+['all']:
        loc = [q for q,r in a.items() if k=='all' or r['CA_class']==k]
        matched = [q for q in loc if q in pairs]
        old = [q for q in matched if yes(a[q]['comparable70'])]
        summary.append(dict(code=k,label=CODES.get(k,'全部选定位点'),all_loci=len(loc),distinct_AA=len({a[q]['aa_sha256'] for q in loc}),
                            paired70=len(matched),paired70_MAGs=len({a[q]['mag_key'] for q in matched}),legacy70=len(old),
                            legacy70_MAGs=len({a[q]['mag_key'] for q in old}),paired_extra=len(matched)-len(old),legacy90=sum(yes(a[q]['comparable90']) for q in loc)))
    write(dest/'coverage.tsv',summary)
    stats = dict(summary[-1],background_rows=sum(bg.values()),distinct_background_ids=len(bg),reused_background_ids=sum(n>1 for n in bg.values()),
                 max_reuse=max(bg.values()),eligible_HHQ=len(hk),HHQ_paired70=sum(e['paired70'] for e in eta),
                 HHQ_old70=sum(yes(e['comparable70']) for e in eta),placement_counts=dict(Counter(e['stable'] for e in eta)),eta_accepted=sum(yes(e['eta_accepted']) for e in eta))
    (dest/'audit.json').write_text(json.dumps(stats,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(stats,ensure_ascii=False))

if __name__=='__main__':
    main()
