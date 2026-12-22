"""Post hoc, descriptive replay of a historical family only. No new discovery p-values."""
import csv
import gzip
from collections import defaultdict
from pathlib import Path
import argparse
from preflight import HERE,rows,yes,write,require

def readgz(path):
    with gzip.open(path,'rt',encoding='utf-8') as f:
        return list(csv.DictReader(f,delimiter='\t'))

def main():
    cli=argparse.ArgumentParser()
    cli.add_argument('--baseline',type=Path,required=True)
    d=cli.parse_args().baseline
    original={r['target_id']:r for r in readgz(d/'paired70.tsv.gz')}
    design=readgz(d/'design70.tsv.gz')
    hits=defaultdict(set)
    for r in rows(HERE/'history/v31_bestrophin_cross.tsv'):
        require(r['fid']=='ec53a9947218','unexpected family')
        gid=r['window_id'].rsplit(':',1)[0]
        q=gid.split(':')[-1]
        require(original[q]['CA_class']==r['stratum_value'] and yes(original[q]['legacy_comparable']),gid)
        h=r['center_query_id']
        require((r['is_anchor']=='1' and h==q) or (r['is_anchor']=='0' and h in original[q]['controls'].split(',')),gid)
        hits[gid,h,'presence'].add(r['query_id'])
        if int(r['relative_ORF'])==-1 and int(r['same_strand'])==1 and int(r['center_gap_bp'])<100:
            hits[gid,h,'minus1_same_lt100'].add(r['query_id'])
    results=[]
    for code in ('alpha','beta','theta_LCIB'):
        for metric in ('presence','minus1_same_lt100'):
            for arm in ('legacy_1to5','disjoint','disjoint_one_per_class_MAG'):
                aa=[]
                bb=[]
                for r in design:
                    if r['code']!=code or not yes(r['legacy70']):
                        continue
                    if arm.endswith('MAG') and not yes(r['one_per_class_MAG']):
                        continue
                    q=r['target']
                    aa.append(hits[r['group'],q,metric])
                    controls=original[q]['controls'] if arm=='legacy_1to5' else r['retained_controls']
                    bb.extend(hits[r['group'],b,metric] for b in controls.split(','))
                results.append(dict(code=code,metric=metric,design=arm,targets=len(aa),target_positive=sum(map(bool,aa)),
                    target_loci=len(set().union(*aa)),background=len(bb),background_positive=sum(map(bool,bb)),
                    background_loci=len(set().union(*bb))))
    require(not (d/'example.tsv').exists(),'choose a fresh directory')
    write(d/'example.tsv',results)
if __name__=='__main__':
    main()
