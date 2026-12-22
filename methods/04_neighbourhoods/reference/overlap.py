"""Audit and deterministic non-overlap subset of already matched 70/5 groups. Does not access family labels."""
from collections import defaultdict
import argparse
import csv
import gzip
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from preflight import write, rows, yes, require, CODES, HERE

def rank(*values):
    return sha256('|'.join(('CAv4.1',*values)).encode()).hexdigest()

def conflicts(a,b):
    return a[0]==b[0] and abs(a[1]-b[1])<=20

def main():
    cli=argparse.ArgumentParser()
    cli.add_argument('--windows',type=Path,required=True)
    cli.add_argument('--baseline',type=Path,required=True)
    args=cli.parse_args()
    d=args.baseline
    expected=next(r['sha256'] for r in rows(HERE/'inputs/v31_checksums.tsv') if r['path']=='delivery/window_index.tsv')
    require(sha256(args.windows.read_bytes()).hexdigest()==expected,'Wrong window export')
    with gzip.open(d/'paired70.tsv.gz','rt',encoding='utf-8') as f:
        groups = {r['matched_anchor_locus_id']:r for r in csv.DictReader(f,delimiter='\t')}
    bygroup=defaultdict(dict)
    for r in rows(args.windows):
        gid=r['matched_anchor_locus_id']
        if gid not in groups:
            continue
        g=groups[gid]
        require(yes(r['paired']) and yes(r['full_window']) and yes(r['main70_5']),gid)
        require(g['mag_key']==r['mag_key'] and g['CA_class']==r['CA_class'],gid)
        q=r['center_query_id']
        require(yes(r['is_anchor'])==(q==g['target_id']) and q not in bygroup[gid],q)
        bygroup[gid][q]=(r['contig'],int(r['center_ord']))
    per_mag=defaultdict(list)
    for gid,g in groups.items():
        per_mag[(g['CA_class'],g['mag_key'])].append(gid)
    primary={min(ids,key=lambda x:rank('group',x)) for ids in per_mag.values()}
    result=[]
    for gid,g in sorted(groups.items()):
        centers=bygroup[gid]
        q=g['target_id']
        c=g['controls'].split(',')
        require(set(c+[q])==set(centers) and len(centers)==6,gid)
        require(not any(conflicts(centers[q],centers[z]) for z in c),gid)
        ds=[abs(centers[i][1]-centers[j][1]) for i,j in combinations(c,2) if centers[i][0]==centers[j][0]]
        # maximum-cardinality disjoint set among all six; no label used in selection
        possible=[]
        for size in range(6,1,-1):
            possible=[s for s in combinations(sorted(centers),size) if not any(conflicts(centers[i],centers[j]) for i,j in combinations(s,2))]
            if possible:
                break
        chosen=min(possible,key=lambda s:rank('subset',*s))
        require(q in chosen,gid)
        result.append(dict(group=gid,target=q,code=g['CA_class'],MAG=g['mag_key'],legacy70=g['legacy_comparable'],
            overlapping_pairs=sum(x<=20 for x in ds),min_distance=min(ds,default=''),one_per_class_MAG=int(gid in primary),
            retained_m=len(chosen)-1,retained_controls=','.join(z for z in chosen if z!=q)))
    summary=[]
    for code in list(CODES)+['all']:
        a=[r for r in result if code=='all' or r['code']==code]
        old=[r for r in a if yes(r['legacy70'])]
        prim=[r for r in a if r['one_per_class_MAG']]
        summary.append(dict(code=code,groups=len(a),overlap_groups=sum(r['overlapping_pairs']>0 for r in a),
             same_contig_neighbor_distance_le5=sum(r['min_distance']!='' and r['min_distance']<=5 for r in a),
             legacy70=len(old),legacy_overlap=sum(r['overlapping_pairs']>0 for r in old),
             one_per_class_MAG=len(prim),retained_controls=sum(r['retained_m'] for r in prim),
             **{f'kept_{k}':sum(r['retained_m']==k for r in prim) for k in range(1,6)}))
    for filename in ['overlap.tsv','design70.tsv.gz']:
        require(not (d/filename).exists(),'Output exists. Choose a fresh directory.')
    write(d/'overlap.tsv',summary)
    write(d/'design70.tsv.gz',result)
    print(summary[-1])

if __name__=='__main__':
    main()
