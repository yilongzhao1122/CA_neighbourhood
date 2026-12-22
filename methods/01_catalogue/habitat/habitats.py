"""Read only registration identifiers and recorded isolation labels, joining them to map status."""
import zipfile
from pathlib import Path
import pandas as pd
def extract(archive,screen,out):
    with zipfile.ZipFile(archive) as z, z.open('01_full_scan/all_MAG_threshold_counts.tsv.gz') as member:
        keys=['mag_key','genome_id','study_id']
        t=pd.read_csv(member,sep='\t',compression='gzip',usecols=keys+['isolation_source','old_scope'],dtype=str,keep_default_na=False)
    v=pd.read_csv(screen,sep='\t',usecols=keys+['recommended','pair_id'])
    x=t.loc[t.old_scope.eq('include')].merge(v,on=keys,how='inner',validate='one_to_one')
    assert len(x)==len(v)==216744
    z=x.loc[x.study_id=='gtdb_legacy'].copy()
    assert len(z)==97808 and z.isolation_source.eq('').sum()==33370
    keep=['lake water','groundwater','marine water','marine hydrothermal vent','hypersaline soda lake sediment','permafrost active layer soil','acid mine drainage sediment']
    d=z.loc[z.isolation_source.isin(keep)].copy()
    d['mapped_pair']=d.pair_id.where(d.recommended)
    r=d.groupby('isolation_source').agg(MAGs=('mag_key','size'),mapped=('recommended','sum'),pairs=('mapped_pair','nunique'))
    assert r.loc['hypersaline soda lake sediment'].tolist()==[958,958,4]
    assert r.loc['marine hydrothermal vent'].tolist()==[1115,1115,39]
    r.to_csv(out)
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('archive',type=Path)
    p.add_argument('screen',type=Path)
    p.add_argument('out',type=Path)
    extract(**vars(p.parse_args()))
