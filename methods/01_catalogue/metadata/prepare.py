"""Optional preparation from the original four project archives. Clean inputs ship with this edition."""
from pathlib import Path
import sys, zipfile, io, json, hashlib
import pandas as pd
import numpy as np
root=Path(__file__).resolve().parents[1]
refs=root/'refs'
def load(file,suffix,cols=None):
    with zipfile.ZipFile(file) as z:
        names=[k for k in z.namelist() if k==suffix or k.endswith('/'+suffix)]
        assert len(names)==1,names
        gz=suffix.endswith('.gz')
        return pd.read_csv(io.BytesIO(z.read(names[0])),sep='\t' if gz else ',',compression='gzip' if gz else None,usecols=cols,low_memory=False)
def main(h,f,p,a):
    ids='mag_key genome_id'.split()
    fields='completeness contamination N50 contigs quality_70_5 quality_90_5 representative_main70_5 representative_sensitivity90_5 needs_RNA rRNA_5S_copies rRNA_16S_copies rRNA_23S_copies'.split()
    screen=load(h,'refs/screen.tsv.gz',ids+fields)
    pd.testing.assert_frame_equal(screen,load(f,'refs/screen.tsv.gz',ids+fields))
    data=load(h,'tables/habitat_by_genome.tsv.gz',ids+'group mode grid_id grid_lat grid_lon mapped habitat4 decision without_soil_study'.split())
    x=screen.merge(data,on=ids,validate='1:1')
    assert len(x)==len(screen)==len(data)==216744 and x.mag_key.is_unique
    x['id']=np.arange(1,len(x)+1)
    orig=load(p,'refs/genomes.tsv.gz')
    same=['id']+fields+'group mode grid_id grid_lat grid_lon mapped'.split()
    pd.testing.assert_frame_equal(x[same],orig[same],check_dtype=False)
    x['jitter']=x.mag_key.map(load(h,'tables/d_habitat_points.csv').set_index('mag_key').jitter)
    np.testing.assert_allclose(x.jitter,orig.jitter,equal_nan=True)
    x['R226_domain']=orig.domain.where(orig.group=='GTDB')
    x['R226_phylum']=orig.phylum.where(orig.group=='GTDB')
    assert x.R226_domain.notna().sum()==97808
    x['ikey']=orig.ikey
    grid=x[x.mapped].groupby(['grid_id','grid_lat','grid_lon','habitat4']).size().unstack(fill_value=0)
    ref=load(h,'tables/a_habitat_fine.csv').set_index(['grid_id','grid_lat','grid_lon'])
    assert len(ref)==len(grid)==2886
    pd.testing.assert_frame_equal(ref.loc[grid.index,grid.columns],grid,check_names=False,check_dtype=False)
    keys='query_id mag_key aa_sha256 CA_class CA_subgroup'.split()
    def ordered(t):return t[keys].sort_values('query_id').reset_index(drop=True)
    guide=load(a,'Reader/s6/guide/all_loci.tsv.gz',keys+['full_window','paired70','main70'])
    loc=load(f,'refs/cluster_keys.tsv.gz')
    pd.testing.assert_frame_equal(ordered(loc),ordered(guide))
    pd.testing.assert_frame_equal(ordered(loc[loc.CA_class.isin(['alpha','beta','gamma'])]),ordered(load(h,'refs/cluster_keys.tsv.gz',keys)))
    flags=guide.set_index('query_id').loc[loc.query_id]
    for field in ['main70','full_window']:
        assert (loc[field].values==flags[field].values).all()
    loc['paired70']=flags.paired70.values
    loc['id']=loc.mag_key.map(x.set_index('mag_key').id)
    loc['aa']=pd.factorize(loc.aa_sha256,sort=True)[0]+1
    loc['PC']=loc.groupby(['CA_class','CA_subgroup'],sort=True).ngroup()+1
    cols='id CA_class PC aa'.split()
    pd.testing.assert_frame_equal(loc[cols],load(p,'refs/loci.tsv.gz')[cols])
    assert len(loc)==loc.query_id.nunique()==110679 and loc.id.notna().all()
    ds=load(a,'Reader/CA_context_v4/baseline/design70.tsv.gz')
    selected=ds[ds.one_per_class_MAG==1]
    assert set(selected.target)==set(loc.loc[loc.main70,'query_id']) and selected.retained_m.sum()==95208
    assert set(ds.target)==set(loc.loc[loc.paired70,'query_id'])
    for table,name in [(loc[cols+['query_id','full_window','paired70','main70']],'loci'),(x.drop(columns=['genome_id','group']),'genomes')]:
        table.to_csv(refs/(name+'.tsv.gz'),sep='\t',index=False,compression={'method':'gzip','mtime':0})
    # Recover the evidence tags used by the original audited classification.
    info=load(h,'tables/habitat_by_genome.tsv.gz',['mag_key','biosample','matches','candidate_class','supports'])
    info=info.fillna('')
    info['sample_group']=pd.factorize(info['biosample'].replace('',None),sort=True)[0]+1
    env=load(h,'refs/environment.tsv.gz',['mag_key','asm_isolation','asm_metagenome']).fillna('')
    info=info.merge(env,validate='1:1',on='mag_key')
    info['gut_field']=info.asm_isolation.str.extract(r'(?i)\b((?:fore|mid|hind)?gut)\b',expand=False).str.lower().fillna('')
    info['animal_label']=info.asm_metagenome.str.contains(r'(?i)\b(?:invertebrate|mollusc|sponge|coral) metagenome')
    info['host_tag']=info.matches.str.contains(r'\bHost\b')
    info['gut_BioSample']=info.biosample.where(info.gut_field.ne(''),'')
    info=info[['mag_key','sample_group','matches','candidate_class','supports','gut_field','animal_label','host_tag','gut_BioSample']]
    info.to_csv(refs/'metadata_tags.tsv.gz',sep='\t',index=False,compression={'method':'gzip','mtime':0})
    manifest={}
    for file in [h,f,p,a]:
        with open(file,'rb') as s:manifest[Path(file).name]=hashlib.file_digest(s,'sha256').hexdigest()
    (root/'audit'/'input_sha256.json').write_text(json.dumps(manifest,indent=2,ensure_ascii=False))
    print('Four project files verified. Record joins, grid, v4 PC keys, matched windows and controls agree.')
if __name__=='__main__':main(*sys.argv[1:])
