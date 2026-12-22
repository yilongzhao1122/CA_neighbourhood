import json, pandas as pd
from pathlib import Path as P
base=P(__file__).resolve().parent
N=json.load((base/'verified.json').open(encoding='utf-8'))
D=json.load((base/'data/release.json').open(encoding='utf-8'))
V=N['sources']
groups=list(V.keys())
def tab(name):return pd.read_csv(base/'data'/(name+'.csv'))
def fmt(x):return f'{x:,.0f}'
def vals(row,cols):return [fmt(row[x]) for x in cols.split()]
def total(rows):
    return ['Total']+[fmt(sum(int(x.replace(',','')) for x in col)) for col in list(zip(*rows))[1:]]
d={}
def tbl(code,title,lines,widths,note):
    assert all(len(row)==len(widths) for row in lines)
    d[code]=(title,lines,widths,note)
names=['α-CA','β-CA','γ-CA','δ-like','ζ-like','α-like HHQ','θ/LCIB-like','ι-like MICAH','ι-like LCIP63']
classes=['alpha','beta','gamma','delta','zeta','HHQ','theta_LCIB','iota_MICAH','iota_LCIP']
anchors=tab('v4_anchor_groups').set_index('CA_class').loc[classes]
rows=[[name,*vals(r,'loci aa mags protein_clusters')] for name,(_,r) in zip(names,anchors.iterrows())]
totals=tab('S2c_retention').set_index('cohort').loc['screened']
tbl('1','Supplementary Table 1 | Candidate CA and CA-like proteins in the environmental collection',
    [['Screening group','Loci','Distinct sequences','MAGs','PCs']]+rows+[['All groups',*vals(totals,'loci distinct_proteins carriers clusters')]],[1.82,.94,1.55,1,.89],
    'Loci count genomic occurrences. Sequences count distinct amino acid sequences. Each metagenome-assembled genome (MAG) contributes at most once to a group and can contribute to several groups. The total counts distinct MAGs across all groups. PCs, protein clusters.\nThe β-CA group includes 1,841 loci for the carboxysomal protein CsoSCA. The last six groups are exploratory. HHQ denotes His–His–Gln at three aligned positions in α-like proteins. None of the 108 HHQ loci met the separate criterion for η-CA. Removing this group left 3,048 PCs and did not change the 104 PCs observed in all six sources. Screening-group membership alone does not establish catalytic activity.')
od={r['dataset_id']:r for r in D['dataset']}
rows=[]
for key,name in [('legacy_res2_v0','Laboratory aggregate'),('spire_speci_v4','SPIRE specI v4'),('gmr_2025_rep','GMR representatives')]:
    row=od[key]
    rows.append([name,*vals(row,'input qc_pass representatives contigs')])
tbl('2a','a, Assemblies by input collection',
    [['Collection','Input','Passed QC','Released','Contigs in release']]+rows+[total(rows)],[1.94,.90,1,1,1.43],
    'QC, quality control with CheckM2 (≥50% completeness and ≤10% contamination). The release contains 1,098,998,006,810 assembled base pairs and 1,049,933,635 predicted coding sequences, including identical records. The laboratory aggregate combined public and internal assemblies. GMR, human Gut Microbiome Reference.')
lab={'gtdb_legacy':'GTDB','spire_2024':'SPIRE','mengyin_legacy':'Mengyin','legacy_unresolved':'Unresolved study','smag_2023':'SMAG','gomc_2024':'GOMC','gmr_2025_rep':'GMR','growdb_2025':'GROWdb','elgg_2022':'Early-life gut','covid19_2022':'COVID-19 cohort','vmgc_2024':'Vaginal collection'}
rows=[[label,*vals(N['provenance'][key],'input_count qc representatives include excluded unknown')] for key,label in lab.items()]
tbl('2b','b, Assembly counts by study or source catalogue',
    [['Source','Input','Passed QC','Released','Included','Excluded','Pending']]+rows+[total(rows)],[1.50,.83,.88,.85,.84,.80,.71],
    'The final three columns partition the release by eligibility for the environmental analysis. Pending records lacked sufficient evidence to resolve their source or assembly type. The screened in-house group combines 25,345 Mengyin assemblies and 7,935 records with unresolved study attribution. The latter had evidence of environmental origin.\nGTDB, Genome Taxonomy Database. SMAG, soil MAG catalogue. GOMC, global ocean microbiome genome catalogue. GROWdb, Genome Resolved Open Watersheds database. Source identifiers for the three smaller host-associated collections are listed with the references.')
tbl('2c','c, Location and project metadata for the environmental collection',
    [['Source','MAGs','Mapped','No location','Conflict','Coordinate pairs','With project']]+[[g,*vals(V[g],'n mapped unmapped conflict pairs registered')] for g in groups],
    [1.08,.85,.84,.93,.76,1.03,.91],
    'Each MAG is mapped, lacks usable coordinates or has conflicting locations. The total number of distinct coordinate pairs accounts for overlap among sources. The last column counts MAGs assigned to a single registered BioProject under the matching rules in Methods. A zero indicates no assignment under those rules.')
tbl('2d','d, Median assembly characteristics by source',
    [['Source','Completeness (%)','Contamination (%)','Contig N₅₀ (kb)','Contigs','CDSs']]+[[g,f"{v['completeness']:.2f}",f"{v['contamination']:.2f}",f"{v['N50']/1e3:.1f}",*vals(v,'contigs total_predicted_proteins')] for g,v in N['medians'].items()],
    [1.00,1.38,1.37,1.14,.79,.77],
    'Each median uses all MAGs from that source. The last row pools the 216,744 MAGs. CDSs, predicted coding sequences per MAG.')
def joinratio(x):return f'{x[0]:,} / {x[1]:,}' if x[1] else '—'
rows=[[g]+[joinratio(v) for v in N['rRNA_by_N50'][g].values()]for g in groups if g!='GROWdb']
rows.append(['Recovery (%)']+[f'{x/y*100:.1f}' for x,y in N['rRNA_by_N50']['All'].values()])
tbl('2e','e, Recovery of 5S, 16S and 23S rRNA genes by contig N₅₀ quartile',
    [['Source','Q1','Q2','Q3','Q4']]+rows,[1.13,1.36,1.36,1.36,1.36],
    'Each cell gives MAGs with all three genes / MAGs assessed. We used common boundaries of 21,112, 43,726 and 106,141 bp, assigning ties to the lower quartile. The last row gives pooled percentages. A dash denotes no assessed MAGs. GROWdb had no assessed MAGs in any quartile.')
rows=[[g,*vals(r,'genomes carriers clusters exclusive'),f"{r.expected:,.1f}"]for g,r in tab('v4_sources').query('cohort=="screened"').set_index('group').iterrows()]
tbl('2f','f, Candidate protein clusters by source',
    [['Source','MAGs','With candidates','PCs','Exclusive PCs','Expected PCs']]+rows,[1,1,1.35,.74,1.2,1.16],
    'The third column counts MAGs with at least one locus in Supplementary Table 1. Exclusive PCs occurred in only that source. Expected counts use 4,103 MAGs per source. The source labels describe collections whose habitat coverage can overlap.')
stages=['All environmental MAGs','70/5 eligible','70/5 representatives','90/5 eligible','90/5 representatives']
rows=[[g,*vals(r,'genomes clusters one_group multiple_groups all_six')]for g,(_,r) in zip(stages,tab('S2c_retention').iterrows())]
tbl('3a','a, PC recovery at each selection step',
    [['Genome set','MAGs','All PCs','One source','≥2 sources','All six']]+rows,[2.0,.84,.74,.91,.93,.62],
    'The last column is a subset of PCs found in two or more sources. The 70/5 and 90/5 sets required completeness ≥70% or ≥90%, respectively, and contamination ≤5%. We applied each threshold independently to the environmental collection.')
tbl('3b','b, Eligible MAGs and species-level representative genomes by source',
    [['Source','70/5 eligible','70/5 selected','90/5 eligible','90/5 selected','Selected in both']]+[[g,*vals(v,'qc70 r70 qc90 r90 both')]for g,v in V.items()],[.95,1,1.05,1,1.05,1.12],
    'The last column counts genomes retained as representatives at both thresholds. Each genome had one source label. The union comprised 113,042 representatives.')
rows=[]
for c in [70,90]:
    for metric,name in [('any_source','All PCs'),('multiple_sources','Shared PCs')]:
        obj=tab('v4_breadth_controls').query('scope=="v4" and threshold==@c and outcome==@metric').set_index('design')
        row=[str(c)+'/5',name,fmt(obj.iloc[0].observed)]
        for item in ['pooled','source_matched']:
            r=obj.loc[item]
            row.append(f"{r.expected:,.1f} ({r.lower:,.0f}–{r.upper:,.0f})")
        rows.append(row)
tbl('3c','c, PC recovery in representatives and random samples',
    [['Filter','Measure','Observed','Pooled sample','Source-matched sample']]+rows,[.62,1,.82,1.95,2.05],
    'Shared PCs occurred in at least two sources. Observed counts are for the selected representatives. Pooled samples match the total number of representatives. Source-matched samples also match the number per source. Values give the expectation and central 95% sampling interval for 2,000 draws from the corresponding eligible set.')
target=base/'table_values.json'
output=json.dumps(d,ensure_ascii=False,indent=2)
if target.exists():
    assert json.loads(output)==json.loads(target.read_text(encoding='utf-8'))
    print('All ten table blocks match the stored manuscript tables.')
else:
    target.write_text(output, encoding='utf-8')
