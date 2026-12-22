-- Run from CA_context_v4_isolates using duckdb, with the connection CWD at project root.
-- Example parameter __CA_PATTERN_016__ can be changed in this single line.
SET VARIABLE pattern_id=__CA_PATTERN_016__;
CREATE OR REPLACE TEMP VIEW full_counts AS FROM 'results/per_pattern.parquet';
CREATE OR REPLACE TEMP VIEW evidence_keys AS FROM 'results/trace.parquet';
CREATE OR REPLACE TEMP VIEW g AS FROM 'gene_index/G*.parquet';
CREATE OR REPLACE TEMP VIEW replicon AS SELECT * FROM read_csv('coverage/replicons.tsv',delim='\t',header=true);
CREATE OR REPLACE TEMP VIEW embedded AS FROM 'occurrences_v1/*.parquet';
CREATE OR REPLACE TEMP VIEW fam AS FROM 'panel/family_map.parquet';
CREATE OR REPLACE TEMP VIEW native AS FROM 'results/native0.parquet' UNION ALL FROM 'results/native_union.parquet';
CREATE OR REPLACE TEMP VIEW focus_windows AS FROM 'evidence/*/windows.parquet';
CREATE OR REPLACE TEMP VIEW catalog_example AS SELECT p.kid,p.pid,p.stratum,p.t_sites,p.ty_sites,p.by_sites,p.b_sites,p.isolate_by,
 k.selected_because,k.primary_display,k.partner_hashes,p.verdict FROM full_counts p LEFT JOIN evidence_keys k USING(kid) WHERE p.pid=getvariable('pattern_id');
CREATE OR REPLACE TEMP VIEW locus_example AS
 WITH d AS (SELECT z.oid AS hub,z.pid,z.mode,z.orient,z.native_match,z.mask,z.shift_l,z.shift_r,
 unnest(z.ordered_core_oids) AS partner,unnest(z.relative_orfs) AS rel FROM embedded z WHERE z.pid=getvariable('pattern_id'))
 SELECT d.*,a.accession,r.seq,a.organism,a.strain,a.project,g.lo,g.hi_lift,g.strand,g.protein_id,g.locus,g.product,g.fid,f.family_id,
 g.aa_sha256,g.pct,g.qcov,g.scov,g.tier,g.tags,g.preceding_gap_bp FROM d JOIN g ON d.partner=g.oid
 JOIN 'results/cohort.parquet' a ON g.aid=a.aid JOIN replicon r ON g.rid=r.rid LEFT JOIN fam f ON g.fid=f.fid;
SELECT * FROM catalog_example;
SELECT * FROM locus_example ORDER BY hub,mode,rel LIMIT 30;
SELECT x.pid,x.oid,x.is_gap,x.occupant,x.opposite,x.flank_n,y.nearest,y.ca_ids,y.classes,y.distances
 FROM native x JOIN 'results/slot_neighbors.parquet' y USING(oid,is_gap) WHERE x.pid=getvariable('pattern_id') LIMIT 20;
SELECT ordinal_position,column_name,data_type FROM information_schema.columns WHERE table_name='full_counts' ORDER BY ordinal_position;
