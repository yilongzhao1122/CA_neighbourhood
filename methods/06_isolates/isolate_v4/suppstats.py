from statlib import *
c,e,save=setup(11,30)
assert Path('evidence/DONE.json').exists()
e("create view w as from 'evidence/G*/windows.parquet'")
e("create view s as from 'evidence/G*/sites.parquet'")
e("create view obs as from 'evidence/G*/focus.parquet'")
e("create view f as from 'functions/G*/reads0.parquet'")
e("create view b as from 'functions/G*/blocks.parquet'")
# Direct marker evidence around complete centres and lineage-linked alternatives.
save("""select oid//100000 as aid,model,count(distinct oid) as copies from 'functions/G*/markers.parquet' group by 1,2 order by 1,2""",'marker_by_assembly')
save("""select distinct pid,oid,aid,central,panel,callable,mode,mask,shift_l,shift_r,native_match,internal_geometry,strength,support,flank_matches
 from obs where mode=1 order by panel,pid,oid""",'all_panel_hits')
save("""select x.*,c.accession,c.organism,c.strain,c.sid,c.genus,c.named_species,c.project,c.exposure,
 a.strand,a.lo,a.hi_lift,a.protein_id,a.rid,a.tags,r.seq,r.topology,r.molecule
 from b x join cohort c using(aid)join 'gene_index/G*.parquet'a on a.oid=x.projected
 join read_csv('coverage/replicons.tsv',delim='\t')r on a.rid=r.rid""",'marker_blocks')
save("""with y as(select q.*,u.oid ca_oid,u.code ca_code,u.ord0 ca_ord,u.strand ca_strand,u.callable visible,u.subtype,u.rid as ca_rid
 from marker_blocks q join centers u on u.aid=q.aid and u.rid=q.rid)
 select y.*,if(z.circ and abs(ca_ord-z.ord0)>z.total/2,ca_ord-z.ord0-sign(ca_ord-z.ord0)*z.total,ca_ord-z.ord0)*orient rel_first_to_CA
 from y join 'gene_index/G*.parquet'z on y.first_oid=z.oid where abs(rel_first_to_CA)<=20""".replace('where abs(rel_first_to_CA)<=20','where abs(if(z.circ and abs(ca_ord-z.ord0)>z.total/2,ca_ord-z.ord0-sign(ca_ord-z.ord0)*z.total,ca_ord-z.ord0))<=20'),'block_centers')
# Compare all prioritised original windows using their stored members. No additional discovery on old data.
save("""select k.pid,m.stratum,k.panel,m.wid,m.target,m.mag_key,m.genus,m.study_id,m.mask,
 a.pos_t expected from 'panel/positive.parquet'm join 'panel/controls/panel_ids.parquet'k using(pid)
 join 'panel/candidate_manifest.parquet'a using(pid,stratum,key_level)where m.key_level='main'""",'old_panel')
assert not e('select pid,stratum from old_panel group by 1,2 having count(distinct wid)<>max(expected)').fetchall()
assert e('select count(distinct wid)from old_panel where pid=__CA_PATTERN_006__').fetchone()==(210,)
save(f"""select p.*,m.relative_ORF,m.neighbor_id,m.same_strand,m.fid,m.aa_sha256,m.cds_from,m.cds_to,m.strand,m.center_gap_bp,l.ko_pass,l.pfam_domains,l.member_label
 from old_panel p join '{B}/s5/members/local.parquet'm using(wid) left join '{B}/s5/members/ledger.parquet'l on l.aa_sha256=m.aa_sha256 and l.fid=m.fid where p.panel in ('C01','C02','C03','C04','C05','C07','C08','C09','C13')
 order by p.pid,p.wid,m.relative_ORF""",'old_focus_members')
save("""with x as(select pid,list_sort(list_distinct(list(wid)))s from old_panel group by 1)
 select a.pid a_pid,b.pid b_pid,len(list_intersect(a.s,b.s)) as intersect_n from x a cross join x b where a.pid<=b.pid""",'old_intersection')
save("""select pid,oid,aid,panel,central,orient,rel,seed_oid,displacement,concordant,callable
 from f join (select distinct panel,pid from keys0 where key_level='functional')d using(pid)
 where pid in (-101,-201,-202,-203,-204,-205,-701,-801,-901,-902,-903) and (central not in('ordinary','pseudogene','unknown') or displacement=0)""",'region_test')
save("""select t.oid,t.aid,t.code,t.subtype,t.exposure,t.callable,t.accession,t.stratum,t.project,t.sid,t.genus,t.named_species,
 list(distinct a.pid order by a.pid)filter(where a.orig)orig_pids,list(distinct a.pid order by a.pid)filter(where a.shifted)move_pids,
 list(distinct a.pid order by a.pid)filter(where a.orig and a.q=2)exact_pids
 from targets t left join (select *from h where pid in(select pid from qmap where panel not in ('C23','C24'))or pid<0 or pid>=100000000)a using(oid)
 where t.code=t.stratum group by all""",'center_matrix')
save("""select a.*,b.panel,b.pid from (select oid,aid,central,callable,orig,shifted,q,eligible from h limit 0)a cross join qmap b""".replace("select a.*,b.panel,b.pid from (select oid,aid,central,callable,orig,shifted,q,eligible from h limit 0)a cross join qmap b","select a.*,b.panel from h a join qmap b using(pid) where b.panel in ('C01','C02','C03','C04','C05','C06','C07','C08','C09','C10','C11','C12','C13','C14','C15','C16','C17','C18','C19','C20','C21','C22')"),'focus_census')
# Nested and mutually exclusive gap counts use the occupied span of EACH embedding, including the proposed centre.
save("""with m as (select h.pid,h.oid,h.mask,k.kind,k.n,k.nl,h.skipped_inside,h.native_match,h.internal_geometry,
 greatest(0,10-if((h.mask&1023)=0,10,bit_count(((h.mask&1023)&(-(h.mask&1023)))-1)))+
 if(h.mask>>10=0,0,floor(log2(h.mask>>10))+1)-k.n as skipped
 from 'curated/*/sites.parquet'h join (from 'scanner/library.parquet'where kind in (4,8,9)and pid<100000000)k using(pid)
 where mode=1 and complete and not uncertain and center_full)
 select pid,oid,min(skipped)::int min_gap,min(skipped_inside)min_internal,
 bool_or(native_match)orig,bool_or(internal_geometry)translated from m group by 1,2""",'nested')
assert not e("""select 1 from nested join 'scanner/library.parquet'using(pid)
 where orig<>(min_gap<=case kind when 4 then 0 when 8 then 1 else 2 end)limit 1""").fetchall()
export(e,"select pid,central,concordant,comparable,count(*)n,countif(nearby_CA=0)no_CA,count(distinct aid)assemblies,count(distinct sid)strains,count(distinct project)projects,count(distinct named_species) species from marker_blocks group by all order by 1,2,3,4",'block_counts')
export(e,"select *from old_focus_members where (pid=__CA_PATTERN_006__ and relative_ORF in (-2,-1,1,2))or(pid=__CA_PATTERN_008__ and relative_ORF in(-5,-4))or(pid=__CA_PATTERN_016__ and relative_ORF between -7 and -1)",'old_priority')
print(now(),e("select pid,count(distinct wid)from old_panel where pid in (__CA_PATTERN_006__,__CA_PATTERN_024__,__CA_PATTERN_025__,__CA_PATTERN_026__,__CA_PATTERN_016__)group by 1").fetchall())
put(D/'SUPP.json',dict(utc=now(),script=sha(__file__)))
