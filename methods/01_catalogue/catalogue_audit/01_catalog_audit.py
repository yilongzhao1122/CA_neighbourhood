#!/usr/bin/env python3
"""MAGdb v1.0.0 只读审计 01：基于 index/catalog.sqlite 的全量统计。

- 数据库以 SQLite URI mode=ro 打开，绝不写入发布目录。
- 所有输出写入 MAGdb_Database_Profile/{tables,audit}。
- 环境分类为关键词规则推断（规则随结果落盘），不是上游本体论映射。
- 基因组类型为命名/字段证据推断，非实验确认。
"""
import csv
import json
import math
import os
import re
import sqlite3
import sys
import time
from collections import Counter, defaultdict

RELEASE = "__CA_CATALOGUE__"
OUT = "__CA_PROFILE__"
TABLES = os.path.join(OUT, "tables")
AUDIT = os.path.join(OUT, "audit")
LOG = os.path.join(OUT, "logs", "01_catalog_audit.log")

os.makedirs(TABLES, exist_ok=True)
os.makedirs(AUDIT, exist_ok=True)
os.makedirs(os.path.dirname(LOG), exist_ok=True)
_logf = open(LOG, "w", encoding="utf-8")


def log(msg):
    line = f"[{time.strftime('%H:%M:%S')}] {msg}"
    print(line, flush=True)
    _logf.write(line + "\n")
    _logf.flush()


def dump_json(name, obj):
    with open(os.path.join(AUDIT, name), "w", encoding="utf-8") as f:
        json.dump(obj, f, ensure_ascii=False, indent=1)
    log(f"written audit/{name}")


def dump_tsv(name, header, rows):
    with open(os.path.join(TABLES, name), "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)
    log(f"written tables/{name} ({len(rows)} rows)")


con = sqlite3.connect(f"file:{RELEASE}/index/catalog.sqlite?mode=ro", uri=True)
con.row_factory = sqlite3.Row
cur = con.cursor()

# ---------------------------------------------------------------- 总体规模
log("== overview ==")
row = cur.execute("""SELECT COUNT(*) n, SUM(contigs) contigs, SUM(total_bp) bp,
    SUM(size_bytes) bytes, AVG(completeness) avg_comp, AVG(contamination) avg_cont,
    MIN(completeness) min_comp, MAX(completeness) max_comp,
    MIN(contamination) min_cont, MAX(contamination) max_cont,
    MIN(total_bp) min_bp, MAX(total_bp) max_bp, MIN(n50) min_n50, MAX(n50) max_n50,
    AVG(n50) avg_n50 FROM genomes""").fetchone()
overview = dict(row)
sizes = sorted(r[0] for r in cur.execute("SELECT total_bp FROM genomes"))
n50s = sorted(r[0] for r in cur.execute("SELECT n50 FROM genomes"))
contig_list = sorted(r[0] for r in cur.execute("SELECT contigs FROM genomes"))


def pct(sorted_vals, p):
    if not sorted_vals:
        return None
    k = (len(sorted_vals) - 1) * p
    f = math.floor(k)
    c = math.ceil(k)
    if f == c:
        return sorted_vals[int(k)]
    return sorted_vals[f] * (c - k) + sorted_vals[c] * (k - f)


overview["genome_size_percentiles_bp"] = {
    f"p{int(p*100)}": pct(sizes, p) for p in (0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99)
}
overview["n50_percentiles_bp"] = {
    f"p{int(p*100)}": pct(n50s, p) for p in (0.05, 0.25, 0.5, 0.75, 0.95)
}
overview["contigs_percentiles"] = {
    f"p{int(p*100)}": pct(contig_list, p) for p in (0.05, 0.25, 0.5, 0.75, 0.95)
}
overview["release"] = {
    "version": open(f"{RELEASE}/VERSION").read().strip(),
    "build_run": open(f"{RELEASE}/BUILD_RUN").read().strip(),
    "published_at": open(f"{RELEASE}/PUBLISHED_AT").read().strip(),
}
dump_json("overview.json", overview)

# ---------------------------------------------------------------- 来源统计
log("== dataset / study summaries ==")
ds_rows = list(cur.execute("""SELECT dataset_id, COUNT(*) n, SUM(contigs) contigs,
    SUM(total_bp) bp, SUM(size_bytes) bytes, AVG(completeness) avg_comp,
    AVG(contamination) avg_cont FROM genomes GROUP BY dataset_id ORDER BY n DESC"""))
dump_tsv("dataset_summary_verified.tsv",
         ["dataset_id", "representatives", "contigs", "total_bp", "fasta_bytes",
          "avg_completeness", "avg_contamination"],
         [[r["dataset_id"], r["n"], r["contigs"], r["bp"], r["bytes"],
           round(r["avg_comp"], 3), round(r["avg_cont"], 3)] for r in ds_rows])

st_rows = list(cur.execute("""SELECT study_id, study_name, accession_or_doi, COUNT(*) n,
    SUM(contigs) contigs, SUM(total_bp) bp, AVG(completeness) avg_comp,
    AVG(contamination) avg_cont,
    SUM(metadata_status='matched_unique') matched_unique,
    SUM(metadata_status='matched_multiple_sources') multi_sources,
    SUM(metadata_status='matched_multiple_rows') multi_rows,
    SUM(metadata_status='dataset_only') dataset_only,
    SUM(traceability_level='genome') trace_genome,
    SUM(traceability_level='sample') trace_sample,
    SUM(traceability_level='dataset') trace_dataset
    FROM genomes GROUP BY study_id ORDER BY n DESC"""))
dump_tsv("study_summary_verified.tsv",
         ["study_id", "study_name", "accession_or_doi", "representatives", "contigs",
          "total_bp", "avg_completeness", "avg_contamination", "matched_unique",
          "matched_multiple_sources", "matched_multiple_rows", "dataset_only",
          "trace_genome", "trace_sample", "trace_dataset"],
         [[r["study_id"], r["study_name"], r["accession_or_doi"], r["n"], r["contigs"],
           r["bp"], round(r["avg_comp"], 3), round(r["avg_cont"], 3),
           r["matched_unique"], r["multi_sources"], r["multi_rows"], r["dataset_only"],
           r["trace_genome"], r["trace_sample"], r["trace_dataset"]] for r in st_rows])

# 与官方 manifest 核对
manifest_study = {}
with open(f"{RELEASE}/manifests/study_summary.tsv", encoding="utf-8") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        manifest_study[r["study_id"]] = r
mismatch = []
for r in st_rows:
    m = manifest_study.get(r["study_id"])
    if not m or int(m["representative_count"]) != r["n"]:
        mismatch.append(r["study_id"])
dump_json("study_manifest_consistency.json",
          {"study_summary_representative_mismatches": mismatch,
           "checked_studies": len(st_rows),
           "input_total_from_manifest": sum(int(m["input_count"]) for m in manifest_study.values()),
           "qc_total_from_manifest": sum(int(m["qc_pass_count"]) for m in manifest_study.values()),
           "rep_total_from_manifest": sum(int(m["representative_count"]) for m in manifest_study.values())})

cross = list(cur.execute("""SELECT dataset_id, study_id, COUNT(*) n FROM genomes
    GROUP BY dataset_id, study_id ORDER BY dataset_id, n DESC"""))
dump_tsv("dataset_study_matrix.tsv", ["dataset_id", "study_id", "representatives"],
         [[r["dataset_id"], r["study_id"], r["n"]] for r in cross])

# ---------------------------------------------------------------- 质量分布
log("== quality distributions ==")
comp_hist = Counter()
cont_hist = Counter()
for c, k in cur.execute("SELECT completeness, contamination FROM genomes"):
    comp_hist[min(int(c // 5) * 5, 95)] += 1
    cont_hist[min(int(k // 0.5) * 0.5, 9.5)] += 1
comp_bins = [{"bin_start": b, "bin_end": b + 5, "count": comp_hist.get(b, 0)}
             for b in range(50, 100, 5)]
cont_bins = [{"bin_start": round(b, 1), "bin_end": round(b + 0.5, 1),
              "count": cont_hist.get(b, 0)}
             for b in [x * 0.5 for x in range(0, 20)]]

# 2D 密度（completeness 1 单位 × contamination 0.25 单位）
grid = Counter()
for c, k in cur.execute("SELECT completeness, contamination FROM genomes"):
    grid[(int(c), min(int(k * 4), 39))] += 1
quality_2d = [{"completeness_bin": c, "contamination_bin": q, "count": n}
              for (c, q), n in sorted(grid.items())]

size_bins_edges = [1e5, 2e5, 5e5, 1e6, 1.5e6, 2e6, 2.5e6, 3e6, 3.5e6, 4e6,
                   4.5e6, 5e6, 6e6, 7e6, 8e6, 1e7, 1.5e7, 2e7, 5e7, 1e8, 1e9]
size_hist = Counter()
for s in sizes:
    for i in range(len(size_bins_edges) - 1):
        if size_bins_edges[i] <= s < size_bins_edges[i + 1]:
            size_hist[i] += 1
            break
size_bins = [{"bin_start_bp": int(size_bins_edges[i]),
              "bin_end_bp": int(size_bins_edges[i + 1]), "count": size_hist.get(i, 0)}
             for i in range(len(size_bins_edges) - 1)]

log_edges = [1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000, 20000, 50000, 100000]
contig_hist = Counter()
for s in contig_list:
    for i in range(len(log_edges) - 1):
        if log_edges[i] <= s < log_edges[i + 1]:
            contig_hist[i] += 1
            break
contig_bins = [{"bin_start": log_edges[i], "bin_end": log_edges[i + 1],
                "count": contig_hist.get(i, 0)} for i in range(len(log_edges) - 1)]

n50_edges = [100, 500, 1000, 2000, 5000, 10000, 20000, 50000, 100000,
             200000, 500000, 1000000, 2000000, 5000000, 20000000]
n50_hist = Counter()
for s in n50s:
    for i in range(len(n50_edges) - 1):
        if n50_edges[i] <= s < n50_edges[i + 1]:
            n50_hist[i] += 1
            break
n50_bins = [{"bin_start_bp": n50_edges[i], "bin_end_bp": n50_edges[i + 1],
             "count": n50_hist.get(i, 0)} for i in range(len(n50_edges) - 1)]

thr = cur.execute("""SELECT
    SUM(completeness>=90 AND contamination<=5) hq_numeric,
    SUM(completeness>=90 AND contamination<=1) hq_strict_numeric,
    SUM(completeness>=90 AND contamination>5 AND contamination<=10) comp90_cont5_10,
    SUM(completeness>=50 AND completeness<90) mq_band,
    SUM(contamination=0) zero_cont,
    SUM(contigs=1) single_contig,
    SUM(total_bp>15000000) gt15Mb, SUM(total_bp<200000) lt200kb,
    SUM(n50>=1000000) n50_ge1Mb FROM genomes""").fetchone()
thresholds = dict(thr)
per_study_thr = list(cur.execute("""SELECT study_id, COUNT(*) n,
    SUM(completeness>=90 AND contamination<=5) hq_numeric,
    AVG(completeness) avg_comp, AVG(contamination) avg_cont,
    AVG(total_bp) avg_bp, AVG(contigs) avg_contigs, AVG(n50) avg_n50
    FROM genomes GROUP BY study_id ORDER BY n DESC"""))
dump_tsv("quality_per_study.tsv",
         ["study_id", "representatives", "hq_numeric_comp90_cont5", "avg_completeness",
          "avg_contamination", "avg_genome_bp", "avg_contigs", "avg_n50_bp"],
         [[r["study_id"], r["n"], r["hq_numeric"], round(r["avg_comp"], 2),
           round(r["avg_cont"], 3), int(r["avg_bp"]), round(r["avg_contigs"], 1),
           int(r["avg_n50"])] for r in per_study_thr])
dump_json("quality_distributions.json",
          {"completeness_hist": comp_bins, "contamination_hist": cont_bins,
           "quality_2d_bins": quality_2d, "genome_size_hist": size_bins,
           "contigs_hist": contig_bins, "n50_hist": n50_bins,
           "threshold_counts": thresholds,
           "note": "hq_numeric 仅满足 MIMAG 完整度/污染度数值条件；本库未评估 rRNA/tRNA，不能标注为 MIMAG High-quality"})

outliers = list(cur.execute("""SELECT genome_id, study_id, dataset_id, total_bp, contigs,
    n50, completeness, contamination FROM genomes
    WHERE total_bp>15000000 OR total_bp<200000 OR contigs>20000
    ORDER BY total_bp DESC"""))
dump_tsv("genome_outliers.tsv",
         ["genome_id", "study_id", "dataset_id", "total_bp", "contigs", "n50",
          "completeness", "contamination"],
         [[r["genome_id"], r["study_id"], r["dataset_id"], r["total_bp"], r["contigs"],
           r["n50"], r["completeness"], r["contamination"]] for r in outliers])

# ---------------------------------------------------------------- 分类学
log("== taxonomy ==")
RANKS = ["d", "p", "c", "o", "f", "g", "s"]
RANK_NAMES = {"d": "domain", "p": "phylum", "c": "class", "o": "order",
              "f": "family", "g": "genus", "s": "species"}


def parse_tax(s):
    out = {}
    if not s:
        return out
    for part in s.split(";"):
        part = part.strip()
        m = re.match(r"^([dpcofgs])__(.*)$", part)
        if m:
            out[m.group(1)] = m.group(2).strip()
    return out


tax_stats = {}
for col in ("taxonomy_gtdb", "taxonomy_ncbi"):
    rank_counts = {r: Counter() for r in RANKS}
    assigned = {r: 0 for r in RANKS}
    empty_str = 0
    total = 0
    domain_study = defaultdict(Counter)
    phylum_study = defaultdict(Counter)
    for gid, study, s in cur.execute(f"SELECT genome_id, study_id, {col} FROM genomes"):
        total += 1
        if not s:
            empty_str += 1
            domain_study[study]["(no taxonomy)"] += 1
            continue
        t = parse_tax(s)
        for r in RANKS:
            v = t.get(r, "")
            if v and v not in ("", "uncultured", "unidentified"):
                assigned[r] += 1
                rank_counts[r][v] += 1
        d = t.get("d") or "(domain unspecified)"
        domain_study[study][d] += 1
        p = t.get("p") or "(phylum unspecified)"
        phylum_study[study][p] += 1
    tax_stats[col] = {
        "total": total, "empty_string": empty_str,
        "assigned_per_rank": assigned,
        "top30_per_rank": {RANK_NAMES[r]: rank_counts[r].most_common(30) for r in RANKS},
        "distinct_per_rank": {RANK_NAMES[r]: len(rank_counts[r]) for r in RANKS},
        "domain_by_study": {k: dict(v) for k, v in domain_study.items()},
        "phylum_by_study_top": {k: v.most_common(15) for k, v in phylum_study.items()},
    }
    dump_tsv(f"{col}_phylum_counts.tsv", ["phylum", "count"],
             rank_counts["p"].most_common())
    dump_tsv(f"{col}_genus_counts.tsv", ["genus", "count"],
             rank_counts["g"].most_common())
    dump_tsv(f"{col}_species_counts.tsv", ["species", "count"],
             rank_counts["s"].most_common())
dump_json("taxonomy_summary.json", tax_stats)

# ---------------------------------------------------------------- 基因组类型推断
log("== genome type inference ==")
BIN_RE = re.compile(r"(bin\.\d|sbin\.|mbin\.|_bin\.|\.bin\.|metabat|concoct|maxbin|"
                    r"spire_mag|GOMC\.bin|GMRSGB|specI_v4|_MAG|MAGs|\.bins\.|rbin\.)", re.I)
ACC_RE = re.compile(r"^(GCA_|GCF_)", re.I)
SAG_RE = re.compile(r"single.?cell|WGA|MDA\b", re.I)
type_counts = defaultdict(Counter)
sag_ids = []
for gid, study, name, iso in cur.execute(
        "SELECT genome_id, study_id, original_name, isolation_source FROM genomes"):
    if SAG_RE.search(iso or "") or SAG_RE.search(name or ""):
        t = "SAG_evidence"
        sag_ids.append((gid, study, name, iso))
    elif BIN_RE.search(name or ""):
        t = "MAG_binning_evidence"
    elif ACC_RE.match(name or ""):
        t = "reference_assembly_GCA_GCF"
    elif study == "growdb_2025":
        t = "MAG_resource_definition"
    elif study == "spire_2024":
        t = "MAG_resource_definition"
    elif study == "gmr_2025_rep":
        t = "MAG_resource_definition"
    else:
        t = "undetermined"
    type_counts[study][t] += 1
dump_json("genome_type_inference.json",
          {"note": "基于 original_name/isolation_source 命名证据推断，非实验确认；"
                   "reference_assembly_GCA_GCF 以培养菌参考为主但可能含 MAG，未逐一核实",
           "per_study": {k: dict(v) for k, v in type_counts.items()},
           "total": {t: sum(c[t] for c in type_counts.values())
                     for t in ("SAG_evidence", "MAG_binning_evidence",
                               "reference_assembly_GCA_GCF", "MAG_resource_definition",
                               "undetermined")}})
dump_tsv("sag_evidence_genomes.tsv", ["genome_id", "study_id", "original_name", "isolation_source"],
         sag_ids)

# 跨 study 原文件名重叠（来源重叠的直接证据）
log("== original_name overlap across studies ==")
name_studies = defaultdict(set)
name_count = Counter()
for study, name in cur.execute("SELECT study_id, original_name FROM genomes"):
    if name:
        name_studies[name].add(study)
        name_count[(study, name)] += 1
overlap_pairs = Counter()
overlap_names = 0
for name, sts in name_studies.items():
    if len(sts) >= 2:
        overlap_names += 1
        sts = sorted(sts)
        for i in range(len(sts)):
            for j in range(i + 1, len(sts)):
                overlap_pairs[(sts[i], sts[j])] += 1
within_study_dup = sum(1 for k, v in name_count.items() if v > 1)
dump_json("name_overlap.json",
          {"names_shared_by_multiple_studies": overlap_names,
           "study_pair_shared_names": [{"study_a": a, "study_b": b, "shared_names": n}
                                       for (a, b), n in overlap_pairs.most_common()],
           "study_name_pairs_with_multiple_genomes": within_study_dup,
           "note": "original_name 非唯一主键；跨 study 同名提示来源重叠或历史重复收录"})
dump_tsv("cross_study_name_overlap.tsv", ["study_a", "study_b", "shared_original_names"],
         [[a, b, n] for (a, b), n in overlap_pairs.most_common()])
# legacy_unresolved 未判定名称采样
und = Counter()
for gid, study, name in cur.execute(
        "SELECT genome_id, study_id, original_name FROM genomes WHERE study_id='legacy_unresolved'"):
    if not BIN_RE.search(name or "") and not ACC_RE.match(name or ""):
        und[re.sub(r"\d+", "N", name or "")[:60]] += 1
dump_tsv("legacy_unresolved_name_patterns.tsv", ["name_pattern_digits_masked", "count"],
         und.most_common(60))

# ---------------------------------------------------------------- 环境与地理
log("== environment / geography ==")
BIOME_RULES = [
    ("placeholder_unspecified", r"^(--|unknown|metagenome|Public Data|In-house Data|NA|not provided.*|missing|none|environmental|CS)$"),
    ("engineered_fermentation_pollution", r"wastewater|waste water|activated sludge|bioreactor|anaerobic digest|anammox|nitritation|sludge|biofloc|aquaculture|reactor|ferment|biogas|sewage|effluent|landfill|compost|mine drainage|acid mine|\bAMD\b|bioleaching|tailings|industrial|cheese|yogurt|kimchi|sourdough|silage|pickl|brewery|winery|daqu|jiuqu|kefir|koumiss|soy sauce|doubanjiang|paocai|sauerkraut|food product|biotechnolog|artificial surface|mesocosm|microcosm|biodigester|digester|ballast|biological product"),
    ("host_gut_feces", r"\bgut\b|feces|faeces|stool|rumen|caecum|cecum|caecal|cecal|colon|intestin|rectum|gastric|stomach|duoden|jejun|ileum|gastrointestinal|digestive tract|digesta|fecal|faecal"),
    ("host_oral", r"saliva|oral|mouth|tongue|dental|plaque|periodont"),
    ("host_vaginal", r"vaginal|vagina|cervix|cervicovaginal"),
    ("host_skin", r"\bskin\b|cutaneous|sebaceous|sweat"),
    ("host_respiratory", r"sputum|lung|respiratory|nasal|nasopharyn|trachea|bronch"),
    ("host_plant", r"root|rhizosphere|phyllosphere|leaf|plant|nodul|seed|pollen|nectar|flower|fruit|phloem|xylem|endophyt|pyropia|porphyra"),
    ("host_animal_other", r"tissue|sponge|coral|algae|alga|macroalg|seagrass|mussel|oyster|clam|shrimp|crab|lobster|squid|octopus|jellyfish|ascidian|tunicate|bryozoan|blood|urine|bladder|milk|mastitis|placenta|wound|abscess|tumor|tumour|biopsy|symbiont|endosymbiont|insect|termite|bee\b|honeybee|mosquito|tick|nematode|worm|fish\b|animal|host|organ|cloac|feather|egg\b|shell\b|gill|hepatopancreas|hemolymph|sheep|cattle|bovine|swine|poultry|methane producing"),
    ("soil_terrestrial", r"soil|topsoil|peat|permafrost|tundra|grassland|forest|shrubland|meadow|agricultural land|bare land|wetland|paddy|farmland|cropland|steppe|desert|dune|biocrust|moss|lichen|heath|\bbog\b|\bfen\b|marsh|swamp|mire|moor|agricultural|orchard|vineyard|rhizosphere soil"),
    ("freshwater_groundwater", r"lake|pond|reservoir|freshwater|fresh water|river|stream|creek|brook|hot spring|spring water|groundwater|aquifer|well water|drinking water|tap water|bottled water|glacier|glacial|ice core|snow|ditch|canal|water column|water sample|Rifle well|well FP-|\bwater\b"),
    ("marine", r"marine|seawater|sea water|\bsea\b|ocean|cold seep|hydrothermal|black smoker|diffuse vent|deep-sea|deep sea|hadal|trench|mariana|mariane|coastal|estuar|reef|kelp|plankton|saline|hypersaline|brine|sea ice|tidal|beach|\bbay\b|gulf|strait|fjord|lagoon|atoll|subsea|seamount|\bdock\b"),
    ("sediment_rock_subsurface", r"sediment|rock|basalt|granite|subsurface|deep biosphere|borehole|cave|cavern|\bmine\b|mineral|\bore\b|crust|tunnel|\bHRL\b|bedrock|fracture fluid|formation water|oil reservoir|petroleum|coal|shale|sandstone|limestone|volcan|lava|pumice|clay|\bmud\b|silt|\bsand\b|aquifer sediment|olkiluoto|onkalo|stromatolite|microbial mat"),
    ("air_aerosol", r"\bair\b|aerosol|atmosphere|dust|bioaerosol|cloud|\bfog\b|hail|\brain\b"),
]
BIOME_COMPILED = [(name, re.compile(pat, re.I)) for name, pat in BIOME_RULES]
biome_counts = Counter()
biome_study = defaultdict(Counter)
unmatched = Counter()
iso_missing = 0
elgg_override = 0
for study, iso in cur.execute("SELECT study_id, isolation_source FROM genomes"):
    if not iso:
        biome_counts["field_missing"] += 1
        biome_study[study]["field_missing"] += 1
        iso_missing += 1
        continue
    # ELGG 的 isolation_source 编码分娩方式（vaginal/CS），样本实为婴幼儿粪便：
    # 按研究级语义归入宿主肠道，避免把分娩方式当采样环境。
    if study == "elgg_2022" and iso.strip().lower() in ("vaginal", "cs"):
        biome_counts["host_gut_feces"] += 1
        biome_study[study]["host_gut_feces"] += 1
        elgg_override += 1
        continue
    for name, rx in BIOME_COMPILED:
        if rx.search(iso):
            biome_counts[name] += 1
            biome_study[study][name] += 1
            break
    else:
        biome_counts["other_unclassified"] += 1
        biome_study[study]["other_unclassified"] += 1
        unmatched[iso] += 1
dump_json("environment_summary.json",
          {"biome_counts": dict(biome_counts.most_common()),
           "biome_by_study": {k: dict(v) for k, v in biome_study.items()},
           "isolation_source_missing": iso_missing,
           "elgg_delivery_mode_override": elgg_override,
           "note": "关键词规则推断；'--' 为 GOMC 占位符（研究级环境=海洋，单独计数）；"
                   "ELGG vaginal/CS 为分娩方式，按研究级语义归入宿主肠道；"
                   "field_missing 不代表无环境，仅字段缺失；规则见 biome_rules.json"})
dump_json("biome_rules.json", [{"category": n, "regex": p} for n, p in BIOME_RULES])
dump_tsv("isolation_source_unmatched_top.tsv", ["isolation_source", "count"],
         unmatched.most_common(100))
iso_top = list(cur.execute("""SELECT isolation_source, COUNT(*) c FROM genomes
    WHERE isolation_source!='' GROUP BY 1 ORDER BY c DESC LIMIT 200"""))
dump_tsv("isolation_source_top200.tsv", ["isolation_source", "count"],
         [[r[0], r[1]] for r in iso_top])

# country 规范化
COUNTRY_MAP = {"USA": "United States", "US": "United States", "U.S.A.": "United States",
               "United States": "United States", "America": "United States"}
OCEAN_RE = re.compile(r"ocean|pacific|atlantic|indian ocean|arctic|southern ocean|mediterranean|sea\b", re.I)
country_counts = Counter()
country_raw_top = Counter()
country_study = defaultdict(Counter)
for study, c in cur.execute("SELECT study_id, country FROM genomes"):
    if not c:
        country_counts["(missing)"] += 1
        country_study[study]["(missing)"] += 1
        continue
    country_raw_top[c] += 1
    head = c.split(":")[0].strip()
    if OCEAN_RE.search(head) and not re.search(r"^[A-Z][a-z]+( [A-Z][a-z]+)*$", head.replace("Ocean", "")):
        norm = "(ocean/region, not country)"
    else:
        norm = COUNTRY_MAP.get(head, head)
    country_counts[norm] += 1
    country_study[study][norm] += 1
dump_tsv("country_normalized_counts.tsv", ["country_or_region", "count"],
         country_counts.most_common())
dump_tsv("country_raw_top100.tsv", ["country_raw", "count"], country_raw_top.most_common(100))
dump_json("country_by_study.json", {k: dict(v.most_common(20)) for k, v in country_study.items()})

# 坐标
coord_stats = defaultdict(lambda: {"n_with_coord": 0, "valid": 0, "invalid": 0,
                                   "zero_zero": 0, "distinct_pairs": set()})
map_points = []
mengyin_points = []
for study, lat, lon in cur.execute("SELECT study_id, latitude, longitude FROM genomes"):
    if not lat or not lon:
        continue
    cs = coord_stats[study]
    cs["n_with_coord"] += 1
    try:
        la, lo = float(lat), float(lon)
    except ValueError:
        cs["invalid"] += 1
        continue
    if not (-90 <= la <= 90 and -180 <= lo <= 180):
        cs["invalid"] += 1
        continue
    cs["valid"] += 1
    cs["distinct_pairs"].add((lat, lon))
    if la == 0 and lo == 0:
        cs["zero_zero"] += 1
        continue
    cell = (round(la * 2) / 2, round(lo * 2) / 2)
    if study == "mengyin_legacy":
        mengyin_points.append(cell)
    else:
        map_points.append((cell[0], cell[1], study))
coord_out = {}
for s, d in coord_stats.items():
    coord_out[s] = {"n_with_coord": d["n_with_coord"], "valid": d["valid"],
                    "invalid": d["invalid"], "zero_zero": d["zero_zero"],
                    "distinct_pairs": len(d["distinct_pairs"])}
dump_json("coordinate_stats.json", coord_out)
map_grid = Counter((la, lo) for la, lo, _ in map_points)
map_grid_study = Counter((la, lo, st) for la, lo, st in map_points)
dump_tsv("map_grid_0p5deg.tsv", ["lat_center", "lon_center", "genomes"],
         [[la, lo, n] for (la, lo), n in sorted(map_grid.items(), key=lambda x: -x[1])])
dump_json("map_grid_by_study.json",
          [{"lat": la, "lon": lo, "study": st, "count": n}
           for (la, lo, st), n in map_grid_study.most_common()])
mg = Counter(mengyin_points)
dump_tsv("mengyin_map_grid_0p5deg.tsv", ["lat_center", "lon_center", "genomes"],
         [[la, lo, n] for (la, lo), n in sorted(mg.items(), key=lambda x: -x[1])])

# collection_date 年份
year_stats = defaultdict(Counter)
for study, d in cur.execute("SELECT study_id, collection_date FROM genomes"):
    if not d:
        continue
    m = re.search(r"(19|20)\d{2}", d)
    if m:
        year_stats[study][m.group(0)] += 1
dump_json("collection_year_by_study.json",
          {k: dict(sorted(v.items())) for k, v in year_stats.items()})

# ---------------------------------------------------------------- 元数据完整性
log("== metadata completeness (49 columns) ==")
cols = [r[1] for r in cur.execute("PRAGMA table_info(genomes)")]
FIELD_MEANING = {
    "fasta_path": ("发布根相对 FASTA 路径（实际使用入口）", "path"),
    "sha256": ("FASTA 文件字节 SHA-256（发布时生成并验证）", "hex64"),
    "size_bytes": ("FASTA 文件字节数（含标题/换行）", "bytes"),
    "total_bp": ("inventory 记录的序列总长度", "bp"),
    "contigs": ("inventory 记录的 contig 数", "count"),
    "n50": ("inventory 记录的 N50", "bp"),
    "representative_file": ("发布 FASTA 文件名 = genome_id + .fna", "filename"),
    "genome_id": ("稳定唯一主键（dataset+相对路径派生）", "id"),
    "record_id": ("输入记录标识（staging/候选追溯）", "id"),
    "dataset_id": ("物理输入集合", "categorical"),
    "original_name": ("上游文件名（可能不唯一）", "filename"),
    "relative_path": ("来源数据集内相对路径", "path"),
    "source_path": ("构建时源位置（历史绝对路径，仅证据）", "path"),
    "staged_path": ("构建时 staging 路径（仅证据）", "path"),
    "completeness": ("本轮 CheckM2 完整度", "percent 0-100"),
    "contamination": ("本轮 CheckM2 污染度", "percent 0-100"),
    "qc_pass": ("质量过滤结果（代表均为 true）", "bool"),
    "qc_reason": ("质量过滤原因（代表均为 pass）", "categorical"),
    "study_id": ("主记录归属研究（歧义时须结合 metadata_status）", "categorical"),
    "study_name": ("来源研究/资源名称", "text"),
    "accession_or_doi": ("来源标识（可多个，分号分隔）", "id/doi"),
    "upstream_genome_id": ("可匹配的上游基因组 ID", "id"),
    "upstream_sample_id": ("上游样本 ID", "id"),
    "upstream_cluster_id": ("上游簇 ID（非本次 dRep 簇）", "id"),
    "upstream_accession": ("上游公共数据库 accession", "accession"),
    "traceability_level": ("追溯层级 genome/sample/dataset", "categorical"),
    "metadata_status": ("匹配状态（唯一/多行/多来源/仅集合）", "categorical"),
    "metadata_match_method": ("匹配方法", "categorical"),
    "source_metadata_file": ("原表位置（按 provenance 归档查找）", "path"),
    "source_metadata_row": ("原表行号/行定位证据", "row locator"),
    "alternative_study_ids": ("其他可能研究归属（歧义证据）", "id list"),
    "upstream_completeness": ("上游完整度原值（不用于本轮 QC）", "upstream numeric"),
    "upstream_contamination": ("上游污染度原值", "upstream numeric"),
    "upstream_gc_content": ("上游 GC 含量原值（标度以原表为准）", "upstream numeric"),
    "upstream_n50": ("上游 N50 原值", "upstream bp"),
    "upstream_genome_size": ("上游基因组大小原值", "upstream bp"),
    "upstream_contig_number": ("上游 contig 数原值", "upstream count"),
    "taxonomy_gtdb": ("继承 GTDB 分类字符串（版本可能不统一）", "taxonomy string"),
    "taxonomy_ncbi": ("继承 NCBI 分类字符串", "taxonomy string"),
    "country": ("上游国家/地区字段（无统一词表）", "free text"),
    "gender": ("上游样本性别字段（保留原记录，不推断）", "categorical"),
    "feed": ("上游饮食/喂养字段（定义看来源表）", "free text"),
    "age": ("上游年龄原值（单位随研究不同，不可跨研究比较）", "mixed"),
    "group": ("上游研究分组（定义以原研究为准）", "free text"),
    "latitude": ("纬度", "decimal degrees"),
    "longitude": ("经度", "decimal degrees"),
    "isolation_source": ("上游分离/环境来源描述", "free text"),
    "collection_date": ("上游采样日期原值（可能仅年份/范围）", "date text"),
    "metadata_extra_json": ("未展开上游补充字段 JSON", "json"),
}
comp_rows = []
for c in cols:
    n_nonempty = cur.execute(
        f"SELECT COUNT(*) FROM genomes WHERE \"{c}\" IS NOT NULL AND \"{c}\"!=''").fetchone()[0]
    top = cur.execute(
        f"SELECT \"{c}\", COUNT(*) k FROM genomes WHERE \"{c}\" IS NOT NULL AND \"{c}\"!='' "
        f"GROUP BY 1 ORDER BY k DESC LIMIT 3").fetchall()
    meaning, unit = FIELD_MEANING.get(c, ("待补充", ""))
    comp_rows.append([c, unit, meaning, n_nonempty, overview["n"] - n_nonempty,
                      round(100 * (overview["n"] - n_nonempty) / overview["n"], 2),
                      " | ".join(str(t[0])[:60] for t in top)])
dump_tsv("metadata_completeness_49cols.tsv",
         ["field", "unit_or_scale", "meaning", "non_missing", "missing", "missing_pct",
          "top_values"], comp_rows)

# study × 关键字段覆盖率热图
HEAT_FIELDS = ["upstream_genome_id", "upstream_sample_id", "upstream_accession",
               "taxonomy_gtdb", "taxonomy_ncbi", "country", "latitude", "longitude",
               "isolation_source", "collection_date", "gender", "feed", "age", "group",
               "metadata_extra_json", "alternative_study_ids", "upstream_gc_content"]
heat = []
cur2 = con.cursor()
for study, n in cur.execute("SELECT study_id, COUNT(*) FROM genomes GROUP BY 1 ORDER BY 2 DESC").fetchall():
    rowd = {"study_id": study, "n": n}
    for f in HEAT_FIELDS:
        if f == "isolation_source":
            k = cur2.execute("SELECT COUNT(*) FROM genomes WHERE study_id=? AND isolation_source!='' AND isolation_source!='--'", (study,)).fetchone()[0]
        else:
            k = cur2.execute(f"SELECT COUNT(*) FROM genomes WHERE study_id=? AND \"{f}\" IS NOT NULL AND \"{f}\"!=''", (study,)).fetchone()[0]
        rowd[f] = round(100 * k / n, 2)
    heat.append(rowd)
dump_tsv("metadata_coverage_heatmap.tsv", ["study_id", "n"] + HEAT_FIELDS,
         [[r["study_id"], r["n"]] + [r[f] for f in HEAT_FIELDS] for r in heat])
dump_json("metadata_coverage_heatmap.json", {"fields": HEAT_FIELDS, "rows": heat})

# metadata_status × traceability
ms = list(cur.execute("""SELECT metadata_status, traceability_level, COUNT(*) n
    FROM genomes GROUP BY 1,2 ORDER BY 1,2"""))
dump_tsv("metadata_status_traceability_matrix.tsv",
         ["metadata_status", "traceability_level", "count"],
         [[r[0], r[1], r[2]] for r in ms])
alt = cur.execute("SELECT COUNT(*) FROM genomes WHERE alternative_study_ids!=''").fetchone()[0]
alt_top = list(cur.execute("""SELECT alternative_study_ids, COUNT(*) c FROM genomes
    WHERE alternative_study_ids!='' GROUP BY 1 ORDER BY c DESC LIMIT 20"""))
dump_tsv("alternative_study_ids_top.tsv", ["alternative_study_ids", "count"],
         [[r[0], r[1]] for r in alt_top])
mm = list(cur.execute("""SELECT metadata_match_method, study_id, COUNT(*) n FROM genomes
    GROUP BY 1,2 ORDER BY 1, n DESC"""))
dump_tsv("match_method_by_study.tsv", ["metadata_match_method", "study_id", "count"],
         [[r[0], r[1], r[2]] for r in mm])
smf = list(cur.execute("""SELECT source_metadata_file, COUNT(*) c FROM genomes
    GROUP BY 1 ORDER BY c DESC LIMIT 30"""))
dump_tsv("source_metadata_file_counts.tsv", ["source_metadata_file", "count"],
         [[r[0], r[1]] for r in smf])

# 上游 GC（按 study 标度检测）
log("== upstream GC ==")
gc_stats = {}
for study, in cur.execute("SELECT DISTINCT study_id FROM genomes").fetchall():
    vals = []
    bp_equal = 0
    for v, bp in cur2.execute("SELECT upstream_gc_content, total_bp FROM genomes WHERE study_id=? AND upstream_gc_content!=''", (study,)):
        try:
            fv = float(v)
        except ValueError:
            continue
        if fv == bp:
            bp_equal += 1
        vals.append(fv)
    if not vals:
        continue
    if bp_equal == len(vals):
        gc_stats[study] = {"n": len(vals), "anomaly": "field_equals_total_bp",
                           "evidence": f"全部 {len(vals)} 行 upstream_gc_content == total_bp",
                           "interpretation": "该字段实际为基因组大小(bp)，上游列错位；不作为 GC 使用"}
        continue
    vals.sort()
    scale = "fraction(0-1)" if max(vals) <= 1.0 else "percent(0-100)"
    norm = [v * 100 if scale.startswith("fraction") else v for v in vals]
    gc_stats[study] = {"n": len(vals), "raw_scale_detected": scale,
                       "gc_percent_mean": round(sum(norm) / len(norm), 2),
                       "gc_percent_p05": round(pct(norm, 0.05), 2),
                       "gc_percent_median": round(pct(norm, 0.5), 2),
                       "gc_percent_p95": round(pct(norm, 0.95), 2)}
dump_json("upstream_gc_stats.json", gc_stats)

# SPIRE extra_json GC（上游字段，独立于 upstream_gc_content 列）
spire_gc = []
for (s,) in cur.execute("SELECT metadata_extra_json FROM genomes WHERE study_id='spire_2024'"):
    try:
        v = float(json.loads(s).get("GC_Content", ""))
        spire_gc.append(v * 100 if v <= 1 else v)
    except (ValueError, TypeError, json.JSONDecodeError):
        pass
spire_gc.sort()
dump_json("spire_extra_gc.json",
          {"n": len(spire_gc), "mean": round(sum(spire_gc) / len(spire_gc), 2),
           "median": round(pct(spire_gc, 0.5), 2),
           "p05": round(pct(spire_gc, 0.05), 2), "p95": round(pct(spire_gc, 0.95), 2),
           "source": "metadata_extra_json.GC_Content（SPIRE 上游报告值）"})

con.close()
log("DONE 01_catalog_audit")
_logf.close()
