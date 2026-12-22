#!/usr/bin/env python3
"""MAGdb v1.0.0 只读审计 03：残余冗余、字节相同 FASTA、输入级精确重复。

- manifests/redundant_pairs.tsv      skani -n 2 稀疏审计检出的 134,230 对
- manifests/identical_fasta_files.tsv 发布内容哈希相同文件组
- manifests/exact_duplicates.tsv     输入级精确重复登记（430,279 行）
- index/catalog.sqlite               genome_id → study/dataset（mode=ro）
"""
import csv
import json
import os
import sqlite3
import time
from collections import Counter, defaultdict

RELEASE = "__CA_CATALOGUE__"
OUT = "__CA_PROFILE__"
TABLES = os.path.join(OUT, "tables")
AUDIT = os.path.join(OUT, "audit")
LOG = os.path.join(OUT, "logs", "03_redundancy_audit.log")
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


def stream(path):
    with open(path, encoding="utf-8", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


con = sqlite3.connect(f"file:{RELEASE}/index/catalog.sqlite?mode=ro", uri=True)
cur = con.cursor()
meta = {g: (s, d) for g, s, d in cur.execute("SELECT genome_id, study_id, dataset_id FROM genomes")}
con.close()

# ---------------------------------------------------------------- 残余冗余对
log("== redundant_pairs.tsv ==")
ani_hist = Counter()
af_hist = Counter()
genomes_involved = set()
study_pairs = Counter()
cross_dataset = 0
cross_study = 0
same_study = Counter()
n = 0
ani_min, ani_max = 100.0, 0.0
for r in stream(f"{RELEASE}/manifests/redundant_pairs.tsv"):
    n += 1
    a, b = r["genome_a"], r["genome_b"]
    ani = float(r["ani"])
    af = max(float(r["af_ref"]), float(r["af_query"]))
    ani_hist[min(int(ani // 1) * 1, 99)] += 1
    af_hist[min(int(af // 10) * 10, 90)] += 1
    ani_min = min(ani_min, ani)
    ani_max = max(ani_max, ani)
    genomes_involved.add(a)
    genomes_involved.add(b)
    sa, da = meta.get(a, ("(absent)", "(absent)"))
    sb, db = meta.get(b, ("(absent)", "(absent)"))
    if da != db:
        cross_dataset += 1
    if sa != sb:
        cross_study += 1
        study_pairs[tuple(sorted((sa, sb)))] += 1
    else:
        same_study[sa] += 1
    if n % 50000 == 0:
        log(f"  pairs {n}")
dump_json("residual_redundancy_stats.json",
          {"pairs": n, "genomes_involved": len(genomes_involved),
           "ani_range": [ani_min, ani_max],
           "ani_hist_1pct": dict(sorted(ani_hist.items())),
           "af_larger_hist_10pct": dict(sorted(af_hist.items())),
           "cross_dataset_pairs": cross_dataset, "cross_study_pairs": cross_study,
           "same_study_pairs": dict(same_study.most_common()),
           "method": "skani 0.2.2 -n 2 最近邻稀疏审计；ANI>=95 且 max(AF_ref,AF_query)>=30；非穷举"})
dump_tsv("residual_cross_study_pairs.tsv", ["study_a", "study_b", "pairs"],
         [[a, b, k] for (a, b), k in study_pairs.most_common()])

# ---------------------------------------------------------------- 字节相同 FASTA
log("== identical_fasta_files.tsv ==")
groups = defaultdict(list)
for r in stream(f"{RELEASE}/manifests/identical_fasta_files.tsv"):
    groups[r["sha256"]].append(r["genome_id"])
gsize = Counter(len(v) for v in groups.values())
extra = sum(len(v) - 1 for v in groups.values())
pair_studies = Counter()
for sha, ids in groups.items():
    sts = sorted({meta.get(g, ("?",))[0] for g in ids})
    pair_studies[tuple(sts)] += 1
dump_json("identical_fasta_stats.json",
          {"groups": len(groups), "group_size_distribution": dict(gsize),
           "extra_identical_files": extra,
           "study_combinations_top": [{"studies": list(k), "groups": v}
                                      for k, v in pair_studies.most_common(20)],
           "note": "字节级 SHA-256 相同；仅报告，不改变 dRep 代表选择"})
dump_tsv("identical_fasta_study_combinations.tsv", ["study_combination", "groups"],
         [[";".join(k), v] for k, v in pair_studies.most_common()])

# ---------------------------------------------------------------- 输入级精确重复
log("== exact_duplicates.tsv ==")
sel = Counter()
ds_sel = defaultdict(Counter)
dup_groups = Counter()
n = 0
for r in stream(f"{RELEASE}/manifests/exact_duplicates.tsv"):
    n += 1
    s = r["selected_for_qc"] == "true"
    sel["selected" if s else "not_selected"] += 1
    ds_sel[r["dataset_id"]]["selected" if s else "not_selected"] += 1
    if not s:
        dup_groups[r["exact_representative_genome_id"]] += 1
    if n % 100000 == 0:
        log(f"  exact_duplicates rows {n}")
dump_json("exact_duplicates_input_stats.json",
          {"rows": n, "selection": dict(sel),
           "per_dataset": {k: dict(v) for k, v in ds_sel.items()},
           "distinct_dup_target_groups": len(dup_groups),
           "note": "本表为输入级登记：全部 430,279 行 selected_for_qc=true 且指向自身，"
                   "本轮未做输入级精确去重（run_config: content_hashing=disabled）"})
log("DONE 03_redundancy_audit")
_logf.close()
