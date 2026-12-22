#!/usr/bin/env python3
"""MAGdb v1.0.0 只读审计 02：流式审计输入/QC/两轮去冗余成员链路。

数据源（全部只读流式，不整表载入内存）：
- manifests/qc_all.tsv            430,279 输入 QC
- manifests/genomes_metadata.tsv  430,279 输入 metadata
- manifests/cluster_membership.tsv 394,758 QC-pass → 最终代表两轮链路
- index/catalog.sqlite            代表主键核对（mode=ro）
"""
import csv
import json
import os
import sqlite3
import sys
import time
from collections import Counter, defaultdict

RELEASE = "__CA_CATALOGUE__"
OUT = "__CA_PROFILE__"
TABLES = os.path.join(OUT, "tables")
AUDIT = os.path.join(OUT, "audit")
LOG = os.path.join(OUT, "logs", "02_input_qc_membership.log")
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


# ---------------------------------------------------------------- QC 全体输入
log("== qc_all.tsv ==")
ds_qc = defaultdict(Counter)
reasons = Counter()
comp_all = Counter()
comp_fail = Counter()
cont_fail = Counter()
n = 0
for r in stream(f"{RELEASE}/manifests/qc_all.tsv"):
    n += 1
    ds = r["dataset_id"]
    ok = r["qc_pass"] == "true"
    ds_qc[ds]["input"] += 1
    ds_qc[ds]["pass" if ok else "fail"] += 1
    reasons[r["qc_reason"]] += 1
    try:
        c = float(r["completeness"])
        comp_all[min(int(c // 10) * 10, 90)] += 1
        if not ok:
            comp_fail[min(int(c // 10) * 10, 90)] += 1
            k = float(r["contamination"])
            cont_fail[min(int(k // 5) * 5, 50)] += 1
    except ValueError:
        reasons["(unparseable completeness)"] += 1
    if n % 100000 == 0:
        log(f"  qc rows {n}")
dump_json("qc_input_audit.json",
          {"rows": n, "per_dataset": {k: dict(v) for k, v in ds_qc.items()},
           "qc_reason_counts": dict(reasons.most_common()),
           "completeness_hist_all_decade": dict(sorted(comp_all.items())),
           "completeness_hist_failed_decade": dict(sorted(comp_fail.items())),
           "contamination_hist_failed_5pct": dict(sorted(cont_fail.items()))})
dump_tsv("qc_per_dataset_verified.tsv", ["dataset_id", "input", "qc_pass", "qc_fail"],
         [[k, v["input"], v["pass"], v["fail"]] for k, v in sorted(ds_qc.items())])

# ---------------------------------------------------------------- 输入 metadata
log("== genomes_metadata.tsv ==")
member_info = {}          # genome_id -> (study_id, dataset_id, metadata_status) 仅 QC-pass
study_input = Counter()
status_input = Counter()
trace_input = Counter()
alt_input = 0
n = 0
for r in stream(f"{RELEASE}/manifests/genomes_metadata.tsv"):
    n += 1
    study_input[r["study_id"]] += 1
    status_input[r["metadata_status"]] += 1
    trace_input[r["traceability_level"]] += 1
    if r["alternative_study_ids"]:
        alt_input += 1
    if r["qc_pass"] == "true":
        member_info[r["genome_id"]] = (r["study_id"], r["dataset_id"], r["metadata_status"])
    if n % 100000 == 0:
        log(f"  metadata rows {n}")
dump_json("input_metadata_audit.json",
          {"rows": n, "study_input_counts": dict(study_input.most_common()),
           "metadata_status_input": dict(status_input.most_common()),
           "traceability_input": dict(trace_input.most_common()),
           "alternative_study_ids_nonempty_input": alt_input,
           "qc_pass_members_indexed": len(member_info)})
dump_tsv("study_input_counts_verified.tsv", ["study_id", "input_count"],
         study_input.most_common())

# ---------------------------------------------------------------- 成员链路
log("== cluster_membership.tsv ==")
clusters = defaultdict(lambda: {"size": 0, "studies": Counter(), "datasets": Counter()})
elim = Counter()
r1_reps = set()
r1_batches = set()
r2_batches = set()
member_ids = set()
n = 0
for r in stream(f"{RELEASE}/manifests/cluster_membership.tsv"):
    n += 1
    gid = r["genome_id"]
    final = r["final_representative_id"]
    member_ids.add(gid)
    elim[r["eliminated_round"]] += 1
    r1_reps.add(r["round_1_representative_id"])
    r1_batches.add(r["round_1_batch"])
    r2_batches.add(r["round_2_batch"])
    info = member_info.get(gid)
    if info is None:
        elim["(member not found in genomes_metadata qc_pass)"] += 1
        st, ds = "(unknown)", "(unknown)"
    else:
        st, ds = info[0], info[1]
    c = clusters[final]
    c["size"] += 1
    c["studies"][st] += 1
    c["datasets"][ds] += 1
    if n % 100000 == 0:
        log(f"  membership rows {n}")

size_hist = Counter()
multi_study = 0
multi_dataset = 0
study_pairs = Counter()
rep_study_mixed = Counter()
largest = []
study_cluster_presence = Counter()
study_member_total = Counter()
for final, c in clusters.items():
    s = c["size"]
    if s == 1:
        size_hist["1"] += 1
    elif s == 2:
        size_hist["2"] += 1
    elif s <= 5:
        size_hist["3-5"] += 1
    elif s <= 10:
        size_hist["6-10"] += 1
    elif s <= 50:
        size_hist["11-50"] += 1
    elif s <= 100:
        size_hist["51-100"] += 1
    else:
        size_hist[">100"] += 1
    studies = [x for x in c["studies"] if x != "(unknown)"]
    for st in studies:
        study_cluster_presence[st] += 1
        study_member_total[st] += c["studies"][st]
    if len(studies) >= 2:
        multi_study += 1
        for i in range(len(studies)):
            for j in range(i + 1, len(studies)):
                study_pairs[tuple(sorted((studies[i], studies[j])))] += 1
    if len(c["datasets"]) >= 2:
        multi_dataset += 1
    largest.append((s, final, dict(c["studies"]), dict(c["datasets"])))
largest.sort(key=lambda x: -x[0])

dump_json("cluster_stats.json",
          {"membership_rows": n,
           "final_representatives": len(clusters),
           "round1_distinct_representatives": len(r1_reps),
           "round1_batches": len(r1_batches), "round2_batches": len(r2_batches),
           "eliminated_round_counts": dict(elim.most_common()),
           "cluster_size_distribution": dict(size_hist),
           "multi_study_clusters": multi_study,
           "cross_dataset_clusters": multi_dataset,
           "max_cluster_size": largest[0][0] if largest else 0,
           "study_cluster_presence": dict(study_cluster_presence.most_common()),
           "study_member_totals": dict(study_member_total.most_common())})
dump_tsv("cluster_size_distribution.tsv", ["cluster_size_band", "clusters"],
         [[k, size_hist[k]] for k in ["1", "2", "3-5", "6-10", "11-50", "51-100", ">100"]])
dump_tsv("multi_source_study_pairs.tsv", ["study_a", "study_b", "shared_clusters"],
         [[a, b, k] for (a, b), k in study_pairs.most_common()])
dump_tsv("largest_clusters_top50.tsv",
         ["final_representative_id", "cluster_size", "member_studies_json", "member_datasets_json"],
         [[f, s, json.dumps(st, ensure_ascii=False), json.dumps(ds, ensure_ascii=False)]
          for s, f, st, ds in largest[:50]])

# ---------------------------------------------------------------- 一致性核对
log("== consistency checks ==")
con = sqlite3.connect(f"file:{RELEASE}/index/catalog.sqlite?mode=ro", uri=True)
cur = con.cursor()
catalog_ids = {r[0] for r in cur.execute("SELECT genome_id FROM genomes")}
sqlite_members = {r[0]: r[1] for r in cur.execute("SELECT genome_id, final_representative_id FROM membership")}
con.close()
final_set = set(clusters.keys())
checks = {
    "catalog_genomes": len(catalog_ids),
    "membership_final_reps_equal_catalog_ids": final_set == catalog_ids,
    "membership_rows_equal_sqlite_membership": len(member_ids) == len(sqlite_members),
    "member_ids_equal_qc_pass_indexed": member_ids == set(member_info.keys()),
    "sqlite_membership_mapping_matches_tsv_sample": None,
    "round1_rep_count_expected_385225": len(r1_reps) == 385225,
    "final_rep_count_expected_361940": len(clusters) == 361940,
    "membership_rows_expected_394758": n == 394758,
}
# 全量核对 SQLite membership 与 TSV 链路（重新流式比对）
tsv_map = {}
for r in stream(f"{RELEASE}/manifests/cluster_membership.tsv"):
    tsv_map[r["genome_id"]] = r["final_representative_id"]
mismatch_map = sum(1 for g, f in sqlite_members.items() if tsv_map.get(g) != f)
checks["sqlite_membership_mapping_mismatches"] = mismatch_map
checks["sqlite_membership_mapping_matches_tsv"] = mismatch_map == 0
dump_json("membership_consistency.json", checks)
log(f"consistency: {checks}")
log("DONE 02_input_qc_membership")
_logf.close()
