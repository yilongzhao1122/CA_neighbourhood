#!/usr/bin/env python3
"""MAGdb v1.0.0 只读审计 04：genomes/ FASTA 资源核验。

全量部分仅用目录扫描 + catalog 元数据比对（不读序列内容）：
- 文件总数、缺失/多余文件、字节大小一致性、是否均为独立普通文件（非软链接）。
抽样部分（流式读取，记录进度）：
- 24 个随机文件 SHA-256 与 catalog 比对（seed=42）。
- 每 study 分层抽样共 ~120 个文件：重新计数 contigs/total_bp/GC，与 catalog 比对。
不重算全库 N50/GC（catalog 已有 inventory N50；GC 仅上游字段+本抽样）。
"""
import hashlib
import json
import os
import random
import sqlite3
import time
from collections import defaultdict

RELEASE = "__CA_CATALOGUE__"
OUT = "__CA_PROFILE__"
TABLES = os.path.join(OUT, "tables")
AUDIT = os.path.join(OUT, "audit")
LOG = os.path.join(OUT, "logs", "04_fasta_verify.log")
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


con = sqlite3.connect(f"file:{RELEASE}/index/catalog.sqlite?mode=ro", uri=True)
cur = con.cursor()
log("loading catalog index ...")
catalog = {}
for gid, fp, sb, sha, ct, bp, study in cur.execute(
        "SELECT genome_id, fasta_path, size_bytes, sha256, contigs, total_bp, study_id FROM genomes"):
    catalog[gid] = {"fasta_path": fp, "size_bytes": sb, "sha256": sha,
                    "contigs": ct, "total_bp": bp, "study_id": study}
con.close()
log(f"catalog rows: {len(catalog)}")

# ---------------------------------------------------------------- 目录全量扫描
log("scanning genomes/ (single scandir pass) ...")
actual = {}
symlinks = []
nonregular = []
n = 0
with os.scandir(f"{RELEASE}/genomes") as it:
    for entry in it:
        n += 1
        if entry.is_symlink():
            symlinks.append(entry.name)
        elif not entry.is_file(follow_symlinks=False):
            nonregular.append(entry.name)
        actual[entry.name] = entry.stat(follow_symlinks=False).st_size
        if n % 50000 == 0:
            log(f"  scanned {n}")
log(f"scan complete: {n} entries")

expected = {os.path.basename(v["fasta_path"]): gid for gid, v in catalog.items()}
missing = sorted(set(expected) - set(actual))
extra = sorted(set(actual) - set(expected))
size_mismatch = []
for name, gid in expected.items():
    if name in actual and actual[name] != catalog[gid]["size_bytes"]:
        size_mismatch.append([gid, name, catalog[gid]["size_bytes"], actual[name]])
exts = defaultdict(int)
for name in actual:
    exts[os.path.splitext(name)[1]] += 1
dump_json("fasta_verification.json",
          {"catalog_rows": len(catalog), "directory_entries": n,
           "extension_counts": dict(exts),
           "missing_files": len(missing), "extra_files": len(extra),
           "size_mismatches": len(size_mismatch),
           "symlinks": len(symlinks), "nonregular_files": len(nonregular),
           "all_independent_regular_files": len(symlinks) == 0 and len(nonregular) == 0,
           "missing_examples": missing[:20], "extra_examples": extra[:20],
           "size_mismatch_examples": size_mismatch[:20]})
if missing:
    with open(f"{TABLES}/fasta_missing_files.tsv", "w") as f:
        f.write("filename\tgenome_id\n")
        for name in missing:
            f.write(f"{name}\t{expected[name]}\n")
if extra:
    with open(f"{TABLES}/fasta_extra_files.tsv", "w") as f:
        f.write("filename\tsize_bytes\n")
        for name in extra:
            f.write(f"{name}\t{actual[name]}\n")

# ---------------------------------------------------------------- SHA-256 抽样
log("SHA-256 spot check (24 random files, seed=42) ...")
rng = random.Random(42)
sha_sample = rng.sample(sorted(catalog), 24)
sha_results = []
for i, gid in enumerate(sha_sample, 1):
    path = os.path.join(RELEASE, catalog[gid]["fasta_path"])
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    ok = h.hexdigest() == catalog[gid]["sha256"]
    sha_results.append({"genome_id": gid, "sha256_match": ok})
    log(f"  [{i}/24] {gid[:60]} match={ok}")
dump_json("fasta_sha256_spotcheck.json",
          {"sample_size": len(sha_results), "seed": 42,
           "all_match": all(r["sha256_match"] for r in sha_results),
           "results": sha_results})

# ---------------------------------------------------------------- 序列抽样核验
log("sequence sample check (stratified ~120 genomes) ...")
by_study = defaultdict(list)
for gid, v in catalog.items():
    by_study[v["study_id"]].append(gid)
sample = []
rng2 = random.Random(2026)
for study, gids in sorted(by_study.items()):
    k = max(3, round(120 * len(gids) / len(catalog)))
    sample.extend(rng2.sample(gids, min(k, len(gids))))
seq_results = []
for i, gid in enumerate(sample, 1):
    v = catalog[gid]
    path = os.path.join(RELEASE, v["fasta_path"])
    nseq = 0
    total = 0
    gc = 0
    at = 0
    other = 0
    with open(path, "rb") as f:
        for line in f:
            if line.startswith(b">"):
                nseq += 1
                continue
            s = line.strip()
            total += len(s)
            gc += s.count(b"G") + s.count(b"g") + s.count(b"C") + s.count(b"c")
            at += s.count(b"A") + s.count(b"a") + s.count(b"T") + s.count(b"t")
            other += len(s) - (s.count(b"G") + s.count(b"g") + s.count(b"C") + s.count(b"c")
                               + s.count(b"A") + s.count(b"a") + s.count(b"T") + s.count(b"t"))
    gc_pct = round(100 * gc / total, 2) if total else None
    seq_results.append({
        "genome_id": gid, "study_id": v["study_id"],
        "contigs_catalog": v["contigs"], "contigs_recount": nseq,
        "contigs_match": nseq == v["contigs"],
        "total_bp_catalog": v["total_bp"], "total_bp_recount": total,
        "bp_match": total == v["total_bp"],
        "gc_percent_sampled": gc_pct, "ambiguous_bases": other})
    if i % 20 == 0:
        log(f"  [{i}/{len(sample)}] recounted")
dump_json("fasta_sequence_sample.json",
          {"sample_size": len(seq_results), "seed": 2026,
           "contigs_all_match": all(r["contigs_match"] for r in seq_results),
           "bp_all_match": all(r["bp_match"] for r in seq_results),
           "note": "GC 为抽样实测值，仅用于示例性分布，不代表全库重算"})
with open(f"{TABLES}/fasta_sequence_sample_checks.tsv", "w", encoding="utf-8") as f:
    f.write("genome_id\tstudy_id\tcontigs_catalog\tcontigs_recount\tcontigs_match\t"
            "total_bp_catalog\ttotal_bp_recount\tbp_match\tgc_percent_sampled\tambiguous_bases\n")
    for r in seq_results:
        f.write("\t".join(str(r[k]) for k in
                          ["genome_id", "study_id", "contigs_catalog", "contigs_recount",
                           "contigs_match", "total_bp_catalog", "total_bp_recount",
                           "bp_match", "gc_percent_sampled", "ambiguous_bases"]) + "\n")
log(f"written tables/fasta_sequence_sample_checks.tsv ({len(seq_results)} rows)")
log("DONE 04_fasta_verify")
_logf.close()
