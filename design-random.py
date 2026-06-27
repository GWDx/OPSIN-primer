#!/usr/bin/env python3
"""
随机引物诊断 — 展示乱选引物的常见问题

从 Exon 5 区域随机抽取 10 个引物对，
诊断 Tm、GC、二聚体、发夹等问题。
"""

from pathlib import Path
import random

import gffutils
import primer3
from Bio import SeqIO
from Bio.Seq import Seq

data = Path(__file__).parent / "data"

# ── 加载目标区域 ──
lw_seq = str(next(SeqIO.parse(data / "OPN1LW" / "gene.fna", "fasta")).seq).upper()

db = gffutils.create_db(
    str(data / "OPN1LW.gff"),
    dbfn=":memory:",
    force=True,
    keep_order=True,
    merge_strategy="merge",
    disable_infer_transcripts=True,
    disable_infer_genes=True,
)
gene = list(db.features_of_type("gene"))[0]
exons = sorted(db.children(gene.id, featuretype="exon"), key=lambda e: e.start)
offset = gene.start - 1

e4_end = exons[3].end - offset
e5_start = exons[4].start - offset
e5_end = exons[4].end - offset
e6_start = exons[5].start - offset

target = (lw_seq[e4_end:e5_start - 1] + lw_seq[e5_start - 1:e5_end] + lw_seq[e5_end:e6_start - 1])

# ── 随机选 10 对引物并评估 ──
random.seed(42)
print(f"  目标区: Intron4+Exon5+Intron5 = {len(target)} bp")
print()
print(f"  {'#':<3} {'Forward':<22} {'Tm':>4} {'GC%':>4} | {'Reverse':<22} {'Tm':>4} {'GC%':>4}  问题")
print(f"  {'-'*3} {'-'*22} {'-'*4} {'-'*4}-+-{'-'*22} {'-'*4} {'-'*4}  {'-'*30}")

for i in range(20):
    start = random.randint(0, len(target) - 20)
    fwd = target[start:start + 20]
    start2 = random.randint(start + 30, min(start + 400, len(target) - 20))
    rev = str(Seq(target[start2:start2 + 20]).reverse_complement())

    tm_f = primer3.calc_tm(fwd)
    tm_r = primer3.calc_tm(rev)
    gc_f = (fwd.count("G") + fwd.count("C")) / 20 * 100
    gc_r = (rev.count("G") + rev.count("C")) / 20 * 100

    dimer = primer3.calc_heterodimer(fwd, rev)
    hp_f = primer3.calc_hairpin(fwd)
    hp_r = primer3.calc_hairpin(rev)

    issues = []
    if tm_f < 50 or tm_f > 65:
        issues.append(f"Tm_f={tm_f:.0f}°")
    if tm_r < 50 or tm_r > 65:
        issues.append(f"Tm_r={tm_r:.0f}°")
    if abs(tm_f - tm_r) > 5:
        issues.append(f"ΔTm={abs(tm_f - tm_r):.0f}")
    if gc_f < 30 or gc_f > 70:
        issues.append(f"GC_f={gc_f:.0f}%")
    if gc_r < 30 or gc_r > 70:
        issues.append(f"GC_r={gc_r:.0f}%")
    if dimer.tm > 30:
        issues.append(f"二聚={dimer.tm:.0f}°")
    if hp_f.tm > 30:
        issues.append(f"发夹F={hp_f.tm:.0f}°")
    if hp_r.tm > 30:
        issues.append(f"发夹R={hp_r.tm:.0f}°")

    flags = ", ".join(issues) if issues else "✅ 可用"
    print(f"  {i+1:<3} {fwd:<22} {tm_f:>4.0f} {gc_f:>4.0f}% | "
          f"{rev:<22} {tm_r:>4.0f} {gc_r:>4.0f}%  {flags}")

print()
print("  说明: Tm 58-62°C, GC 40-60%, ΔTm ≤ 3°C, 二聚/发夹 Tm < 30°C 为合格")
