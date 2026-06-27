#!/usr/bin/env python3
"""
对比 OPN1MW / OPN1MW2 / OPN1MW3 的 gene 序列差异（含内含子）。

以 OPN1MW 为参考，识别替换、插入、删除，
按外显子/内含子分组展示。
"""

from pathlib import Path

import gffutils
from Bio import Align, SeqIO

TARGETS = ["OPN1LW", "OPN1MW2", "OPN1MW3"]


def load_gene(data_dir: Path, label: str) -> str:
    """加载基因序列，取第一条记录 (GRCh38)。"""
    path = data_dir / label / "gene.fna"
    records = list(SeqIO.parse(path, "fasta"))
    return str(records[0].seq).upper()


def load_gene_features(gff_path: str) -> list[dict]:
    """从 GFF 提取 exon/intron 区间 (基因内 1-based 坐标)。"""
    db = gffutils.create_db(
        str(gff_path),
        dbfn=":memory:",
        force=True,
        keep_order=True,
        merge_strategy="merge",
        disable_infer_transcripts=True,
        disable_infer_genes=True,
    )
    genes = list(db.features_of_type("gene"))
    gene = genes[0]
    offset = gene.start - 1
    exons = sorted(db.children(gene.id, featuretype="exon"), key=lambda e: e.start)

    regions = []
    prev_end = None
    for i, e in enumerate(exons):
        regions.append({
            "type": "exon",
            "label": f"Exon {i+1}",
            "start": e.start - offset,
            "end": e.end - offset,
        })
        if i > 0:
            istart = prev_end + 1
            iend = e.start - 1
            regions.append({
                "type": "intron",
                "label": f"Intron {i}",
                "start": istart - offset,
                "end": iend - offset,
            })
        prev_end = e.end
    return sorted(regions, key=lambda r: r["start"])


def find_feature(features: list[dict], pos: int) -> str:
    """返回 pos (1-based) 所在的 feature 名称。"""
    for f in features:
        if f["start"] <= pos <= f["end"]:
            return f["label"]
    return "?"


def diff_pairwise(ref: str, ref_label: str, qry: str, qry_label: str, features: list[dict]):
    """对 ref↔qry 做全局比对，合并相邻同类差异为区段。"""

    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -1
    aligner.extend_gap_score = -1

    aln = aligner.align(ref, qry)[0]
    aligned_ref, aligned_qry = aln

    # 逐列扫描，收集差异
    raw = []
    ref_pos = 0
    for r, q in zip(aligned_ref, aligned_qry):
        if r != "-":
            ref_pos += 1
        if r == q:
            continue
        elif r == "-":
            raw.append(("ins", ref_pos, r, q))
        elif q == "-":
            raw.append(("del", ref_pos, r, q))
        else:
            raw.append(("sub", ref_pos, r, q))

    # 合并相邻同类 (ref_pos 连续才合并)
    blocks = []
    for kind, pos, rbase, qbase in raw:
        if (blocks and blocks[-1]["type"] == kind and kind != "sub" and pos == blocks[-1]["ref_end"] + 1):
            b = blocks[-1]
            if kind == "del":
                b["ref_end"] = pos
            b["ref_seq"] += rbase if rbase != "-" else ""
            b["qry_seq"] += qbase if qbase != "-" else ""
            b["len"] += 1
        else:
            b = {
                "type": kind,
                "ref_start": pos if kind != "ins" else 0,
                "ref_end": pos if kind != "ins" else 0,
                "ref_seq": rbase if rbase != "-" else "",
                "qry_seq": qbase if qbase != "-" else "",
                "len": 1,
            }
            if kind == "ins":
                b["ref_start"] = blocks[-1]["ref_end"] if blocks and blocks[-1]["type"] != "ins" else 0
            blocks.append(b)

    # 二次合并：insertion 在同一 feature 内合并为区段
    merged = []
    for b in blocks:
        ref_pos = b["ref_start"] if b["type"] != "ins" else max(b["ref_start"], 1)
        feat = find_feature(features, ref_pos) or "?"
        if (merged and merged[-1]["type"] == b["type"]
                and b["type"] == "ins"
                and find_feature(features, max(merged[-1]["ref_start"], 1)) == feat):
            prev = merged[-1]
            prev["ref_seq"] += b["ref_seq"]
            prev["qry_seq"] += b["qry_seq"]
            prev["len"] += b["len"]
            prev["feature"] = feat
        else:
            b["feature"] = feat
            merged.append(b)
    blocks = merged

    # 纠正插入的 ref_start
    for b in blocks:
        if b["type"] == "ins" and b["ref_start"] == 0:
            b["ref_start"] = 1

    # 按参考位置排序
    def _sort_key(b):
        if b["type"] == "ins":
            return (b["ref_start"], 1)  # 插入排在删除之后
        return (b["ref_start"], 0)

    blocks.sort(key=_sort_key)

    # ─────── 按 feature 分组统计 ───────
    from collections import defaultdict
    feat_summary: dict[str, dict] = defaultdict(lambda: {"del": 0, "ins": 0, "sub": 0})
    feat_detail: dict[str, list] = defaultdict(list)

    for b in blocks:
        kind = b["type"]
        ref_pos = b["ref_start"] if kind != "ins" else max(b["ref_start"], 1)
        feat = find_feature(features, ref_pos) or "?"
        feat_summary[feat][kind] += b["len"]
        feat_detail[feat].append(b)

    # ─────── 统计 ───────
    n_sub = sum(b["len"] for b in blocks if b["type"] == "sub")
    n_ins = sum(b["len"] for b in blocks if b["type"] == "ins")
    n_del = sum(b["len"] for b in blocks if b["type"] == "del")

    print(f"  {ref_label} ↔ {qry_label}")
    print(f"  替换 {n_sub} bp,  插入 {n_ins} bp,  删除 {n_del} bp")
    print()
    print(f"  {'Feature':<10} {'删除 (bp)':>10} {'插入 (bp)':>10} {'替换 (bp)':>10}")
    print(f"  {'-'*10} {'-'*10} {'-'*10} {'-'*10}")

    for feat in sorted(feat_summary,
                       key=lambda x: int(x.replace("Exon ", "").replace("Intron ", "").replace("?", "0"))):
        s = feat_summary[feat]
        if s["del"] == 0 and s["ins"] == 0 and s["sub"] == 0:
            continue
        print(f"  {feat:<10} {s['del']:>10} {s['ins']:>10} {s['sub']:>10}")

    print()
    print("  详细差异:")
    print(f"  {'MW 位置':<16} {'Feature':<10} {'类型':<6} {'长度':>6}  {'MW':<16} {qry_label}")
    print(f"  {'-'*16} {'-'*10} {'-'*6} {'-'*6}  {'-'*16} {'-'*16}")

    type_cn = {"del": "删除", "ins": "插入", "sub": "替换"}
    for b in blocks:
        kind = type_cn[b["type"]]
        if b["type"] == "ins":
            pos_label = f"..{max(b['ref_start'], 1)}"
        elif b["type"] == "sub":
            pos_label = str(b["ref_start"])
        else:
            pos_label = f"{b['ref_start']}–{b['ref_end']}" if b["len"] > 1 else str(b["ref_start"])
        ref_pos = b.get("ref_start", 1) if b["type"] != "ins" else max(b["ref_start"], 1)
        feature = find_feature(features, ref_pos) or "?"
        rseq = b["ref_seq"].replace("-", "–")
        qseq = b["qry_seq"].replace("-", "–")
        if b["len"] > 12:
            rseq = f"{rseq[:6]}…{rseq[-6:]}"
            qseq = f"{qseq[:6]}…{qseq[-6:]}"
        print(f"  {pos_label:<16} {feature:<10} {kind:<6} {b['len']:>6}  "
              f"{rseq:<16} {qseq:<16}")

    print()


def main():
    data_dir = Path(__file__).parent / "data"
    ref_seq = load_gene(data_dir, "OPN1MW")
    features = load_gene_features(str(data_dir / "OPN1MW.gff"))

    print(f"  OPN1MW  参考序列  ({len(ref_seq)} bp)")
    print()
    for label in TARGETS:
        qry_seq = load_gene(data_dir, label)
        diff_pairwise(ref_seq, "OPN1MW", qry_seq, label, features)


if __name__ == "__main__":
    main()
