#!/usr/bin/env python3
"""
OPN1LW/MW 共扩增引物设计 — 大量生成 + 公式排序

生成尽可能多的候选引物对（上限 1000），
用加权公式评分排序，输出 Top-N。
"""

from pathlib import Path

import gffutils
import primer3
from Bio import SeqIO
from Bio.Seq import Seq

GENE_LIST = ["OPN1LW", "OPN1MW", "OPN1MW2", "OPN1MW3"]

FLANK = 200
PRODUCT_MIN = 300
PRODUCT_MAX = 800
PRIMER_LEN = (18, 25)
TM_OPT = 60
TM_RANGE = (55, 65)
GC_OPT = 50
GC_RANGE = (30, 70)

# ──────────── 评分权重 ────────────
W_LOC = 30  # 位置 (I4+I5 满分)
W_DIMER = 25  # 二聚体 (0=满分)
W_HP = 20  # 发夹 (0=满分)
W_PROD = 15  # 产物长度 (越接近 380 越好)
W_MATCH = 10  # 四基因匹配 (8=满分)

IDEAL_PROD = 380
PROD_PENALTY = 0.02  # 每偏离 1 bp 扣分系数


def load_gene_seq(data_dir: Path, label: str) -> str:
    path = data_dir / label / "gene.fna"
    return str(next(SeqIO.parse(path, "fasta")).seq).upper()


def exon_boundaries(gff_path: str) -> list[tuple[int, int, str]]:
    db = gffutils.create_db(
        str(gff_path),
        dbfn=":memory:",
        force=True,
        keep_order=True,
        merge_strategy="merge",
        disable_infer_transcripts=True,
        disable_infer_genes=True,
    )
    gene = list(db.features_of_type("gene"))[0]
    offset = gene.start - 1
    exons = sorted(db.children(gene.id, featuretype="exon"), key=lambda e: e.start)
    return [(e.start - offset, e.end - offset, f"Exon {i+1}") for i, e in enumerate(exons)]


def extract_target(seq: str, exons: list):
    e4_end = exons[3][1]
    e5_start, e5_end, _ = exons[4]
    e6_start = exons[5][0]
    left_start = max(e4_end + 1, e5_start - FLANK)
    right_end = min(len(seq), e5_end + FLANK)
    right_end = min(right_end, e6_start - 1)
    target = seq[left_start - 1:right_end]
    exon5_offset = e5_start - left_start
    return target, exon5_offset


def design_all(target_seq: str, exon5_offset: int, max_pairs=1000):
    """尽可能多地生成引物对。"""
    e5_start_target = exon5_offset + 1
    e5_end_target = e5_start_target + 239

    results = primer3.bindings.design_primers(
        {
            "SEQUENCE_ID": "target",
            "SEQUENCE_TEMPLATE": target_seq
        },
        {
            "PRIMER_PICK_LEFT_PRIMER": 1,
            "PRIMER_PICK_RIGHT_PRIMER": 1,
            "PRIMER_PRODUCT_SIZE_RANGE": [[PRODUCT_MIN, PRODUCT_MAX]],
            "PRIMER_NUM_RETURN": max_pairs,
            "PRIMER_MIN_SIZE": PRIMER_LEN[0],
            "PRIMER_OPT_SIZE": 20,
            "PRIMER_MAX_SIZE": PRIMER_LEN[1],
            "PRIMER_MIN_TM": TM_RANGE[0],
            "PRIMER_OPT_TM": TM_OPT,
            "PRIMER_MAX_TM": TM_RANGE[1],
            "PRIMER_MIN_GC": GC_RANGE[0],
            "PRIMER_OPT_GC_PERCENT": GC_OPT,
            "PRIMER_MAX_GC": GC_RANGE[1],
            "PRIMER_MAX_END_STABILITY": 100,
        },
    )

    rev_rc = {}
    pairs = []
    for i in range(results.get("PRIMER_PAIR_NUM_RETURNED", 0)):
        left = results[f"PRIMER_LEFT_{i}_SEQUENCE"]
        right = results[f"PRIMER_RIGHT_{i}_SEQUENCE"]
        left_pos = results[f"PRIMER_LEFT_{i}"][0] + 1
        right_pos = results[f"PRIMER_RIGHT_{i}"][0] + 1
        left_loc = "I4" if left_pos <= exon5_offset else "E5"
        right_loc = "I5" if right_pos >= e5_end_target else "E5"
        product = results[f"PRIMER_PAIR_{i}_PRODUCT_SIZE"]

        pairs.append({
            "left":
            left,
            "right":
            right,
            "left_len":
            len(left),
            "right_len":
            len(right),
            "left_tm":
            results[f"PRIMER_LEFT_{i}_TM"],
            "right_tm":
            results[f"PRIMER_RIGHT_{i}_TM"],
            "left_gc":
            results[f"PRIMER_LEFT_{i}_GC_PERCENT"],
            "right_gc":
            results[f"PRIMER_RIGHT_{i}_GC_PERCENT"],
            "product":
            product,
            "left_loc":
            left_loc,
            "right_loc":
            right_loc,
            "left_pos":
            left_pos,
            "right_pos":
            right_pos,
            "dimer":
            max(results.get(f"PRIMER_PAIR_{i}_COMPL_ANY_TH", 0), results.get(f"PRIMER_PAIR_{i}_COMPL_END_TH", 0)),
            "hairpin":
            max(results.get(f"PRIMER_LEFT_{i}_SELF_ANY_TH", 0), results.get(f"PRIMER_LEFT_{i}_SELF_END_TH", 0)),
        })
    return pairs


def score_pairs(pairs, genes):
    """对每对引物评分并排序。"""
    rev_rc_cache = {}
    for p in pairs:
        # 位置分 — I4+I5 满分
        if p["left_loc"] == "I4" and p["right_loc"] == "I5":
            loc_score = 1.0
        else:
            loc_score = 0.5  # 任何一条落在外显子内扣半

        # 二聚分
        dimer_score = max(0, 1 - p["dimer"] / 20)

        # 发夹分
        hp_score = max(0, 1 - p["hairpin"] / 20)

        # 产物分
        prod_score = max(0, 1 - abs(p["product"] - IDEAL_PROD) * PROD_PENALTY)

        # 四基因匹配分
        key = (p["left"], p["right"])
        if key not in rev_rc_cache:
            rev_rc_cache[key] = str(Seq(p["right"]).reverse_complement())
        rev_rc = rev_rc_cache[key]

        match = 0
        for label in GENE_LIST:
            f = p["left"] in genes[label]
            r = rev_rc in genes[label]
            if f:
                match += 1
            if r:
                match += 1
        match_score = match / 8

        # 加权总分
        total = (W_LOC * loc_score + W_DIMER * dimer_score + W_HP * hp_score + W_PROD * prod_score +
                 W_MATCH * match_score)

        p["score"] = total
        p["match"] = match

    return sorted(pairs, key=lambda x: x["score"], reverse=True)


def print_top(pairs, genes, top=20):
    """打印 Top-N 引物对。"""
    header = (f"  {'#':<3} {'Score':>6}"
              f" {'Forward (5-3)':<22} {'Tm':>5} {'GC%':>4} {'Loc':>3}"
              f" {'Reverse (5-3)':<22} {'Tm':>5} {'GC%':>4} {'Loc':>3}"
              f" {'MW_F':>6} {'MW_R':>6} {'Prod':>5} {'Dim':>4} {'HP':>4} {'OK':>2}")
    sep = (f"  {'-'*3} {'-'*6}"
           f" {'-'*22} {'-'*5} {'-'*4} {'-'*3}"
           f" {'-'*22} {'-'*5} {'-'*4} {'-'*3}"
           f" {'-'*6} {'-'*6} {'-'*5} {'-'*4} {'-'*4} {'-'*2}")
    print(header)
    print(sep)

    mw_seq = genes["OPN1MW"]
    for idx, p in enumerate(pairs[:top]):
        rev_rc = str(Seq(p["right"]).reverse_complement())
        mw_f = mw_seq.find(p["left"]) + 1
        mw_r = mw_seq.find(rev_rc) + 1

        d_flag = "!" if p["dimer"] > 0 else "·"
        h_flag = "!" if p["hairpin"] > 0 else "·"
        print(f"  {idx+1:<3} {p['score']:>6.1f}"
              f" {p['left']:<22} {p['left_tm']:>4.1f} {p['left_gc']:>3.0f}% {p['left_loc']:>3}"
              f" {p['right']:<22} {p['right_tm']:>4.1f} {p['right_gc']:>3.0f}% {p['right_loc']:>3}"
              f" {mw_f:>6} {mw_r:>6}"
              f" {p['product']:>5}"
              f" {p['dimer']:>3.0f}{d_flag} {p['hairpin']:>3.0f}{h_flag}"
              f" {p['match']:>2}")

    print()
    if len(pairs) > top:
        last = pairs[top - 1]["score"]
        first = pairs[0]["score"]
        print(f"  Top {top} score range: {last:.1f} – {first:.1f}  (共 {len(pairs)} 对)")


def main():
    data_dir = Path(__file__).parent / "data"
    genes = {label: load_gene_seq(data_dir, label) for label in GENE_LIST}
    exons = exon_boundaries(str(data_dir / "OPN1LW.gff"))
    target, e5_offset = extract_target(genes["OPN1LW"], exons)

    print(f"  Target: {len(target)} bp  (I4+E5+I5)")
    print(f"  Scoring: Loc({W_LOC}) + Dim({W_DIMER}) + HP({W_HP}) + Prod({W_PROD}) + Match({W_MATCH})")
    print()

    pairs = design_all(target, e5_offset, max_pairs=1000)
    print(f"  Primer3 returned {len(pairs)} pairs")
    print()

    scored = score_pairs(pairs, genes)
    top = scored[:20]
    print(f"  {'─'*80}")
    print("  Top 20 (by weighted score)")
    print(f"  {'─'*80}")
    print()
    print_top(scored, genes, top=20)

    # 最高分摘要
    best = scored[0]
    print(f"  Best: {best['left']} × {best['right']}")
    print(f"        Score={best['score']:.1f}  Prod={best['product']} bp  OK={best['match']}/8")


if __name__ == "__main__":
    main()
