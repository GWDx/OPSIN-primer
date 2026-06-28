#!/usr/bin/env python3
"""
OPN1LW/MW 共扩增引物设计 — 外显子 5

从 Intron 4 末段和 Intron 5 初段设计保守引物，
确保 LW / MW / MW2 / MW3 四条模板均能有效结合。
"""

from pathlib import Path

import gffutils
import primer3
from Bio import SeqIO
from Bio.Seq import Seq

GENE_LIST = ["OPN1LW", "OPN1MW", "OPN1MW2", "OPN1MW3"]

# 参数
FLANK = 200  # 外显子两侧各取的内含子 bp
PRODUCT_MIN = 350  # 最小产物长度 (必须覆盖 Exon 5 全长 240 bp)
PRODUCT_MAX = 600  # 最大产物长度
PRIMER_LEN = (18, 25)
TM_RANGE = (58, 62)  # °C
GC_RANGE = (40, 60)  # %


def load_gene_seq(data_dir: Path, label: str) -> str:
    path = data_dir / label / "gene.fna"
    return str(next(SeqIO.parse(path, "fasta")).seq).upper()


def exon_boundaries(gff_path: str) -> list[tuple[int, int, str]]:
    """返回基因内坐标的各外显子 (start, end, label)。"""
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


def extract_target(seq: str, exons: list) -> str:
    """提取 Intron4-Exon5-Intron5 区域。"""
    e4_end = exons[3][1]
    e5_start, e5_end, _ = exons[4]
    e6_start = exons[5][0]

    left_start = max(e4_end + 1, e5_start - FLANK)
    right_end = min(len(seq), e5_end + FLANK)
    right_end = min(right_end, e6_start - 1)

    target = seq[left_start - 1:right_end]
    # Exon 5 在 target 中的偏移
    exon5_offset = e5_start - left_start

    return target, exon5_offset, left_start, e5_start


def check_primer_across_genes(primer_seq: str, genes: dict) -> dict:
    """检查引物在各基因序列中的匹配情况。

    返回 {gene: (match_start, mismatches, 3'_mismatch)}。
    """
    result = {}
    for label, gseq in genes.items():
        pos = gseq.find(primer_seq)
        if pos == -1:
            # 允许单碱基错配
            from Bio.Seq import Seq
            rc = str(Seq(primer_seq).reverse_complement())
            result[label] = ("not_found", len(primer_seq), False)
        else:
            # 完全匹配
            result[label] = (pos, 0, True)
    return result


def design(target_seq: str, exon5_offset: int) -> list[dict]:
    """对目标区域设计引物。"""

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
            "PRIMER_NUM_RETURN": 20,
            "PRIMER_MIN_SIZE": PRIMER_LEN[0],
            "PRIMER_OPT_SIZE": 20,
            "PRIMER_MAX_SIZE": PRIMER_LEN[1],
            "PRIMER_MIN_TM": TM_RANGE[0],
            "PRIMER_OPT_TM": 60,
            "PRIMER_MAX_TM": TM_RANGE[1],
            "PRIMER_MIN_GC": GC_RANGE[0],
            "PRIMER_MAX_GC": GC_RANGE[1],
            "PRIMER_MAX_END_STABILITY": 100,
        },
    )

    pairs = []
    for i in range(results.get("PRIMER_PAIR_NUM_RETURNED", 0)):
        left = results[f"PRIMER_LEFT_{i}_SEQUENCE"]
        right = results[f"PRIMER_RIGHT_{i}_SEQUENCE"]
        left_pos = results[f"PRIMER_LEFT_{i}"][0] + 1
        right_pos = results[f"PRIMER_RIGHT_{i}"][0] + 1
        left_loc = "I4" if left_pos <= exon5_offset else "E5"
        right_loc = "I5" if right_pos >= e5_end_target else "E5"

        pairs.append({
            "left": left,
            "right": right,
            "left_len": len(left),
            "right_len": len(right),
            "left_tm": results[f"PRIMER_LEFT_{i}_TM"],
            "right_tm": results[f"PRIMER_RIGHT_{i}_TM"],
            "left_gc": results[f"PRIMER_LEFT_{i}_GC_PERCENT"],
            "right_gc": results[f"PRIMER_RIGHT_{i}_GC_PERCENT"],
            "product": results[f"PRIMER_PAIR_{i}_PRODUCT_SIZE"],
            "left_pos": left_pos,
            "right_pos": right_pos,
            "left_loc": left_loc,
            "right_loc": right_loc,
            "self_any": results.get(f"PRIMER_LEFT_{i}_SELF_ANY_TH", 0),
            "self_end": results.get(f"PRIMER_LEFT_{i}_SELF_END_TH", 0),
            "pair_any": results.get(f"PRIMER_PAIR_{i}_COMPL_ANY_TH", 0),
            "pair_end": results.get(f"PRIMER_PAIR_{i}_COMPL_END_TH", 0),
        })
    return pairs


def main():
    data_dir = Path(__file__).parent / "data"

    # 读取四条基因序列
    genes = {label: load_gene_seq(data_dir, label) for label in GENE_LIST}

    # 提取 LW 的外显子信息，取 Exon 5 目标区
    exons = exon_boundaries(str(data_dir / "OPN1LW.gff"))
    target, e5_offset, left_start, e5_chr_start = extract_target(genes["OPN1LW"], exons)

    print(f"  目标区 : Intron 4 末 {e5_offset} bp + Exon 5 (240 bp)"
          f" + Intron 5 初 {len(target) - e5_offset - 240} bp")
    print(f"  总长   : {len(target)} bp")
    print()

    # 设计引物
    pairs = design(target, e5_offset)
    print(f"  Primer3 返回 {len(pairs)} 对候选引物")
    print()

    # 验证每条引物在四个基因中的匹配
    header = (f"  {'#':<3} {'Forward (5-3)':<22} {'Tm':>5} {'GC%':>4} {'Loc':>3}"
              f" {'Reverse (5-3)':<22} {'Tm':>5} {'GC%':>4} {'Loc':>3}"
              f" {'MW_F':>6} {'MW_R':>6} {'Prod':>5} {'Dim':>4} {'HP':>4} {'OK':>2}")
    sep = (f"  {'-'*3} {'-'*22} {'-'*5} {'-'*4} {'-'*3}"
           f" {'-'*22} {'-'*5} {'-'*4} {'-'*3}"
           f" {'-'*6} {'-'*6} {'-'*5} {'-'*4} {'-'*4} {'-'*2}")
    print(header)
    print(sep)

    def check(primer):
        rc = str(Seq(primer).reverse_complement())
        return {lbl: "✓" if (primer in genes[lbl] or rc in genes[lbl]) else "✗" for lbl in GENE_LIST}

    for idx, p in enumerate(pairs):
        left_s = check(p["left"])
        right_s = check(p["right"])
        score = sum(v == "✓" for v in list(left_s.values()) + list(right_s.values()))

        # MW 中的基因相对位置 (1-based)
        rev_rc = str(Seq(p["right"]).reverse_complement())
        mw_f = genes["OPN1MW"].find(p["left"]) + 1
        mw_r = genes["OPN1MW"].find(rev_rc) + 1

        # 二聚体和发夹：取正反向中较差的；阈值 > 0 为有风险
        dimer = max(p["pair_any"], p["pair_end"])
        hairpin = max(p["self_any"], p["self_end"])
        d_flag = "!" if dimer > 0 else "·"
        h_flag = "!" if hairpin > 0 else "·"

        print(f"  {idx+1:<3} {p['left']:<22} {p['left_tm']:>4.1f} {p['left_gc']:>3.0f}% {p['left_loc']:>3}"
              f" {p['right']:<22} {p['right_tm']:>4.1f} {p['right_gc']:>3.0f}% {p['right_loc']:>3}"
              f" {mw_f:>6} {mw_r:>6}"
              f" {p['product']:>5}"
              f" {dimer:>3.0f}{d_flag} {hairpin:>3.0f}{h_flag}"
              f" {score:>2}")


if __name__ == "__main__":
    main()
