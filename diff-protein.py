#!/usr/bin/env python3
"""
对比 OPN1LW / OPN1MW / OPN1MW2 / OPN1MW3 蛋白质序列差异。

按外显子 1–6 分块展示。跨越外显子边界的氨基酸归属前一个外显子，并标注 codon phase。
"""

from pathlib import Path

import gffutils
from Bio import SeqIO

GENE_LIST = ["OPN1LW", "OPN1MW", "OPN1MW2", "OPN1MW3"]

# ──────────── 外显子 aa 边界计算 ────────────


def _load_gff_db(gff_path: str) -> "gffutils.FeatureDB":
    return gffutils.create_db(
        str(gff_path),
        dbfn=":memory:",
        force=True,
        keep_order=True,
        merge_strategy="merge",
        disable_infer_transcripts=True,
        disable_infer_genes=True,
    )


def exon_aa_boundaries(gff_path: str) -> list[dict]:
    """从 GFF 的 CDS 分段计算各外显子的蛋白序列范围。

    规则：跨外显子边界的密码子（bridging codon）归属 **前一个** 外显子。

    返回 [{exon, start_aa, end_aa, phase, bridging}, ...]
      - start_aa / end_aa: 1-based 闭区间
      - phase: 该外显子起始的 codon phase（0/1/2），0 表示无跨边界
      - bridging: bool，该外显子末尾是否有跨边界桥接密码子
    """
    db = _load_gff_db(gff_path)
    genes = list(db.features_of_type("gene"))
    cdss = sorted(db.children(genes[0].id, featuretype="CDS"), key=lambda c: c.start)

    result = []
    cumulative = 0  # 已分配的累积氨基酸数

    for i, cds in enumerate(cdss):
        cds_len = cds.end - cds.start + 1
        phase = int(cds.frame) if cds.frame not in (".", None) else 0

        # effective: 减去用于桥接上一外显子的 phase 碱基
        effective = cds_len - phase
        n_complete = effective // 3
        leftover = effective % 3

        has_bridging = leftover > 0
        if has_bridging:
            # 桥接密码子含有 leftover 碱基 + 下一外显子的 phase 碱基
            # 把这个密码子（1 aa）归属当前外显子
            n_aa = n_complete + 1
        else:
            n_aa = n_complete

        start_aa = cumulative + 1
        end_aa = cumulative + n_aa
        cumulative = end_aa

        result.append({
            "exon": f"Exon {i+1}",
            "start_aa": start_aa,
            "end_aa": end_aa,
            "cds_len": cds_len,
            "bridging": has_bridging,
        })

    # 最后一外显子的最后一个密码子是终止 → 不计入蛋白
    result[-1]["end_aa"] -= 1

    # 填 tail_phase: 下一 CDS 的 phase（用于补全桥接密码子）
    for i, ex in enumerate(result):
        if i + 1 < len(cdss):
            nxt = int(cdss[i + 1].frame) if cdss[i + 1].frame not in (".", None) else 0
            ex["tail_phase"] = nxt if ex["bridging"] else 0
        else:
            ex["tail_phase"] = 0

    return result


# ──────────── 差异展示 ────────────


def diff(seqs: dict[str, str], exons: list[dict]):
    """按外显子分块打印蛋白序列差异。"""

    ref = seqs["OPN1LW"]

    # 找出所有差异位点 (0-based)
    diffs: set[int] = set()
    for pos in range(len(ref)):
        chars = {ref[pos]}
        for k, v in seqs.items():
            if k != "OPN1LW" and pos < len(v):
                chars.add(v[pos])
        if len(chars) > 1:
            diffs.add(pos)

    # 共识序列
    consensus = []
    for pos in range(len(ref)):
        chars = {ref[pos]}
        for k, v in seqs.items():
            if k != "OPN1LW" and pos < len(v):
                chars.add(v[pos])
        consensus.append(ref[pos] if len(chars) == 1 else "·")

    # ─────── 逐外显子打印 ───────
    for ex in exons:
        label = ex["exon"]
        s0 = ex["start_aa"] - 1  # 0-based
        s1 = ex["end_aa"]  # 0-based exclusive

        # 构建每行
        def _row(seq):
            return "".join(seq[p] if p in diffs else "·" for p in range(s0, s1))

        # 差异计数
        exon_diffs = [p for p in range(s0, s1) if p in diffs]

        # 额外信息
        extra = ""
        if ex["tail_phase"] > 0:
            extra += f"  末尾 phase={ex['tail_phase']}"

        # 打印块
        n_cols = s1 - s0
        print(f"  {' Exon ' + label.split()[1]:─^74}")
        print(f"  pos    {''.join(str(p % 10) for p in range(n_cols))}")
        print(f"  cons   {''.join(consensus[s0:s1])}")
        print(f"  LW     {_row(seqs['OPN1LW'])}")
        print(f"  MW     {_row(seqs['OPN1MW'])}")
        print(f"  MW2    {_row(seqs['OPN1MW2'])}")
        print(f"  MW3    {_row(seqs['OPN1MW3'])}")
        print(f"  {'':─>74}")
        info_parts = [f"aa {ex['start_aa']}–{ex['end_aa']}", f"{s1 - s0} aa", f"CDS {ex['cds_len']} bp"]
        if exon_diffs:
            info_parts.append(f"差异 {len(exon_diffs)} 位")
        print(f"  {', '.join(info_parts)}{extra}")
        print()

    # ─────── 差异位点汇总表 ───────
    pos_to_exon = {}
    for ex in exons:
        for p in range(ex["start_aa"], ex["end_aa"] + 1):
            pos_to_exon[p] = ex["exon"]

    sorted_diffs = sorted(diffs)
    if sorted_diffs:
        print(f"  {'Pos':<6} {'Exon':<10} {'LW':<6} {'MW':<6} {'MW2':<6} {'MW3':<6}")
        print(f"  {'-'*6} {'-'*10} {'-'*6} {'-'*6} {'-'*6} {'-'*6}")
        for p in sorted_diffs:
            exon_label = pos_to_exon.get(p + 1, "?")
            print(f"  {p+1:<6} {exon_label:<10} "
                  f"{seqs['OPN1LW'][p]:<6} {seqs['OPN1MW'][p]:<6} "
                  f"{seqs['OPN1MW2'][p]:<6} {seqs['OPN1MW3'][p]:<6}")

    print()
    print(f"  差异位点: {len(diffs)} / {len(ref)}  ({len(diffs)/len(ref)*100:.1f}%)")
    # MW/MW2/MW3 之间的差异
    mw_labels = ["OPN1MW", "OPN1MW2", "OPN1MW3"]
    mw_diffs = 0
    for pos in range(len(seqs["OPN1MW"])):
        chars = {seqs[label][pos] for label in mw_labels if pos < len(seqs[label])}
        if len(chars) > 1:
            mw_diffs += 1
    if mw_diffs == 0:
        print("  MW / MW2 / MW3: 三者完全相同")


def main():
    data_dir = Path(__file__).parent / "data"
    seqs = load_proteins(data_dir)
    exons = exon_aa_boundaries(str(data_dir / "OPN1LW.gff"))

    total = sum(e["end_aa"] - e["start_aa"] + 1 for e in exons)
    print(f"  蛋白总长: {total} aa (排除终止密码子)")
    print()

    diff(seqs, exons)


# ──────────── 序列加载 ────────────


def load_proteins(data_dir: Path) -> dict[str, str]:
    seqs = {}
    for label in GENE_LIST:
        path = data_dir / label / "protein.faa"
        record = SeqIO.read(path, "fasta")
        seqs[label] = str(record.seq)
    return seqs


if __name__ == "__main__":
    main()
