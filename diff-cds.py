#!/usr/bin/env python3
"""
对比 OPN1LW / OPN1MW / OPN1MW2 / OPN1MW3 的 CDS 核苷酸差异。

按 6 个 CDS 外显子分块展示。
"""

from pathlib import Path

import gffutils
from Bio import SeqIO

GENE_LIST = ["OPN1LW", "OPN1MW", "OPN1MW2", "OPN1MW3"]


def load_cds(data_dir: Path) -> dict[str, str]:
    """加载四个基因的 CDS 序列。"""
    seqs = {}
    for label in GENE_LIST:
        path = data_dir / label / "cds.fna"
        record = SeqIO.read(path, "fasta")
        seqs[label] = str(record.seq)
    return seqs


def cds_exon_boundaries(gff_path: str) -> list[dict]:
    """从 GFF 的 CDS feature 计算各外显子在 CDS 序列中的 bp 范围。

    返回 [{exon, start_bp, end_bp, cds_len, tail_phase}, ...], 1-based 闭区间。
    """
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
    cdss = sorted(db.children(genes[0].id, featuretype="CDS"), key=lambda c: c.start)

    result = []
    cumulative = 0
    for i, cds in enumerate(cdss):
        cds_len = cds.end - cds.start + 1
        start_bp = cumulative + 1
        end_bp = cumulative + cds_len
        cumulative = end_bp
        result.append({
            "exon": f"Exon {i+1}",
            "start_bp": start_bp,
            "end_bp": end_bp,
            "cds_len": cds_len,
        })

    # tail_phase: 下一个 CDS 的 phase
    for i, ex in enumerate(result):
        if i + 1 < len(cdss):
            nxt = cdss[i + 1].frame
            ex["tail_phase"] = int(nxt) if nxt not in (".", None) else 0
        else:
            ex["tail_phase"] = 0

    return result


def diff(seqs: dict[str, str], exons: list[dict]):
    """按 CDS 外显子分块打印核苷酸差异。"""

    ref = seqs["OPN1LW"]

    # 差异位点 (0-based)
    diffs: set[int] = set()
    for pos in range(len(ref)):
        chars = {ref[pos]}
        for k, v in seqs.items():
            if k != "OPN1LW" and pos < len(v):
                chars.add(v[pos])
        if len(chars) > 1:
            diffs.add(pos)

    # 共识
    consensus = []
    for pos in range(len(ref)):
        chars = {ref[pos]}
        for k, v in seqs.items():
            if k != "OPN1LW" and pos < len(v):
                chars.add(v[pos])
        consensus.append(ref[pos] if len(chars) == 1 else "·")

    # ─────── 逐外显子 ───────
    for ex in exons:
        label = ex["exon"]
        s0 = ex["start_bp"] - 1
        s1 = ex["end_bp"]

        def _row(seq):
            return "".join(seq[p] if p in diffs else "·" for p in range(s0, s1))

        exon_diffs = [p for p in range(s0, s1) if p in diffs]

        extra = ""
        if ex["tail_phase"] > 0:
            extra += f"  末尾 phase={ex['tail_phase']}"

        n_cols = s1 - s0
        print(f"  {' CDS Exon ' + label.split()[1]:─^74}")
        print(f"  pos    {''.join(str(p % 10) for p in range(n_cols))}")
        print(f"  cons   {''.join(consensus[s0:s1])}")
        print(f"  LW     {_row(seqs['OPN1LW'])}")
        print(f"  MW     {_row(seqs['OPN1MW'])}")
        print(f"  MW2    {_row(seqs['OPN1MW2'])}")
        print(f"  MW3    {_row(seqs['OPN1MW3'])}")
        print(f"  {'':─>74}")
        info_parts = [f"bp {ex['start_bp']}–{ex['end_bp']}", f"{s1 - s0} bp"]
        if exon_diffs:
            info_parts.append(f"差异 {len(exon_diffs)} 位")
        print(f"  {', '.join(info_parts)}{extra}")
        print()

    # ─────── 汇总表 ───────
    pos_to_exon = {}
    for ex in exons:
        for p in range(ex["start_bp"], ex["end_bp"] + 1):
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
    print(f"  CDS 总长: {len(ref)} bp")
    print(f"  差异位点: {len(diffs)}  ({len(diffs)/len(ref)*100:.1f}%)")

    # MW/MW2/MW3 之间的差异
    mw_labels = ["OPN1MW", "OPN1MW2", "OPN1MW3"]
    mw_diffs = 0
    for pos in range(len(seqs["OPN1MW"])):
        chars = {seqs[label][pos] for label in mw_labels if pos < len(seqs[label])}
        if len(chars) > 1:
            mw_diffs += 1
    if mw_diffs == 0:
        print("  MW / MW2 / MW3: 三者完全相同")
    else:
        print(f"  MW / MW2 / MW3 之间差异: {mw_diffs} 位")


def main():
    data_dir = Path(__file__).parent / "data"
    seqs = load_cds(data_dir)
    exons = cds_exon_boundaries(str(data_dir / "OPN1LW.gff"))
    diff(seqs, exons)


if __name__ == "__main__":
    main()
