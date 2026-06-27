#!/usr/bin/env python3
"""
对比 OPN1LW / OPN1MW / OPN1MW2 / OPN1MW3 蛋白质序列差异。

输出：逐位比对 + 差异汇总。
"""

from pathlib import Path

from Bio import SeqIO

GENE_LIST = ["OPN1LW", "OPN1MW", "OPN1MW2", "OPN1MW3"]


def load_proteins(data_dir: Path) -> dict[str, str]:
    """加载四个基因的蛋白质序列。"""
    seqs = {}
    for label in GENE_LIST:
        path = data_dir / label / "protein.faa"
        record = SeqIO.read(path, "fasta")
        seqs[label] = str(record.seq)
    return seqs


def diff(seqs: dict[str, str]):
    """逐位比对并打印差异。"""

    ref = seqs["OPN1LW"]
    others = {k: v for k, v in seqs.items() if k != "OPN1LW"}

    # — 共识序列 —
    consensus = []
    diffs = []

    for pos in range(len(ref)):
        chars = {ref[pos]}
        for v in others.values():
            if pos < len(v):
                chars.add(v[pos])
        if len(chars) == 1:
            consensus.append(ref[pos])
        else:
            consensus.append("·")
            diffs.append(pos)

    # ─────── 逐行打印 ───────
    block_size = 100
    ident = set(range(len(ref))) - set(diffs)

    for start in range(0, len(ref), block_size):
        end = start + block_size
        print()

        # 位置标尺
        ruler = ""
        for i in range(start, min(end, len(ref))):
            ruler += str(i % 10)
        print(f"  pos      {ruler}")

        # 共识行
        print(f"  cons     {''.join(consensus[start:end])}")

        # 差异行（只显示与共识不同的位点，相同用 ·）
        for label in GENE_LIST:
            row = ""
            for i in range(start, min(end, len(seqs[label]))):
                if i in diffs:
                    row += seqs[label][i]
                else:
                    row += "·"
            print(f"  {label:<9}{row}")

    # ─────── 差异汇总表 ───────
    print()
    print("=" * 70)
    print("  差异位点汇总")
    print("=" * 70)
    print(f"  {'Pos':<6} {'OPN1LW':<8} {'OPN1MW':<8} {'MW2':<8} {'MW3':<8}")
    print(f"  {'-'*6} {'-'*8} {'-'*8} {'-'*8} {'-'*8}")

    if not diffs:
        print("  (四蛋白完全一致)")
    else:
        for p in diffs:
            aa_lw = seqs["OPN1LW"][p]
            aa_mw = seqs["OPN1MW"][p]
            aa_mw2 = seqs["OPN1MW2"][p]
            aa_mw3 = seqs["OPN1MW3"][p]
            print(f"  {p+1:<6} {aa_lw:<8} {aa_mw:<8} {aa_mw2:<8} {aa_mw3:<8}")

    # ─────── 统计 ───────
    identical = len(ref) - len(diffs)
    print()
    print(f"  序列长度: {len(ref)} aa")
    print(f"  一致位点: {identical}")
    print(f"  差异位点: {len(diffs)}  ({len(diffs)/len(ref)*100:.1f}%)")

    # MW 内部差异
    mw_set = {seqs["OPN1MW"], seqs["OPN1MW2"], seqs["OPN1MW3"]}
    if len(mw_set) == 1:
        print("  MW / MW2 / MW3 之间: 无差异 (三者完全相同)")
    else:
        print("  MW / MW2 / MW3 之间存在差异")


def main():
    data_dir = Path(__file__).parent / "data"
    seqs = load_proteins(data_dir)
    diff(seqs)


if __name__ == "__main__":
    main()
