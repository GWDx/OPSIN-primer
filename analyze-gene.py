#!/usr/bin/env python3
"""
OPN1LW 基因结构分析：打印每个外显子、内含子的长度。

解析 data/OPN1LW.gff 获取基因坐标，
读取 data/OPN1LW/gene.fna 获取基因序列，
计算并输出外显子/内含子/UTR/CDS 的长度信息。
"""

from collections import defaultdict
from pathlib import Path

from Bio import SeqIO

# ──────────────────────────── GFF3 解析 ────────────────────────────


def parse_gff(gff_path: str) -> dict[str, list[dict]]:
    """解析 GFF3 文件，返回按 type 分组的特征列表。

    每个特征是一个 dict，包含：
    seqid, source, type, start, end, score, strand, phase, attributes
    其中 start/end 是 int，attributes 是 dict。
    """
    features: dict[str, list[dict]] = defaultdict(list)
    with open(gff_path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.strip().split("\t")
            if len(parts) < 9:
                continue

            attrs = {}
            for kv in parts[8].split(";"):
                if "=" in kv:
                    k, v = kv.split("=", 1)
                    attrs[k] = v

            feat = {
                "seqid": parts[0],
                "source": parts[1],
                "type": parts[2],
                "start": int(parts[3]),
                "end": int(parts[4]),
                "strand": parts[6],
                "phase": parts[7],
                "attributes": attrs,
            }
            features[feat["type"]].append(feat)
    return features


# ──────────────────────────── 分析逻辑 ────────────────────────────


def analyze(gff_path: str, fasta_path: str):
    """从 GFF + FASTA 中分析基因结构并打印结果。"""

    # 1. 读序列
    record = SeqIO.read(fasta_path, "fasta")
    full_seq = str(record.seq)

    # 2. 解析标注
    features = parse_gff(gff_path)

    gene = features["gene"][0]
    gene_start = gene["start"]  # 染色体坐标
    gene_end = gene["end"]

    exons = sorted(features["exon"], key=lambda x: x["start"])
    cdss = sorted(features.get("CDS", []), key=lambda x: x["start"])

    # gene.fna 从 gene_start 开始，偏移 = gene_start - 1
    offset = gene_start - 1

    # ──────────────────────── 打印头部 ────────────────────────
    print(f"{'='*66}")
    print("  OPN1LW 基因结构分析")
    print(f"{'='*66}")
    print(f"  基因:  {gene['attributes'].get('gene', '?')}")
    print(f"  描述:  {gene['attributes'].get('description', '?').replace('%2C', ',')}")
    print(f"  位置:  {gene['seqid']}:{gene_start:,}-{gene_end:,}")
    print(f"  链向:  {gene['strand']}")
    print(f"  基因全长:  {gene_end - gene_start + 1:,} bp  (序列文件确认 {len(full_seq):,} bp)")
    print()

    # ──────────────────────── 外显子 & 内含子 ────────────────────────
    print(f"  {'Feature':<16} {'染色体坐标 (chr)':>28} {'基因内坐标':>20} {'长度 (bp)':>12}")
    print(f"  {'-'*16} {'-'*28} {'-'*20} {'-'*12}")

    exon_total = 0
    intron_total = 0

    for i, exon in enumerate(exons):
        e_start = exon["start"]
        e_end = exon["end"]
        e_len = e_end - e_start + 1
        exon_total += e_len

        # 基因内坐标 (1-based)
        g_start = e_start - offset
        g_end = e_end - offset

        # 提取外显子序列，确认长度
        exon_seq = full_seq[g_start - 1:g_end]
        assert len(exon_seq) == e_len, f"Exon {i+1} 长度不符！"

        cds_note = ""
        for c in cdss:
            if c["start"] == e_start:
                cds_note = f"  (CDS starts here, phase={c['phase']})"
                break

        print(f"  Exon {i+1:<11} {e_start:>12,} – {e_end:<12,}  {g_start:>8,} – {g_end:<8,}  {e_len:>10,}{cds_note}")

        # 内含子
        if i < len(exons) - 1:
            next_start = exons[i + 1]["start"]
            i_start = e_end + 1
            i_end = next_start - 1
            i_len = i_end - i_start + 1
            intron_total += i_len

            gi_start = i_start - offset
            gi_end = i_end - offset

            # 检查两端剪接位点 (GT-AG rule)
            splice_donor = full_seq[gi_start - 1:gi_start + 1]  # 前 2bp
            splice_acceptor = full_seq[gi_end - 2:gi_end]  # 末 2bp
            splice_note = f"  splice: {splice_donor}...{splice_acceptor}"

            phase_calc = _codon_phase_at_boundary(cdss, exon, exons, i)
            if phase_calc is not None:
                splice_note += f"  codon-phase: {phase_calc}"

            print(
                f"  Intron {i+1:<9} {i_start:>12,} – {i_end:<12,}  {gi_start:>8,} – {gi_end:<8,}  {i_len:>10,}{splice_note}"
            )

    print(f"  {'-'*16} {'-'*28} {'-'*20} {'-'*12}")
    print(f"  {'Exon 合计':<16} {'':>28} {'':>20} {exon_total:>12,}")
    print(f"  {'Intron 合计':<16} {'':>28} {'':>20} {intron_total:>12,}")
    print()

    # ──────────────────────── CDS / UTR ────────────────────────
    print(f"  {'─'*62}")
    print("  CDS 分段详情 (phase = 起始需跳过的碱基数，以保证密码子对齐)")
    print(f"  {'─'*62}")
    cds_total = 0
    for i, c in enumerate(cdss):
        c_len = c["end"] - c["start"] + 1
        cds_total += c_len
        print(f"    CDS exon {i+1}: {c['start']:>12,} – {c['end']:<12,}  "
              f"  {c_len:>4,} bp  phase={c['phase']}")

    # UTR
    first_exon = exons[0]
    last_exon = exons[-1]
    first_cds = cdss[0]
    last_cds = cdss[-1]

    utr5_len = first_cds["start"] - first_exon["start"]
    utr3_len = last_exon["end"] - last_cds["end"]

    print()
    print(f"  5' UTR: {utr5_len} bp  (exon 1 中 CDS 之前的部分)")
    print(f"  3' UTR: {utr3_len} bp  (exon 6 中 CDS 之后的部分)")
    print(f"  CDS 合计: {cds_total:,} bp  →  蛋白质: {cds_total // 3} aa  (含终止密码子)")
    print(f"  {'='*66}")


def _codon_phase_at_boundary(cdss, exon, exons, idx):
    """给定当前外显子和 CDS 信息，推断该外显子 3' 端切开密码子的碱基数。

    返回 (N) 表示密码子在 exon 边界被切掉 N 个碱基，下一个外显子需要补足。
    """
    cds_start = None
    cds_end = None
    for c in cdss:
        if c["start"] == exon["start"]:
            cds_start = c["start"]
            cds_end = c["end"]
            break
    if cds_start is None:
        return None
    cds_len = cds_end - cds_start + 1
    # 如果 phase（当前外显子的 CDS 起始 phase）已知，直接用
    phase_str = None
    for c in cdss:
        if c["start"] == exon["start"]:
            phase_str = c["phase"]
            break
    if phase_str and phase_str != ".":
        return int(phase_str)
    # 又或者自己算：累计到此的外显子 CDS 长度 % 3
    cumulative = 0
    for j, e in enumerate(exons[:idx + 1]):
        for c in cdss:
            if c["start"] == e["start"]:
                cumulative += c["end"] - c["start"] + 1
                break
    return cumulative % 3


# ──────────────────────────── 入口 ────────────────────────────


def main():
    data_dir = Path(__file__).parent / "data"
    gff_path = data_dir / "OPN1LW.gff"
    fasta_path = data_dir / "OPN1LW" / "gene.fna"

    for p, label in [(gff_path, "GFF"), (fasta_path, "FASTA")]:
        if not p.exists():
            print(f"错误：找不到 {label} 文件：{p}")
            raise SystemExit(1)

    analyze(str(gff_path), str(fasta_path))


if __name__ == "__main__":
    main()
