#!/usr/bin/env python3
"""
OPN1LW 基因结构分析：打印每个外显子、内含子的长度。

用 gffutils 解析 GFF3，Bio.SeqIO 读取 FASTA，
计算并输出外显子/内含子/UTR/CDS 的长度信息。
"""

from pathlib import Path
import gffutils
from Bio import SeqIO

# ──────────────────────────── GFF3 数据库加载 ────────────────────────────


def load_db(gff_path: str) -> "gffutils.FeatureDB":
    """用 gffutils 解析 GFF3 并构建内存数据库。

    关闭 infer 避免 gffutils 自行推断转录本/基因关系，
    我们直接使用 GFF 中已有的 Parent-ID 层级。
    """
    return gffutils.create_db(
        str(gff_path),
        dbfn=":memory:",
        force=True,
        keep_order=True,
        merge_strategy="merge",
        sort_attribute_values=True,
        disable_infer_transcripts=True,
        disable_infer_genes=True,
    )


# ──────────────────────────── 分析逻辑 ────────────────────────────


def analyze(gff_path: str, fasta_path: str):
    """从 GFF + FASTA 中分析基因结构并打印结果。"""

    # 1. 读序列 (选取第一条记录，对应 GRCh38 / NC_000023.11)
    records = list(SeqIO.parse(fasta_path, "fasta"))
    record = records[0]
    full_seq = str(record.seq)
    if len(records) > 1:
        print(f"  ⓘ  gene.fna 包含 {len(records)} 条序列，取用第 1 条: {record.id}")
        print()

    # 2. 用 gffutils 解析标注
    db = load_db(gff_path)

    # 获取基因 (假设 GFF 中只有一个 gene feature)
    genes = list(db.features_of_type("gene"))
    if not genes:
        raise ValueError("GFF 中未找到 gene feature")
    gene = genes[0]
    gene_id = gene.id
    gene_start = gene.start
    gene_end = gene.end

    # 通过 Parent 关系获取所有 exon / CDS
    exons = sorted(db.children(gene_id, featuretype="exon"), key=lambda e: e.start)
    cdss = sorted(db.children(gene_id, featuretype="CDS"), key=lambda c: c.start)

    # gene.fna 从 gene_start 开始，偏移 = gene_start - 1
    offset = gene_start - 1

    # ──────────────────────── Meta ────────────────────────
    n_records = len(records)
    print(f"  Gene: {gene.attributes.get('gene', ['?'])[0]}")
    print(f"  DNA 序列数: {n_records}")
    if n_records > 1:
        print(f"           取用: {record.id}")
    print(f"  基因全长: {gene_end - gene_start + 1} bp")
    print()

    # ──────────────────────── 表格 ────────────────────────
    print(f"  {'Feature':<10} {'Length':>10}  {'First5':<8} {'Last5':<8}")
    print(f"  {'-'*10} {'-'*10}  {'-'*8} {'-'*8}")

    for i, exon in enumerate(exons):
        e_len = exon.end - exon.start + 1
        g_start = exon.start - offset
        g_end = exon.end - offset
        seq = full_seq[g_start - 1:g_end]
        first5 = seq[:5].upper()
        last5 = seq[-5:].upper()

        name = f"Exon {i+1}"
        print(f"\033[1m  {name:<10}  {e_len:>10}  {first5:<8} {last5:<8}\033[0m")

        if i < len(exons) - 1:
            next_start = exons[i + 1].start
            i_start = exon.end + 1
            i_end = next_start - 1
            i_len = i_end - i_start + 1
            gi_start = i_start - offset
            gi_end = i_end - offset
            seq_i = full_seq[gi_start - 1:gi_end]
            first5_i = seq_i[:5].upper()
            last5_i = seq_i[-5:].upper()

            name_i = f"Intron {i+1}"
            print(f"  {name_i:<10}  {i_len:>10}  {first5_i:<8} {last5_i:<8}")

    # ──────────────────────── UTR / CDS ────────────────────────
    first_cds = cdss[0]
    last_cds = cdss[-1]
    utr5_len = first_cds.start - exons[0].start
    utr3_len = exons[-1].end - last_cds.end
    cds_total = sum(c.end - c.start + 1 for c in cdss)

    print()
    print(f"  5' UTR: {utr5_len} bp")
    print(f"  3' UTR: {utr3_len} bp")
    print(f"  CDS: {cds_total} bp  →  {cds_total // 3} aa")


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
