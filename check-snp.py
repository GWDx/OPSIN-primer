#!/usr/bin/env python3
"""
SNP 检查 — 通过 pymysql 直连 UCSC 公开 MySQL 查询 dbSNP 151 (Common, MAF ≥ 1%)。

从基因序列 + GFF 自动计算引物结合区域的染色体坐标，无需硬编码。
"""

from pathlib import Path

import gffutils
import pymysql
from Bio import SeqIO
from Bio.Seq import Seq

FWD = "CCACTCAGGGCTGGAAGATG"
REV = "TGCTGATGGTGTTGCTTACCT"
REV_RC = str(Seq(REV).reverse_complement())  # + 链上的反向引物结合位点
GENES = ["OPN1LW", "OPN1MW", "OPN1MW2", "OPN1MW3"]


def compute_regions(data_dir: Path):
    """从序列 + GFF 计算每条引物在每个基因中的染色体坐标。

    正向引物直接搜索，反向引物搜索其反向互补（出现在 + 链上）。
    """
    regions = []
    for gene in GENES:
        seq = str(next(SeqIO.parse(data_dir / gene / "gene.fna", "fasta")).seq).upper()
        db = gffutils.create_db(
            str(data_dir / f"{gene}.gff"),
            dbfn=":memory:",
            force=True,
            keep_order=True,
            merge_strategy="merge",
            disable_infer_transcripts=True,
            disable_infer_genes=True,
        )
        g = list(db.features_of_type("gene"))[0]
        offset = g.start - 1
        for primer, label in [(FWD, "FWD"), (REV_RC, "REV")]:
            pos = seq.find(primer)
            if pos < 0:
                continue
            s = offset + pos + 1
            e = s + len(primer) - 1
            regions.append((gene, label, s, e))
    return regions


regions = compute_regions(Path(__file__).parent / "data")

conn = pymysql.connect(
    host="genome-mysql.soe.ucsc.edu",
    user="genome",
    db="hg38",
    connect_timeout=10,
)
cur = conn.cursor()

total = 0
for gene, primer, s, e in regions:
    cur.execute(
        "SELECT name, chromStart, observed "
        "FROM snp151Common "
        "WHERE chrom='chrX' AND chromStart BETWEEN %s AND %s",
        (s - 1, e - 1),
    )
    rows = cur.fetchall()
    status = "⚠️" if rows else "✅"
    summary = f"  {status} {gene:<8} {primer}  chrX:{s:,}-{e:,}  {len(rows)} SNP"
    if rows:
        print(summary)
        for name, pos, obs in rows:
            offset = pos - s + 2  # 0-based MySQL → 1-based 引物位点
            print(f"         rs{name.replace('rs','')}  引物位点 {offset}/20  等位基因: {obs}")
        total += len(rows)
    else:
        print(summary)

conn.close()

print()
if total:
    print(f"  ⚠️ 共 {total} 个 SNP 影响引物结合")
else:
    print("  ✅ 8 个区域均无 Common SNP (snp151, MAF >= 1%)")
