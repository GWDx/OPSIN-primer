#!/usr/bin/env python3
"""
SNP 检查 — 通过 pymysql 直连 UCSC 公开 MySQL 查询 dbSNP。
"""

import pymysql

REGIONS = [
    ("OPN1LW", "FWD", 154156285, 154156305),
    ("OPN1LW", "REV", 154156652, 154156672),
    ("OPN1MW", "FWD", 154193399, 154193419),
    ("OPN1MW", "REV", 154193766, 154193786),
    ("OPN1MW2", "FWD", 154230539, 154230559),
    ("OPN1MW2", "REV", 154230906, 154230926),
    ("OPN1MW3", "FWD", 154268343, 154268363),
    ("OPN1MW3", "REV", 154268710, 154268730),
]

conn = pymysql.connect(
    host="genome-mysql.soe.ucsc.edu",
    user="genome",
    db="hg38",
    connect_timeout=10,
)
cur = conn.cursor()

total = 0
for gene, primer, s, e in REGIONS:
    cur.execute(
        "SELECT name, chromStart, observed "
        "FROM snp151Common "
        "WHERE chrom='chrX' AND chromStart BETWEEN %s AND %s",
        (s, e),
    )
    rows = cur.fetchall()
    status = "⚠️" if rows else "✅"
    summary = (f"  {status} {gene:<8} {primer}  "
               f"chrX:{s+1:,}-{e:,}  {len(rows)} SNP")
    if rows:
        print(summary)
        for name, pos, obs in rows:
            offset = pos - s + 1
            print(f"         rs{name.replace('rs','')}  引物位点 {offset}/20  等位基因: {obs}")
        total += len(rows)
    else:
        print(summary)

conn.close()

print()
if total:
    print(f"  ⚠️ 共 {total} 个 SNP 影响引物结合")
else:
    print("  ✅ 8 个区域均无 Common SNP (MAF >= 1%)")
