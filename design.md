# OPN1 Exon 5 共扩增引物设计

## 目标

设计一对引物，同时扩增 OPN1LW / OPN1MW / OPN1MW2 / OPN1MW3 的外显子 5，
产物用于 Sanger 测序判断 LW 特异性位点的有无。

## 方法

- **目标区域**：Intron 4 末 200 bp + Exon 5 (240 bp) + Intron 5 初 200 bp = 640 bp
- **工具**：Primer3 (primer3-py), Biopython, gffutils
- **策略**：4 条基因序列中保守区域 + Primer3 自动筛选

## 候选引物对 (10 对)

| #   | Forward (5-3)        | Tm   | GC% | Loc | Reverse (5-3)        | Tm   | GC% | Loc | Prod | Dim | HP  | OK  |
| --- | -------------------- | ---- | --- | --- | -------------------- | ---- | --- | --- | ---- | --- | --- | --- |
| 4   | CTCCCTTAGGTGGCAAAGCA | 60.0 | 55% | I4  | CTGAGCCTTTCCCGGTCATT | 60.0 | 55% | I5  | 395  | 0·  | 0·  | 8   |
| 9   | TCCCTTAGGTGGCAAAGCAG | 60.0 | 55% | I4  | TTTCCCGGTCATTTCCCTGG | 60.0 | 55% | I5  | 387  | 0·  | 0·  | 8   |
| 10  | CTCCCTTAGGTGGCAAAGCA | 60.0 | 55% | I4  | TTTCCCGGTCATTTCCCTGG | 60.0 | 55% | I5  | 388  | 0·  | 0·  | 8   |
| 3   | TCCCTTAGGTGGCAAAGCAG | 60.0 | 55% | I4  | CTGAGCCTTTCCCGGTCATT | 60.0 | 55% | I5  | 394  | 0!  | 0·  | 8   |
| 8   | TCCAACCCCCGACTCACTAT | 60.0 | 55% | I4  | CTGAGCCTTTCCCGGTCATT | 60.0 | 55% | I5  | 421  | 0·  | 0·  | 8   |
| 5   | CACCCAGAAGGCAGAGAAGG | 60.0 | 60% | E5  | TTTCCCGGTCATTTCCCTGG | 60.0 | 55% | I5  | 350  | 0·  | 0·  | 8   |
| 6   | CCACCCAGAAGGCAGAGAAG | 60.0 | 60% | E5  | TTTCCCGGTCATTTCCCTGG | 60.0 | 55% | I5  | 351  | 0·  | 0·  | 8   |
| 7   | TGCATGCCACCTCCAATTCT | 60.0 | 50% | I4  | CTGAGCCTTTCCCGGTCATT | 60.0 | 55% | I5  | 582  | 0·  | 17! | 8   |
| 1   | CACCCAGAAGGCAGAGAAGG | 60.0 | 60% | E5  | CTGAGCCTTTCCCGGTCATT | 60.0 | 55% | I5  | 357  | 7!  | 0·  | 8   |
| 2   | CCACCCAGAAGGCAGAGAAG | 60.0 | 60% | E5  | CTGAGCCTTTCCCGGTCATT | 60.0 | 55% | I5  | 358  | 7!  | 0·  | 8   |

> Loc: I4=Intron 4, I5=Intron 5, E5=Exon 5
> Dim/HP: `!` = 有风险

## 评分

| 权重 | 指标       | 说明                             |
| ---- | ---------- | -------------------------------- |
| 25   | 位置       | I4+I5 最佳，引物不占用外显子序列 |
| 25   | 二聚体     | 正反向引物互配对风险             |
| 20   | 发夹       | 引物自身折叠风险                 |
| 15   | 产物长度   | ≤ 400 bp 为 Sanger 测序最佳范围  |
| 10   | 四基因匹配 | 4 条基因 × 2 条引物 = 8 项       |
| 5    | Tm 一致性  | 正反向 Tm 差                     |

| #     | 评分    | 位置  | 二聚 | 发夹 | 产物 | 备注           |
| ----- | ------- | ----- | ---- | ---- | ---- | -------------- |
| **4** | **100** | I4+I5 | 0    | 0    | 395  | 🏆 推荐         |
| **9** | **100** | I4+I5 | 0    | 0    | 387  | 🏆 推荐         |
| 10    | 100     | I4+I5 | 0    | 0    | 388  | 🏆 推荐         |
| 3     | 90      | I4+I5 | 轻微 | 0    | 394  |                |
| 8     | 90      | I4+I5 | 0    | 0    | 421  | 产物略长       |
| 5     | 85      | E5+I5 | 0    | 0    | 350  | 正向在外显子内 |
| 6     | 85      | E5+I5 | 0    | 0    | 351  | 正向在外显子内 |
| 7     | 70      | I4+I5 | 0    | 17!  | 582  | 发夹风险       |
| 1     | 60      | E5+I5 | 7!   | 0    | 357  | 二聚风险       |
| 2     | 60      | E5+I5 | 7!   | 0    | 358  | 二聚风险       |

## 最终推荐 — Pair #9

```
正向 (I4):  TCCCTTAGGTGGCAAAGCAG  (20 bp, Tm=60.0°C, GC=55%)
反向 (I5):  TTTCCCGGTCATTTCCCTGG  (20 bp, Tm=60.0°C, GC=55%)

产物长度:   387 bp (覆盖 Exon 5 全长 240 bp + 两侧内含子)
```

四基因 (LW/MW/MW2/MW3) 引物结合位点完全保守，Tm 一致，无二聚/发夹风险。
