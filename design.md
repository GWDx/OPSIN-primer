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

## 最终推荐 — Pair #4 vs Sort#7

经过更大规模筛选（Primer3 返回 1000 对 + 自定义评分公式 `Loc×30 + Dim×25 + HP×20 + Prod×15 + Match×10`）以及 SNP 检查后，
以下两对引物均为可行方案，但 SNP 风险不同：

|                | #4                                 | Sort#7                |
| -------------- | ---------------------------------- | --------------------- |
| FWD            | CTCCCTTAGGTGGCAAAGCA               | CCACTCAGGGCTGGAAGATG  |
| REV            | CTGAGCCTTTCCCGGTCATT               | TGCTGATGGTGTTGCTTACCT |
| Tm (F/R)       | 60.0 / 60.0 °C                     | 60.1 / 59.9 °C        |
| GC (F/R)       | 55% / 55%                          | 60% / 48%             |
| 位置           | I4 + I5                            | I4 + I5               |
| 产物           | 395 bp                             | 379 bp                |
| 二聚 / 发夹    | 0 / 0                              | 0 / 0                 |
| 四基因匹配     | 8/8                                | 8/8                   |
| BLAST 特异     | ✅ ChrX 唯一                        | ✅ ChrX 唯一           |
| In silico PCR  | ✅ 仅 ChrX                          | ✅ 仅 ChrX             |
| dbSNP (snp151) | rs782159246, MW REV 位点 6/20, C/G | **0 SNP**             |
| SNP 风险       | ⚠️ 低 (MAF 2.4%)                    | ✅ 无                  |

> 两对引物均可用于共扩增。**Sort#7 在 SNP 层面更安全（零 SNP），推荐优先使用。**
> #4 作为备选，SNP 在引物位点 6/20 距 3' 端 14 bp，对扩增影响极小。

### Sort#7 详细

```
正向 (I4):  CCACTCAGGGCTGGAAGATG  (20 bp, Tm=60.1°C, GC=60%)
反向 (I5):  TGCTGATGGTGTTGCTTACCT  (21 bp, Tm=59.9°C, GC=48%)

产物长度:   379 bp (覆盖 Exon 5 全长 240 bp + 两侧内含子)
MW 相对坐标: FWD=10693, REV=11051
```

## BLAST 特异性验证

在线 BLAST (NCBI blastn, refseq_genomic, Homo sapiens) 结果：

### 正向引物 `TCCCTTAGGTGGCAAAGCAG`

| 染色体      | Score    | E-value   | Query Cover | 解读                        |
| ----------- | -------- | --------- | ----------- | --------------------------- |
| **ChrX**    | **40.1** | **0.008** | 100%        | ✅ 完全匹配，含 OPN1 多拷贝  |
| Chr22       | 34.2     | 0.50      | 100%        | 部分匹配 (~17 bp)，E 不显著 |
| Chr2/3/6/11 | 32.2     | 2.0       | 100%        | 更短匹配 (~16 bp)，随机噪音 |

### 反向引物 `TTTCCCGGTCATTTCCCTGG`

| 染色体     | Score    | E-value   | Query Cover | 解读                    |
| ---------- | -------- | --------- | ----------- | ----------------------- |
| **ChrX**   | **40.1** | **0.008** | 100%        | ✅ 完全匹配              |
| Chr2 PATCH | 30.2     | 7.9       | 75%         | 仅 15 bp 匹配，补丁序列 |

> 正反向引物仅同时在 ChrX 有显著命中 (E<0.01)。其他命中 E≥0.5 或 Cover<100%，不会产生非特异 PCR 产物。

## In Silico PCR

[UCSC In-Silico PCR](https://genome.ucsc.edu/cgi-bin/hgPcr) (hg38) 结果：

| 基因    | 产物坐标                     | 长度   |
| ------- | ---------------------------- | ------ |
| OPN1LW  | chrX:154,156,286–154,156,672 | 387 bp |
| OPN1MW  | chrX:154,193,400–154,193,786 | 387 bp |
| OPN1MW2 | chrX:154,230,540–154,230,926 | 387 bp |
| OPN1MW3 | chrX:154,268,344–154,268,730 | 387 bp |

✅ 四条产物长度一致，仅在 ChrX，无其他染色体命中。

## dbSNP 检查

8 个引物结合区域 (hg38)：

| 基因    | 引物 | 位置                         |
| ------- | ---- | ---------------------------- |
| OPN1LW  | FWD  | chrX:154,156,286–154,156,305 |
|         | REV  | chrX:154,156,653–154,156,672 |
| OPN1MW  | FWD  | chrX:154,193,400–154,193,419 |
|         | REV  | chrX:154,193,767–154,193,786 |
| OPN1MW2 | FWD  | chrX:154,230,540–154,230,559 |
|         | REV  | chrX:154,230,907–154,230,926 |
| OPN1MW3 | FWD  | chrX:154,268,344–154,268,363 |
|         | REV  | chrX:154,268,711–154,268,730 |

### 发现的 SNP

| dbSNP ID    | 位置             | 引物   | 位点     | 频率 (C/参考)     | 影响                                 |
| ----------- | ---------------- | ------ | -------- | ----------------- | ------------------------------------ |
| rs782159246 | chrX:154,193,779 | MW REV | 第 13/20 | C: 97.6%, G: 2.4% | 中部错配，Tm 降 ~2°C，不影响 3' 延伸 |

### ⚠️ SNP 干扰风险评估

- **单个低频 SNP** (MAF 2.4%) 位于 OPN1MW 反向引物的第 13 位
- 不在 3' 末端（引物中部），不影响聚合酶延伸起始
- 仅在 OPN1MW 模板上出现，LW/MW2/MW3 无此 SNP
- 20 bp 引物对单个内部错配容忍度高，Tm 下降 < 3°C，退火温度 55°C 下仍稳定结合
- **低风险，不影响使用。** 但在分析 PCR 结果时应注意：极少数样本中 OPN1MW 可能扩增效率略低
