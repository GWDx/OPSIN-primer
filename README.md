## 环境

```
pip install biopython gffutils primer3-py
```


## 数据下载所使用的命令

1. 下载 OPN1LW 和 OPN1MW 的基因数据

```
datasets download gene gene-id 5956 --include gene,rna,cds,protein
datasets download gene gene-id 2652 --include gene,rna,cds,protein
datasets download gene gene-id 728458 --include gene,rna,cds,protein
datasets download gene gene-id 101060233 --include gene,rna,cds,protein
```

2. 下载 GFF3 标注

```
datasets download genome accession GCF_000001405.40 --chromosomes X --include genome,gff3
```

3. 筛选出 OPN1LW 和 OPN1MW 基因的 GFF3 注释

```
grep 'GeneID:5956,' genomic.gff > OPN1LW.gff
grep 'GeneID:2652,' genomic.gff > OPN1MW.gff
grep 'GeneID:728458,' genomic.gff > OPN1MW2.gff
grep 'GeneID:101060233,' genomic.gff > OPN1MW3.gff
```
