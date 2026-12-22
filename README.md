# 一、数据准备

## 1.1 软件准备

```bash
# 软件
gffread v0.12.9; HISAT2 version 2.2.3; trim_galore 2.2.0 (Oxidized Edition); fastp 1.4.0; 
samtools Version: 1.9; featureCounts v2.1.1

# R包
DESeq2 1.50.2; dplyr 2.6.0;  factoextra 2.2.0; ggplot2 4.0.3; ggrastr 1.0.2
```

## 1.2 数据文件目录准备

```bash
###工作目录 01RNAseq/

mkdir -p 01rawdata/log 02ref 03cleandata/log 04mapping 05count 06DEGs
```

## 1.3 测序数据准备

测序数据上传至 `01rawdata`

```bash
###工作目录 01RNAseq/01rawdata

#链接: https://pan.baidu.com/s/13cNpkz_2-OYlRpenAkyuHg?pwd=ts4k 提取码: ts4k 

Unknown_CY477-001T0019_1.fq.gz
Unknown_CY477-001T0019_2.fq.gz
Unknown_CY477-001T0020_1.fq.gz
Unknown_CY477-001T0020_2.fq.gz
Unknown_CY477-001T0021_1.fq.gz
Unknown_CY477-001T0021_2.fq.gz
Unknown_CY477-001T0022_1.fq.gz
Unknown_CY477-001T0022_2.fq.gz
Unknown_CY477-001T0023_1.fq.gz
Unknown_CY477-001T0023_2.fq.gz
Unknown_CY477-001T0024_1.fq.gz
Unknown_CY477-001T0024_2.fq.gz
```

<img src="/assets/01rawdata.png" width="600px">

MD5值检查（检查文件是否有损坏）

```bash
md5sum *.gz > md5check261210.txt &

[tempuser@yanglab 01rawdata]$ cat ./md5check261210.txt
580cfc39f2ccf86999f49acf971a71e0  Unknown_CY477-001T0019_1.fq.gz
e923ad908228b82063dda4d22c201f01  Unknown_CY477-001T0019_2.fq.gz
d0dbbaca39e0cf0920112f915567040b  Unknown_CY477-001T0020_1.fq.gz
d5f5b67daf285ced850d87d2e316f33c  Unknown_CY477-001T0020_2.fq.gz
00953673d3ce7156cfe221074eae6281  Unknown_CY477-001T0021_1.fq.gz
05d53942fa599e8a75acb69d6a2193de  Unknown_CY477-001T0021_2.fq.gz
46bb4e2aa0e1dc5f5b10f686f6db23f6  Unknown_CY477-001T0022_1.fq.gz
c77c37b9ab8d4b391467b1938c574798  Unknown_CY477-001T0022_2.fq.gz
d8b537420a7f0aa0b363a8e114c93479  Unknown_CY477-001T0023_1.fq.gz
9fbf662e924e621999a3efefe69c55e4  Unknown_CY477-001T0023_2.fq.gz
634ecadd4812a94e6ee70bb575589aa3  Unknown_CY477-001T0024_1.fq.gz
589e37a6e0fc7986b5cffcba0e7830ef  Unknown_CY477-001T0024_2.fq.gz
```

- sampleName_clientId.txt 测序文件对应的样本名
    
    ```bash
    #sampleName	clientId
    UnknownCY477-001T0019	CGT-1
    UnknownCY477-001T0020	CGT-2
    UnknownCY477-001T0021	CGT-3
    UnknownCY477-001T0022	DGT-1
    UnknownCY477-001T0023	DGT-2
    UnknownCY477-001T0024	DGT-3
    ```
    

参考基因组相关数据上传至`02ref`

```bash
###工作目录 01RNAseq/02ref

# 参考基因组数据 http://cucurbitgenomics.org/v2/ftp/genome/cucumber/Chinese_long/v3/ChineseLong_genome_v3.fa.gz
Cucumber_201809_Chr.fa

# 参考基因组注释文件 http://cucurbitgenomics.org/v2/ftp/genome/cucumber/Chinese_long/v3/ChineseLong_v3.gff3.gz
Cucumber_V3_chr_201810.gff3
```

<img src="/assets/02genome.png" width="600px">

# 二、linux服务器端数据分析

## 2.1 基因注释处理、构建index

```bash
###工作目录 01RNAseq/02ref

# 基因注释处理，将基因组注释信息Gff3格式转换为GTF 格式
gffread Cucumber_V3_chr_201810.gff3 -T -o genes.gtf

# 参考基因组文件构建索引
hisat2-build Cucumber_201809_Chr.fa genome
```

<img src="/assets/03genome-index.png" width="600px">

## 2.2 数据质控过滤

```bash
###工作目录 01RNAseq/03cleandata
# nohup bash 03cleandata.sh > 03cleandata.log.txt 2>&1 &

# trim_galore 进行质控
for i in `ls ../01rawdata/*_1.fq.gz`
do
    trim_galore -j 25 -q 25 --phred33 --length 35 -e 0.1  --output_dir ./ --no_report_file --paired $i ${i%_*}_2.fq.gz 
done
```
<img src="/assets/03cleandata.png" width="600px">

- fastp指令检查*（如果需要过滤前、过滤后的数据质量信息进行以下步骤）
    
    ```bash
    ## 过滤前
    ###工作目录 01RNAseq/01rawdata/log
    for r1 in ../*_1.fq.gz; do
      r2="${r1/_1.fq.gz/_2.fq.gz}"
      base=$(basename "$r1" "_1.fq.gz")
      fastp -i "$r1" -I "$r2" -o "${base}_1.fq.gz" -O "${base}_2.fq.gz" -h "${base}.html" -j "${base}.json" -w 4
    done
    
    rm *.gz
    
    ## 过滤后
    ###工作目录 01RNAseq/03cleandata/log
    for r1 in ../*_1_val_1.fq.gz; do
      r2="${r1/_1_val_1.fq.gz/_2_val_2.fq.gz}"
      base=$(basename "$r1" "_1_val_1.fq.gz")
      fastp -i "$r1" -I "$r2" -o "${base}_1.fq.gz" -O "${base}_2.fq.gz" -h "${base}.html" -j "${base}.json" -w 10
    done
    
    rm *.gz
    ```
    

## 2.3 序列比对**与BAM文件**

```bash
###工作目录 01RNAseq/04mapping
# nohup bash 04mapping.sh > 04mapping.log.txt 2>&1 &

for i in ../03cleandata/*_1_val_1.fq.gz
do
    sample=$(basename ${i%_1_val_1.fq.gz})
    j=${i/_1_val_1.fq.gz/_2_val_2.fq.gz}
    echo "Mapping $sample"

    hisat2 -p 24 -x ../02ref/genome -1 $i -2 $j --summary-file ./${sample}.stats | \
    samtools view -@ 24 -ShuF 4 -f 2 -q 30 - | \
    samtools sort -@ 24 -o ./${sample}.sorted.bam
    samtools index ./${sample}.sorted.bam
done
```
<img src="/assets/04mapping.png" width="600px">

- hisat2比对信息统计
    
    ```bash
    ###工作目录 01RNAseq/04mapping
    
    echo -e "sample\ttotal_reads\tconcordant_unique\tconcordant_unique_rate\tunmapping_reads\toverall_alignment_rate" > ComparisonRate.txt
    
    for f in *.stats; do
        sample=${f%.stats}
    
        total=$(grep "reads; of these" "$f" | awk '{print $1}')
        cu_num=$(grep "aligned concordantly exactly 1 time" "$f" | awk '{print $1}')
        cu_rate=$(grep "aligned concordantly exactly 1 time" "$f" | awk -F'[()]' '{print $2}' | tr -d '%')
        unmapping=$(grep "pairs aligned 0 times concordantly or discordantly; of these" "$f" | awk '{print $1}')
        overall=$(grep "overall alignment rate" "$f" | awk '{print $1}' | tr -d '%')
    
        echo -e "${sample}\t${total}\t${cu_num}\t${cu_rate}\t${unmapping}\t${overall}" >> ComparisonRate.txt
    done
    
    echo -e "sample\tUnique_Match_Reads\tTotal_Unmapped_Reads\tOverall_Alignment_Rate" > ComparisonResult.txt
    awk '{print""$1"\t"$3"("$4"%)\t"$5"\t"$6"%"}' ComparisonRate.txt | grep -v "sample" >> ComparisonResult.txt
    rm ComparisonRate.txt
    ```
    
    比对信息在`ComparisonResult.txt`文件中，可自行查看

    <img src="/assets/04mapping_result.png" width="600px">

    ⚠️ 注意：不同版本的 hisat2 软件统计的结果格式可能有所不同，导致代码报错，需要再想办法解决。
    

## 2.4 **基因表达定量**

```bash
###工作目录 01RNAseq/05count

#featureCounts 基因定量计数
featureCounts -g gene_id -a ../02ref/genes.gtf -Q 10 --primary -s 0 -p -T 20 -o counts.txt ../04mapping/*.sorted.bam 

#生成计数矩阵，去除 2-6 列 , 根据样本数目，保留相应列
cut -f 1,7- counts.txt | grep -v "^#" | tr '\t' ',' > counts.csv

## 手动修改counts.csv中的样本名称，并排列成对照组在前，实验组在后
```
<img src="/assets/05counts.png" width="600px">

# 三、R语言数据处理

## 3.1 DESeq2差异表达分析

将`counts.txt` 文件进行整理，修改好样本名，注意对照组数据在前，处理在后

```r
################################################
##  转录组差异表达分析
################################################

##设定工作目录
setwd(r"(D:\BIO\01RNAseq\DGT_CGT)")

library(DESeq2)

# 1. 参数设置 ------------------------------------------------
FILE <- "counts.csv"
N <- c(3, 3)       # 对照组、处理组样本数量
PADJ <- 0.05       # 显著性阈值
LOGFC <- 1         # 差异倍数阈值

# 2. 读取数据与样本分组 --------------------------------------
countdata <- as.matrix(read.csv(FILE, row.names = 1, check.names = FALSE))

condition <- factor(rep(c("Control", "Treatment"), N),
                    levels = c("Control", "Treatment"))
colData <- data.frame(condition, row.names = colnames(countdata))

# 3. 构建DESeq2对象及低表达基因过滤 ---------------------------
dds <- DESeqDataSetFromMatrix(countData = countdata, colData = colData, design = ~ condition)
dds <- dds[rowSums(counts(dds)) > 1, ]

# 查看各样本Reads数量
barplot(colSums(counts(dds)), las = 3, col = rep(c("#70A5D9", "#F0868C"), N))

# 4. 差异表达分析 --------------------------------------------
dds <- DESeq(dds)
res <- as.data.frame(results(dds, contrast = c("condition", "Treatment", "Control")))

# 5. 差异基因筛选 --------------------------------------------
DEG_padj <- subset(res, !is.na(padj) & padj < PADJ)
DEG_logFC <- subset(DEG_padj, abs(log2FoldChange) > LOGFC)

# 6. 结果导出 ------------------------------------------------
dir1 <- paste0("padj", PADJ)
dir2 <- paste0("lg2FC", LOGFC, "_padj", PADJ)

dir.create(dir1, showWarnings = FALSE)
dir.create(dir2, showWarnings = FALSE)

write.csv(res, "deg_result.csv")
write.csv(DEG_padj, file.path(dir1, paste0(dir1, ".csv")))
write.csv(DEG_logFC, file.path(dir2, paste0(dir2, ".csv")))

# 7. 差异基因数量统计 ----------------------------------------
c(Total = nrow(res), Significant = nrow(DEG_padj), DEGs = nrow(DEG_logFC),
  Up = sum(DEG_logFC$log2FoldChange > 0),
  Down = sum(DEG_logFC$log2FoldChange < 0))
```

- counts.csv格式
    
    ```bash
    Geneid	DGT-1	DGT-2	DGT-3	CGT-1	CGT-2	CGT-3
    CsaV3_1G000010	4774	4845	5242	3902	5349	5605
    CsaV3_1G000020	23855	27160	27198	30010	23522	24388
    CsaV3_1G000030	3177	3820	3663	3410	3355	3306
    CsaV3_1G000040	1314	1449	1536	1464	1215	1274
    CsaV3_1G000050	103	108	115	70	130	91
    CsaV3_1G000060	10	6	9	17	1	7
    ```
    

## 3.2 PCA绘图

```r
################################################
## PCA - 转录组主成分分析
################################################

# setwd(r"(D:\BIO\01RNAseq\DGT_CGT)")

library(DESeq2)
library(factoextra)
library(ggplot2)

# 1. 参数设置 ------------------------------------------------
FILE <- "counts.csv"
COLS <- c("#70A5D9", "#F0868C","#F5AA61","#AC99D2")

# 2. 数据读取与样本分组 ---------------------------------------
mydata <- read.csv(FILE, header = TRUE, row.names = 1, check.names = FALSE)
countMatrix <- as.matrix(mydata)

sample_names <- colnames(countMatrix)
sample_prefix <- sub("-[0-9]+$", "", sample_names)
group <- factor(sample_prefix, levels = unique(sample_prefix))

cond <- data.frame(condition = group, row.names = sample_names)

# 3. 数据过滤与VST标准化 --------------------------------------
countMatrix <- countMatrix[rowSums(countMatrix) > 10, , drop = FALSE]
dds <- DESeqDataSetFromMatrix(countData = countMatrix, colData = cond, design = ~1)
dds_norm <- t(assay(vst(dds)))

# 4. PCA计算 -------------------------------------------------
data.pca <- prcomp(dds_norm, scale. = FALSE)
variance <- data.pca$sdev^2
variance_percent <- round(variance / sum(variance) * 100, 1)

# 5. PCA可视化 -----------------------------------------------
p <- fviz_pca_ind(data.pca,
                  geom = "point", pointsize = 5, pointshape = 21,
                  mean.point = FALSE, addEllipses = TRUE,
                  col.ind = "NA", fill.ind = group, palette = COLS,
                  ellipse.type = "confidence", ellipse.level = 0.9,
                  axes.linetype = "blank") +
  ggtitle("") +
  theme_classic() +
  theme(panel.border = element_rect(fill = NA, color = "black", linewidth = 1),
        panel.background = element_rect(fill = "white", color = NA),
        panel.grid = element_blank(),
        text = element_text(family = "serif"),
        axis.text = element_text(color = "black", size = 18),
        axis.title.x = element_text(size = 18, margin = margin(t = 10)),
        axis.title.y = element_text(size = 18, margin = margin(r = 10)),
        legend.text = element_text(size = 14),
        legend.title = element_blank()) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", linewidth = 0.3) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "black", linewidth = 0.3) +
  xlab(paste0("PC1 (", variance_percent[1], "%)")) +
  ylab(paste0("PC2 (", variance_percent[2], "%)"))

p

# 6. 保存结果 ------------------------------------------------
ggsave("PCA.pdf", plot = p, width = 7.5, height = 6)
```
<img src="/assets/R-PCA.png" width="400px">

## 3.3 火山图

### 微生信作图

微生信绘图网址：https://www.bioinformatics.com.cn/?keywords=火山图

```bash
第1列是基因名，或者miRNA名，circRNA名字等，必需唯一；
第2列是log2fc，上调>=0，下调<0，不能为空，inf，-inf；
第3列为p值或fdr值，不能为空，NA等。
```

### Rstudio作图

```r
################################################
## Volcano - 转录组差异表达火山图
################################################
# setwd(r"(D:\BIO\01RNAseq\DGT_CGT)")

library(dplyr)
library(ggplot2)
library(ggrastr)

# 1. 参数设置 ------------------------------------------------
FILE <- "deg_result.csv"
LOGFC <- 1
PADJ <- 0.05

COLS <- c("Down regulated" = "#70A5D9",
          "Not sig" = "#A6A6A6",
          "Up regulated" = "#F0868C")

# 2. 数据读取与差异基因分类 -----------------------------------
deg <- read.csv(FILE, row.names = 1, check.names = FALSE) %>%
  filter(is.finite(log2FoldChange), !is.na(padj)) %>%
  mutate(regulation = case_when(
    log2FoldChange > LOGFC & padj < PADJ ~ "Up regulated",
    log2FoldChange < -LOGFC & padj < PADJ ~ "Down regulated",
    TRUE ~ "Not sig"),
    regulation = factor(regulation, levels = names(COLS)),
    logP = -log10(pmax(padj, 1e-200)))

# 3. 差异基因统计与图例设置 -----------------------------------
stat <- table(deg$regulation)
print(stat)

labels <- paste0(names(stat), " (", as.integer(stat), ")")

# 4. 火山图绘制 ----------------------------------------------
p <- ggplot(deg, aes(log2FoldChange, logP, color = regulation)) +
  geom_point_rast(alpha = 0.7, size = 3) +
  scale_color_manual(values = COLS, labels = labels, drop = FALSE) +
  geom_vline(xintercept = c(-LOGFC, LOGFC), linetype = "dashed",
             color = "gray80", alpha = 0.8) +
  geom_hline(yintercept = -log10(PADJ), linetype = "dashed",
             color = "gray80", alpha = 0.8) +
  labs(x = expression(log2),
       y = expression(-log10), color = NULL) +
  theme_minimal() +
  theme(axis.ticks = element_line(linewidth = 0.5),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
        axis.text = element_text(color = "black", size = 20),
        axis.title.x = element_text(size = 20, margin = margin(t = 10)),
        axis.title.y = element_text(size = 20, margin = margin(r = 10)),
        legend.position = "top", legend.text = element_text(size = 17),
        plot.margin = margin(5, 20, 5, 5)) +
  guides(color = guide_legend(override.aes = list(size = 4)))

p

# 5. 保存结果 ------------------------------------------------
ggsave("Volcano.pdf", p, width = 8, height = 8)
```
<img src="/assets/R-Volcano.png" width="400px">

## 3.4.富集分析

参考教程：https://mp.weixin.qq.com/s/oBJ3H_avPqdx9CDnzO_tXg

### 3.4.1 GO富集分析

```bash
TBtools → GO & KEGG → Gene Ontology → Go Enrichment

1.输入go-basic.obo文件
2.输入ChineseLong v3.annotations.GO.txt文件
3.输入差异基因编号
4.设置输出目录


富集分析绘图
GO&KEGG → Common Tools → Enrichment Bar Plot

输入分析好的GO文件
设置Max Team to Show:10
```

### 3.4.2 KEGG分析

```bash
TBtools → GO & KEGG → KEGG → KEGG Enrichment Anlyse

1.输入TBtools.KeggBackEnd文件
2.输入ChineseLong v3.annotations.KEGG_Knum.txt文件
3.输入差异基因编号
4.设置输出目录
```

# 四、分析结果文件数据整理