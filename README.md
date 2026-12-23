Differential Expression Analysis of E-MTAB-9275 Using edgeR
================

## 1. Introduction

本報告針對公開轉錄組資料集 **E-MTAB-9275**（[Expression Atlas
E-MTAB-9275](https://www.ebi.ac.uk/gxa/experiments/E-MTAB-9275/Results)）進行差異表現基因分析。該資料集探討小鼠（*Mus
musculus*）骨髓巨噬細胞在野生型（`wild type genotype`）與
*MEF2A*（`MEF2A knockout`）或
*MEF2C/D*（`MEF2C/D knockout`）基因剔除背景下，於不同刺激條件下的 Bulk
RNA-seq 轉錄組變化。透過 `edgeR`
差異表現分析流程，可評估基因型差異對巨噬細胞轉錄組造成的顯著基因表現變化，並作為後續探討巨噬細胞活化與刺激反應調控的基礎。

## 2. Data Loading and Preprocessing

### 2.1 載入套件與讀取資料

``` r
library(edgeR)
library(limma)
library(ggplot2)
library(dplyr)
library(tidyr)
library(knitr)
```

``` r
# 讀取樣本實驗設計表與原始計數矩陣
targets <- read.delim("E-MTAB-9275-experiment-design.tsv", stringsAsFactors = FALSE, check.names = FALSE)
rownames(targets) <- targets$Run

counts_raw <- read.delim("E-MTAB-9275-raw-counts.tsv", stringsAsFactors = FALSE, check.names = FALSE)

# 整理唯一基因識別名稱並對齊樣本順序
gene_ids <- make.unique(ifelse(is.na(counts_raw$`Gene Name`) | counts_raw$`Gene Name` == "",
                               counts_raw$`Gene ID`,
                               paste0(counts_raw$`Gene Name`, "_", counts_raw$`Gene ID`)))
counts_mat <- as.matrix(counts_raw[, rownames(targets)])
rownames(counts_mat) <- gene_ids
mode(counts_mat) <- "integer"

# 建立基因型分組因子
group <- factor(make.names(targets$`Factor Value[genotype]`))

# 檢視樣本 metadata 摘要與前幾列
kable(as.data.frame(table(Genotype = targets$`Factor Value[genotype]`)),
      col.names = c("Genotype", "Sample_Count"),
      caption = "Sample Count by Genotype (E-MTAB-9275)")
```

| Genotype           | Sample_Count |
|:-------------------|-------------:|
| MEF2A knockout     |            8 |
| MEF2C/D knockout   |           12 |
| wild type genotype |           97 |

Sample Count by Genotype (E-MTAB-9275)

``` r
kable(head(targets[, c("Run", "Factor Value[genotype]", "Sample Characteristic[stimulus]", "Sample Characteristic[cell line]", "Analysed")], 10),
      caption = "Sample Metadata Preview (E-MTAB-9275)")
```

|  | Run | Factor Value\[genotype\] | Sample Characteristic\[stimulus\] | Sample Characteristic\[cell line\] | Analysed |
|:---|:---|:---|:---|:---|:---|
| ERR4312213 | ERR4312213 | MEF2C/D knockout | LPS | primary cell line | Yes |
| ERR4312214 | ERR4312214 | MEF2C/D knockout | LPS | primary cell line | Yes |
| ERR4312215 | ERR4312215 | MEF2C/D knockout | LPS | primary cell line | Yes |
| ERR4312216 | ERR4312216 | MEF2C/D knockout | LPS+PGE2 | primary cell line | Yes |
| ERR4312217 | ERR4312217 | MEF2C/D knockout | LPS+PGE2 | primary cell line | Yes |
| ERR4312218 | ERR4312218 | MEF2C/D knockout | LPS+PGE2 | primary cell line | Yes |
| ERR4312219 | ERR4312219 | MEF2C/D knockout | PGE2 | primary cell line | Yes |
| ERR4312220 | ERR4312220 | MEF2C/D knockout | PGE2 | primary cell line | Yes |
| ERR4312221 | ERR4312221 | MEF2C/D knockout | PGE2 | primary cell line | Yes |
| ERR4312222 | ERR4312222 | MEF2C/D knockout | Untreated | primary cell line | Yes |

Sample Metadata Preview (E-MTAB-9275)

### 2.2 低表現基因過濾、TMM 標準化與 MDS 檢視

``` r
y <- DGEList(counts = counts_mat, group = group)

# 過濾低表現量基因
keep <- filterByExpr(y, group = group)
y <- y[keep, , keep.lib.sizes = FALSE]

# 計算 TMM 標準化因子
y <- calcNormFactors(y, method = "TMM")

# 繪製 MDS Plot 檢視樣本分布
plotMDS(y, col = as.numeric(group), main = "MDS Plot of E-MTAB-9275 Samples")
```

![](test2_files/figure-gfm/preprocess-edger-1.png)<!-- -->

## 3. Results

### 3.1 差異表現基因檢定與統計摘要

本分析以 `edgeR` 擬合準概似廣義線性模型（`glmQLFit` 與
`glmQLFTest`），比較 `MEF2C/D knockout` 與 `wild type genotype`
之間的基因表現差異，並以 `FDR < 0.05` 且 `|log2FC| > 1`
作為上下調基因判定門檻。

``` r
design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)

y <- estimateDisp(y, design)
fit <- glmQLFit(y, design)

contrast_mat <- makeContrasts(MEF2C.D.knockout - wild.type.genotype, levels = design)
qlf <- glmQLFTest(fit, contrast = contrast_mat)

deg_table <- topTags(qlf, n = Inf)$table
deg_table$Gene <- rownames(deg_table)
deg_table$Regulation <- dplyr::case_when(
  deg_table$FDR < 0.05 & deg_table$logFC > 1  ~ "Up",
  deg_table$FDR < 0.05 & deg_table$logFC < -1 ~ "Down",
  TRUE                                        ~ "Not_Significant"
)

deg_summary <- deg_table %>%
  count(Regulation, name = "Gene_Count")

kable(deg_summary, caption = "Summary of Differentially Expressed Genes (FDR < 0.05, |log2FC| > 1)")
```

| Regulation      | Gene_Count |
|:----------------|-----------:|
| Down            |        937 |
| Not_Significant |      12981 |
| Up              |        647 |

Summary of Differentially Expressed Genes (FDR \< 0.05, \|log2FC\| \> 1)

``` r
top_degs <- deg_table %>%
  filter(FDR < 0.05) %>%
  arrange(FDR) %>%
  head(15) %>%
  select(Gene, logFC, logCPM, PValue, FDR, Regulation)

kable(top_degs, digits = 4, caption = "Top 15 Differentially Expressed Genes (MEF2C/D KO vs. WT)")
```

|  | Gene | logFC | logCPM | PValue | FDR | Regulation |
|:---|:---|---:|---:|---:|---:|:---|
| H2af-ps2_ENSMUSG00000091383 | H2af-ps2_ENSMUSG00000091383 | 6.0772 | -1.0400 | 0 | 0 | Up |
| Gm4349_ENSMUSG00000097532 | Gm4349_ENSMUSG00000097532 | 4.9210 | -1.2655 | 0 | 0 | Up |
| Prss57_ENSMUSG00000020323 | Prss57_ENSMUSG00000020323 | 4.6620 | -1.1658 | 0 | 0 | Up |
| Serpinb10_ENSMUSG00000092572 | Serpinb10_ENSMUSG00000092572 | 4.7688 | -0.2471 | 0 | 0 | Up |
| Pglyrp1_ENSMUSG00000030413 | Pglyrp1_ENSMUSG00000030413 | 3.2647 | 1.2684 | 0 | 0 | Up |
| Chil3_ENSMUSG00000040809 | Chil3_ENSMUSG00000040809 | 4.4663 | 7.4975 | 0 | 0 | Up |
| Hsd11b1_ENSMUSG00000016194 | Hsd11b1_ENSMUSG00000016194 | 3.7617 | 2.1731 | 0 | 0 | Up |
| Cd177_ENSMUSG00000052212 | Cd177_ENSMUSG00000052212 | 3.5269 | 1.9863 | 0 | 0 | Up |
| Itgb2l_ENSMUSG00000000157 | Itgb2l_ENSMUSG00000000157 | 3.3023 | 0.8125 | 0 | 0 | Up |
| Clec4b2_ENSMUSG00000067767 | Clec4b2_ENSMUSG00000067767 | 3.6748 | -1.0591 | 0 | 0 | Up |
| Ctse_ENSMUSG00000004552 | Ctse_ENSMUSG00000004552 | 2.9513 | 1.3871 | 0 | 0 | Up |
| Gm5960_ENSMUSG00000099775 | Gm5960_ENSMUSG00000099775 | 3.8669 | -0.8911 | 0 | 0 | Up |
| F730016J06Rik_ENSMUSG00000086425 | F730016J06Rik_ENSMUSG00000086425 | 3.5798 | -0.7679 | 0 | 0 | Up |
| Ms4a3_ENSMUSG00000024681 | Ms4a3_ENSMUSG00000024681 | 4.2129 | 0.9274 | 0 | 0 | Up |
| Fer_ENSMUSG00000000127 | Fer_ENSMUSG00000000127 | -2.0421 | 4.0123 | 0 | 0 | Down |

Top 15 Differentially Expressed Genes (MEF2C/D KO vs. WT)

### 3.2 火山圖視覺化

``` r
volcano_df <- deg_table %>%
  mutate(neg_log10_FDR = -log10(pmax(FDR, .Machine$double.xmin)))

ggplot(volcano_df, aes(x = logFC, y = neg_log10_FDR, color = Regulation)) +
  geom_point(alpha = 0.7, size = 1.5) +
  theme_bw() +
  labs(
    title = "Volcano Plot of Differential Expression (E-MTAB-9275)",
    x = "log2 Fold Change",
    y = "-log10(FDR)"
  )
```

![](test2_files/figure-gfm/volcano-plot-1.png)<!-- -->

## 4. Discussion

1.  **轉錄組變化趨勢解讀**：在 `MEF2C/D knockout` 相較於
    `wild type genotype`
    的比較中，火山圖與差異表現統計表呈現出明確的上調（`Up`）與下調（`Down`）基因群，顯示
    *MEF2C/D*
    缺失與小鼠骨髓巨噬細胞轉錄組狀態變化相關。可進一步針對統計顯著性（`FDR`）與倍數變化（`logFC`）突出的候選基因查詢其功能註解與免疫／發炎路徑關聯。
2.  **實驗設計與混雜因子考量**：`E-MTAB-9275`
    原始設計包含多種刺激處理（如 `Untreated`、`LPS`、`PGE2`、`LPS+PGE2`
    等）以及不同細胞來源與樣本數分布。若將所有樣本合併以單一基因型因子進行比較，刺激條件差異可能增加組內變異或影響特定基因的倍數變化幅度。
3.  **後續延伸分析方向**：若要更精準聚焦於特定刺激反應或排除刺激條件差異，可先依
    `Sample Characteristic[stimulus]` 篩選單一刺激條件（例如僅保留
    `Untreated` 或僅保留 `LPS`）後再執行 `edgeR`
    分析，並可進一步補充基因本體論（GO）或路徑富集分析以強化生物學詮釋。
