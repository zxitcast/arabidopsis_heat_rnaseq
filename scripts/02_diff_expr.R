#!/usr/bin/env Rscript
# =============================================
# 02_diff_expr.R (edgeR version, auto-install, labeled volcano)
# 功能: 读入Salmon定量结果，用edgeR进行差异表达分析（无重复）
# 输出: 差异基因列表、带标签的火山图、热图
# =============================================

# ---------- 0. 关键！指定个人R包库路径 ----------
.libPaths(c("~/R/library", .libPaths()))

# 设置工作目录为项目根目录
setwd("~/biotrainee/rnaseq_heat_project")

# ---------- 自动安装缺失的R包 ----------
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager", lib = "~/R/library", 
                     repos = "https://mirrors.westlake.edu.cn/CRAN")

pkg_list <- list(
    list(name = "tximport",   source = "bioc"),
    list(name = "edgeR",      source = "bioc"),
    list(name = "readr",      source = "cran"),
    list(name = "dplyr",      source = "cran"),
    list(name = "ggplot2",    source = "cran"),
    list(name = "pheatmap",   source = "cran"),
    list(name = "stringr",    source = "cran"),
    list(name = "ggrepel",    source = "cran")
)

for (pkg in pkg_list) {
    if (!requireNamespace(pkg$name, quietly = TRUE)) {
        if (pkg$source == "bioc") {
            BiocManager::install(pkg$name, lib = "~/R/library", 
                                 ask = FALSE, update = FALSE)
        } else {
            install.packages(pkg$name, lib = "~/R/library",
                             repos = "https://mirrors.westlake.edu.cn/CRAN")
        }
    }
}

library(tximport)
library(edgeR)
library(readr)
library(dplyr)
library(ggplot2)
library(pheatmap)
library(stringr)
library(ggrepel)

# ---------- 1. 构建转录本到基因的映射 ----------
cdna_file <- "references/Arabidopsis_thaliana.TAIR10.cdna.all.fa"
cdna_lines <- read_lines(cdna_file)
tx_lines <- cdna_lines[grepl("^>", cdna_lines)]

tx_ids_full <- str_extract(tx_lines, "(?<=>)[^ ]+")
tx_ids <- str_replace(tx_ids_full, "\\.[0-9]+$", "")
gene_ids <- tx_ids

tx2gene <- data.frame(tx = tx_ids, gene = gene_ids, stringsAsFactors = FALSE)
tx2gene <- tx2gene[!is.na(tx2gene$gene), ]
tx2gene <- unique(tx2gene)

# ---------- 2. 读入Salmon定量结果 ----------
files <- c(
    SRR11359743 = "results/salmon/SRR11359743/quant.sf",
    SRR11359746 = "results/salmon/SRR11359746/quant.sf"
)
txi <- tximport(files, type = "salmon", tx2gene = tx2gene, ignoreTxVersion = TRUE)

# ---------- 3. 构建 edgeR DGEList 对象 ----------
group <- factor(c("control", "treated"))
counts <- txi$counts

y <- DGEList(counts = counts, group = group)

keep <- rowSums(cpm(y) >= 1) >= 1
y <- y[keep, , keep.lib.sizes = FALSE]

y <- calcNormFactors(y)

# ---------- 4. 差异分析 ----------
bcv <- 0.1
et <- exactTest(y, dispersion = bcv^2)
res <- topTags(et, n = nrow(y))$table
res <- res[order(res$PValue), ]

dir.create("results/diff_expr", showWarnings = FALSE)

write.csv(res, file = "results/diff_expr/DEG_all.csv")

sig_genes <- subset(res, FDR < 0.05 & abs(logFC) > 1)
write.csv(sig_genes, file = "results/diff_expr/DEG_significant.csv")

cat("差异基因总数:", nrow(res), "\n")
cat("显著差异基因数 (FDR<0.05, |logFC|>1):", nrow(sig_genes), "\n")

# ---------- 5. 可视化 ----------
# 火山图（标注Top10上调 + Top10下调）
volcano_data <- res %>%
    mutate(threshold = case_when(
        FDR < 0.05 & logFC > 1  ~ "Up",
        FDR < 0.05 & logFC < -1 ~ "Down",
        TRUE                      ~ "Not Significant"
    ))

top_up <- head(volcano_data %>% filter(threshold == "Up") %>% arrange(FDR), 10)
top_down <- head(volcano_data %>% filter(threshold == "Down") %>% arrange(FDR), 10)
top_labels <- rbind(top_up, top_down)

png("results/diff_expr/volcano_plot.png", width = 1200, height = 800)
ggplot(volcano_data, aes(x = logFC, y = -log10(PValue), color = threshold)) +
    geom_point(alpha = 0.6, size = 0.8) +
    scale_color_manual(values = c("Down" = "blue", "Up" = "red", "Not Significant" = "grey")) +
    labs(title = "Volcano Plot: 0h vs 12h (DNRR)",
         x = "log2 Fold Change", y = "-log10 P-value") +
    theme_minimal() +
    geom_text_repel(data = top_labels,
                    aes(label = rownames(top_labels)),
                    size = 2.5,
                    max.overlaps = 20,
                    box.padding = 0.5,
                    segment.color = "grey50")
dev.off()

# 热图（前50个显著差异基因）
if (nrow(sig_genes) > 0) {
    top50 <- head(sig_genes[order(sig_genes$FDR), ], 50)
    mat <- cpm(y, log = TRUE)[rownames(top50), ]
    png("results/diff_expr/heatmap_top50.png", width = 1000, height = 800)
    pheatmap(mat, scale = "row", labels_row = rownames(mat), show_rownames = FALSE,
             main = "Top 50 Differentially Expressed Genes")
    dev.off()
} else {
    cat("没有显著差异基因，跳过热图。\n")
}

cat("===== 差异分析完成! 结果保存在 results/diff_expr/ 下 =====\n")
