#!/usr/bin/env Rscript
# =============================================
# 03_enrichment_FDR.R
# 功能: 用超几何分布检验完成 GO 富集
#       绘图使用 FDR 值
# 依赖: org.At.tair.db, GO.db, ggplot2
# =============================================

.libPaths(c("~/R/library", .libPaths()))
setwd("~/biotrainee/rnaseq_heat_project")

library(org.At.tair.db)
library(GO.db)
library(ggplot2)

# ---------- 1. 读取差异分析结果 ----------
sig_genes <- read.csv("results/diff_expr/DEG_significant.csv", row.names = 1)
res <- read.csv("results/diff_expr/DEG_all.csv", row.names = 1)

up_genes <- rownames(subset(sig_genes, logFC > 1))
down_genes <- rownames(subset(sig_genes, logFC < -1))
bg_genes <- rownames(res)

# ---------- 2. 构建基因→GO 映射表 ----------
gene_go <- AnnotationDbi::select(
    org.At.tair.db,
    keys = bg_genes,
    columns = c("GO"),
    keytype = "TAIR"
)
gene_go <- unique(gene_go[!is.na(gene_go$GO), c("TAIR", "GO")])

# ---------- 3. 超几何分布检验函数 ----------
hyperGO <- function(de_genes, bg_genes, gene_go_map) {
    # 背景中有 GO 注释的基因
    annotated_bg <- unique(gene_go_map$TAIR)
    # 差异基因中也有注释的
    de_annotated <- intersect(de_genes, annotated_bg)
    # 背景基因总数
    total_genes <- length(annotated_bg)
    # 差异基因数
    total_de <- length(de_annotated)
    
    # 遍历每个 GO term
    go_terms <- unique(gene_go_map$GO)
    results <- lapply(go_terms, function(go_term) {
        # 该 GO term 下的所有基因
        term_genes <- gene_go_map$TAIR[gene_go_map$GO == go_term]
        # 背景中属于该 term 的基因数
        term_bg_count <- length(intersect(annotated_bg, term_genes))
        # 差异基因中属于该 term 的基因数
        term_de_count <- length(intersect(de_annotated, term_genes))
        
        # 超几何分布检验
        p_value <- phyper(term_de_count - 1, term_bg_count, total_genes - term_bg_count, total_de, lower.tail = FALSE)
        
        data.frame(
            GO = go_term,
            Term = Term(go_term),
            Count = term_de_count,
            Background = term_bg_count,
            P.Value = p_value,
            stringsAsFactors = FALSE
        )
    })
    results <- do.call(rbind, results)
    results <- results[results$Count > 0, ]          # 至少1个基因
    results$FDR <- p.adjust(results$P.Value, "BH")   # 多重检验校正
    results <- results[order(results$P.Value), ]
    return(results)
}

# ---------- 4. 执行富集分析 ----------
go_up <- hyperGO(up_genes, bg_genes, gene_go)
write.csv(go_up, "results/diff_expr/GO_up.csv", row.names = FALSE)

go_down <- hyperGO(down_genes, bg_genes, gene_go)
write.csv(go_down, "results/diff_expr/GO_down.csv", row.names = FALSE)

# ---------- 5. 可视化（气泡图）----------
# 使用 FDR 进行排序和绘图，更严谨
plot_bubble <- function(data, title, color) {
    if (nrow(data) == 0) return(NULL)
    # 筛选 FDR < 0.05 的前 15 个通路
    sig <- subset(data, FDR < 0.05)
    if (nrow(sig) == 0) sig <- head(data, 15)
    # 按 FDR 排序（从小到大，越小的越显著）
    plot_df <- head(sig[order(sig$FDR), ], 15)
    plot_df$Term <- factor(plot_df$Term, levels = rev(plot_df$Term))
    
    p <- ggplot(plot_df, aes(x = -log10(FDR), y = Term, size = Count)) +
        geom_point(color = color) +
        labs(title = title, x = "-log10(FDR)", y = "") +
        theme_minimal()
    return(p)
}

p1 <- plot_bubble(go_up, "GO Enrichment (Up-regulated)", "red")
p2 <- plot_bubble(go_down, "GO Enrichment (Down-regulated)", "blue")

if (!is.null(p1)) ggsave("results/diff_expr/GO_up_bubble.png", p1, width = 12, height = 8)
if (!is.null(p2)) ggsave("results/diff_expr/GO_down_bubble.png", p2, width = 12, height = 8)

cat("===== GO 富集分析完成! 结果保存在 results/diff_expr/ 下 =====\n")
