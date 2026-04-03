#!/usr/bin/env Rscript
# ============================================================
# 珊瑚宿主+共生藻 DESeq2 分析
# 宿主:    A. millepora GCF_013753865.1
# 共生藻:  Cladocopium goreaui GCA_947184155.2
# 设计:    ~ Batch + Condition (方案 A, 6组)
# ============================================================

library(tximport)
library(DESeq2)
library(ggplot2)
library(pheatmap)
library(RColorBrewer)

# ---- 路径设置 ----
BASE       <- "/mnt/e/reanalysis_host_symbiont"
QUANT_DIR  <- file.path(BASE, "04_quant/joint")
REF_DIR    <- file.path(BASE, "03_reference")
OUT_HOST   <- file.path(BASE, "05_deseq2/host")
OUT_SYMB   <- file.path(BASE, "05_deseq2/symbiont")
dir.create(OUT_HOST, showWarnings = FALSE, recursive = TRUE)
dir.create(OUT_SYMB, showWarnings = FALSE, recursive = TRUE)

# ---- 样本元数据 ----
colData <- read.csv(file.path("/mnt/e", "colData_scheme_a.csv"), row.names = 1)
# 确保 Condition 是因子，以 Control 为参考水平
colData$Condition <- factor(colData$Condition,
  levels = c("Control","CO2","Alk_NaOH","Alk_CaOH2","CO2+Alk_NaOH","CO2+Alk_CaOH2"))
colData$Batch     <- factor(colData$Batch)

# quant.sf 路径
sample_ids <- rownames(colData)
files <- file.path(QUANT_DIR, sample_ids, "quant.sf")
names(files) <- sample_ids
stopifnot(all(file.exists(files)))
cat("所有", length(files), "个样本 quant.sf 就绪\n")

# ---- tx2gene 映射表 ----
host_t2g  <- read.table(file.path(REF_DIR, "host_tx2gene.tsv"),
                         header = TRUE, sep = "\t", stringsAsFactors = FALSE)
symb_t2g  <- read.table(file.path(REF_DIR, "symbiont_tx2gene.tsv"),
                         header = TRUE, sep = "\t", stringsAsFactors = FALSE)
joint_t2g <- rbind(host_t2g, symb_t2g)
cat("tx2gene: 宿主", nrow(host_t2g), "+ 共生藻", nrow(symb_t2g), "=", nrow(joint_t2g), "条\n")

# ---- tximport ----
txi <- tximport(files, type = "salmon", tx2gene = joint_t2g,
                ignoreTxVersion = FALSE, countsFromAbundance = "lengthScaledTPM")
cat("tximport 完成，基因矩阵维度:", dim(txi$counts), "\n")

# ---- 分离宿主 / 共生藻 ----
host_genes <- unique(host_t2g$gene_id)
symb_genes <- unique(symb_t2g$gene_id)

all_genes <- rownames(txi$counts)
host_idx  <- all_genes %in% host_genes
symb_idx  <- all_genes %in% symb_genes

cat("宿主基因:", sum(host_idx), "| 共生藻基因:", sum(symb_idx), "\n")

split_txi <- function(txi_obj, idx) {
  list(
    counts          = txi_obj$counts[idx, ],
    abundance       = txi_obj$abundance[idx, ],
    length          = txi_obj$length[idx, ],
    countsFromAbundance = txi_obj$countsFromAbundance
  )
}

txi_host <- split_txi(txi, host_idx)
txi_symb <- split_txi(txi, symb_idx)

# ---- DESeq2: 宿主 ----
cat("\n===== 宿主 DESeq2 =====\n")
dds_host <- DESeqDataSetFromTximport(txi_host, colData = colData,
                                      design = ~ Batch + Condition)
dds_host <- dds_host[rowSums(counts(dds_host) >= 5) >= 4, ]
cat("过滤后宿主基因:", nrow(dds_host), "\n")
dds_host <- DESeq(dds_host)
saveRDS(dds_host, file.path(OUT_HOST, "dds_host.rds"))

# ---- DESeq2: 共生藻 ----
cat("\n===== 共生藻 DESeq2 =====\n")
dds_symb <- DESeqDataSetFromTximport(txi_symb, colData = colData,
                                      design = ~ Batch + Condition)
dds_symb <- dds_symb[rowSums(counts(dds_symb) >= 5) >= 4, ]
cat("过滤后共生藻基因:", nrow(dds_symb), "\n")
dds_symb <- DESeq(dds_symb)
saveRDS(dds_symb, file.path(OUT_SYMB, "dds_symb.rds"))

# ---- 定义 9 个对比并输出结果 ----
contrasts <- list(
  "CO2_vs_Ctrl"              = c("Condition","CO2","Control"),
  "Alk_NaOH_vs_Ctrl"         = c("Condition","Alk_NaOH","Control"),
  "Alk_CaOH2_vs_Ctrl"        = c("Condition","Alk_CaOH2","Control"),
  "CO2Alk_NaOH_vs_Ctrl"      = c("Condition","CO2+Alk_NaOH","Control"),
  "CO2Alk_CaOH2_vs_Ctrl"     = c("Condition","CO2+Alk_CaOH2","Control"),
  "CO2Alk_NaOH_vs_CO2"       = c("Condition","CO2+Alk_NaOH","CO2"),
  "CO2Alk_CaOH2_vs_CO2"      = c("Condition","CO2+Alk_CaOH2","CO2"),
  "Alk_CaOH2_vs_Alk_NaOH"   = c("Condition","Alk_CaOH2","Alk_NaOH"),
  "CO2Alk_CaOH2_vs_CO2Alk_NaOH" = c("Condition","CO2+Alk_CaOH2","CO2+Alk_NaOH")
)

run_contrasts <- function(dds, out_dir, label) {
  sig_summary <- data.frame()
  for (cname in names(contrasts)) {
    res <- results(dds, contrast = contrasts[[cname]], alpha = 0.05)
    res <- res[order(res$padj, na.last = TRUE), ]
    fname <- file.path(out_dir, paste0(cname, ".csv"))
    write.csv(as.data.frame(res), fname)
    n_sig <- sum(res$padj < 0.05 & abs(res$log2FoldChange) >= 1, na.rm = TRUE)
    cat(sprintf("  %s [%s]: %d DEGs (|LFC|>=1, padj<0.05)\n", label, cname, n_sig))
    sig_summary <- rbind(sig_summary, data.frame(contrast=cname, DEGs=n_sig))
  }
  write.csv(sig_summary, file.path(out_dir, "DEG_summary.csv"), row.names = FALSE)
}

cat("\n----- 宿主 对比结果 -----\n")
run_contrasts(dds_host, OUT_HOST, "HOST")

cat("\n----- 共生藻 对比结果 -----\n")
run_contrasts(dds_symb, OUT_SYMB, "SYMB")

# ---- PCA 图 ----
make_pca <- function(dds, out_dir, title) {
  vsd <- vst(dds, blind = FALSE)
  pca_data <- plotPCA(vsd, intgroup = c("Condition","Batch"), returnData = TRUE)
  pct_var  <- round(100 * attr(pca_data, "percentVar"))
  p <- ggplot(pca_data, aes(PC1, PC2, color = Condition, shape = Batch, label = name)) +
    geom_point(size = 3) +
    geom_text(hjust = 1.1, vjust = 0, size = 3) +
    xlab(paste0("PC1: ", pct_var[1], "% variance")) +
    ylab(paste0("PC2: ", pct_var[2], "% variance")) +
    ggtitle(title) +
    theme_bw()
  ggsave(file.path(out_dir, "PCA.pdf"), p, width = 10, height = 8)
  ggsave(file.path(out_dir, "PCA.png"), p, width = 10, height = 8, dpi = 150)
  cat("PCA 图已保存:", out_dir, "\n")
}

make_pca(dds_host, OUT_HOST, "宿主 PCA (A. millepora ref)")
make_pca(dds_symb, OUT_SYMB, "共生藻 PCA (C. goreaui ref)")

# ---- 样本相关热图 ----
make_heatmap <- function(dds, out_dir, title) {
  vsd <- vst(dds, blind = FALSE)
  sampleDists <- dist(t(assay(vsd)))
  mat <- as.matrix(sampleDists)
  colors <- colorRampPalette(rev(brewer.pal(9, "Blues")))(255)
  ann <- data.frame(Condition = colData(dds)$Condition,
                    Batch     = colData(dds)$Batch,
                    row.names = rownames(colData(dds)))
  pdf(file.path(out_dir, "sample_heatmap.pdf"), width = 10, height = 9)
  pheatmap(mat, annotation_row = ann, col = colors,
           main = title, fontsize = 9)
  dev.off()
  cat("热图已保存:", out_dir, "\n")
}

make_heatmap(dds_host, OUT_HOST, "宿主样本距离热图")
make_heatmap(dds_symb, OUT_SYMB, "共生藻样本距离热图")

cat("\n========== 分析完成 ==========\n")
cat("宿主结果:    ", OUT_HOST, "\n")
cat("共生藻结果:  ", OUT_SYMB, "\n")
