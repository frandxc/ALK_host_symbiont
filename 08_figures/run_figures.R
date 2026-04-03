#!/usr/bin/env Rscript
# ============================================================
# STEP 5: Publication-quality figures (Fig 1-4 + SVG mechanism)
# ============================================================
suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
  library(DESeq2)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(RColorBrewer)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
})

BASE     <- "/mnt/e/reanalysis_host_symbiont"
HOST_DIR <- file.path(BASE, "05_deseq2/host")
ANN_DIR  <- file.path(BASE, "07_annotation")
FIG_DIR  <- file.path(BASE, "08_figures")
dir.create(FIG_DIR, showWarnings=FALSE, recursive=TRUE)

# Nature/NEE style theme
theme_nature <- function(base_size=11) {
  theme_bw(base_size=base_size) +
  theme(
    panel.grid.minor  = element_blank(),
    panel.grid.major  = element_line(linewidth=0.3, color="grey90"),
    panel.border      = element_rect(linewidth=0.7, color="black"),
    axis.ticks        = element_line(linewidth=0.5),
    strip.background  = element_rect(fill="grey95", color="black", linewidth=0.5),
    strip.text        = element_text(face="bold", size=base_size-1),
    legend.key.size   = unit(4, "mm"),
    plot.title        = element_text(face="bold", size=base_size),
    axis.text         = element_text(color="black"),
    legend.background = element_blank(),
    legend.key        = element_blank()
  )
}

# Condition color palette
cond_colors <- c(
  "Control"        = "#4878D0",
  "CO2"            = "#EE854A",
  "Alk_NaOH"       = "#6ACC65",
  "Alk_CaOH2"      = "#D65F5F",
  "CO2+Alk_NaOH"   = "#956CB4",
  "CO2+Alk_CaOH2"  = "#8C613C"
)

# Load annotation
ann <- read_tsv(file.path(ANN_DIR, "host_annotation_full.tsv"),
                col_types=cols(.default="c"), show_col_types=FALSE)

load_res <- function(fname) {
  df <- read.csv(file.path(HOST_DIR, fname), row.names=1)
  df$gene_id <- rownames(df); df
}

cat("Loading DESeq2 results...\n")
res_list <- list(
  "CO2 vs Ctrl"              = load_res("CO2_vs_Ctrl.csv"),
  "Alk NaOH vs Ctrl"         = load_res("Alk_NaOH_vs_Ctrl.csv"),
  "Alk CaOH2 vs Ctrl"        = load_res("Alk_CaOH2_vs_Ctrl.csv"),
  "CO2+Alk NaOH vs Ctrl"     = load_res("CO2Alk_NaOH_vs_Ctrl.csv"),
  "CO2+Alk CaOH2 vs Ctrl"    = load_res("CO2Alk_CaOH2_vs_Ctrl.csv"),
  "CO2+Alk NaOH vs CO2"      = load_res("CO2Alk_NaOH_vs_CO2.csv"),
  "CO2+Alk CaOH2 vs CO2"     = load_res("CO2Alk_CaOH2_vs_CO2.csv"),
  "Alk CaOH2 vs Alk NaOH"    = load_res("Alk_CaOH2_vs_Alk_NaOH.csv"),
  "CO2+CaOH2 vs CO2+NaOH"    = load_res("CO2Alk_CaOH2_vs_CO2Alk_NaOH.csv")
)

# ============================================================
# Fig 1: PCA + Sample heatmap  (reuse existing but save as Fig1)
# ============================================================
cat("Fig 1: Loading dds for PCA...\n")
dds_host <- readRDS(file.path(HOST_DIR, "dds_host.rds"))
vsd <- vst(dds_host, blind=FALSE)
pca_data <- plotPCA(vsd, intgroup=c("Condition","Batch"), returnData=TRUE)
pct_var  <- round(100 * attr(pca_data, "percentVar"))

# PCA plot
p_pca <- ggplot(pca_data, aes(PC1, PC2, color=Condition, shape=Batch, label=name)) +
  geom_point(size=3.5, alpha=0.9) +
  geom_text_repel(size=2.8, max.overlaps=15, segment.size=0.3) +
  scale_color_manual(values=cond_colors) +
  scale_shape_manual(values=c("early_batch"=17, "pH_explicit"=16, "Z_series"=15)) +
  xlab(sprintf("PC1: %d%% variance", pct_var[1])) +
  ylab(sprintf("PC2: %d%% variance", pct_var[2])) +
  theme_nature() +
  labs(title="Host transcriptome PCA",
       subtitle="A. millepora, n=24 samples, ~ Batch + Condition")

ggsave(file.path(FIG_DIR, "Fig1A_PCA.pdf"), p_pca, width=8, height=6)
ggsave(file.path(FIG_DIR, "Fig1A_PCA.png"), p_pca, width=8, height=6, dpi=300)
cat("Fig1A saved\n")

# Sample distance heatmap (ComplexHeatmap version)
sampleDists <- dist(t(assay(vsd)))
mat <- as.matrix(sampleDists)
col_ann <- data.frame(
  Condition = colData(dds_host)$Condition,
  Batch     = colData(dds_host)$Batch,
  row.names = rownames(colData(dds_host))
)
ha <- HeatmapAnnotation(
  df = col_ann,
  col = list(
    Condition = cond_colors,
    Batch = c("early_batch"="#E41A1C", "pH_explicit"="#377EB8", "Z_series"="#4DAF4A")
  ),
  annotation_legend_param = list(Condition=list(title="Condition"),
                                  Batch=list(title="Batch"))
)
col_fun <- colorRamp2(seq(0, max(mat), length.out=9),
                       rev(brewer.pal(9, "Blues")))
ht <- Heatmap(mat, name="Distance",
              col = col_fun,
              top_annotation = ha,
              left_annotation = rowAnnotation(df=col_ann,
                col=list(Condition=cond_colors,
                         Batch=c("early_batch"="#E41A1C","pH_explicit"="#377EB8","Z_series"="#4DAF4A")),
                show_annotation_name=FALSE),
              show_row_names = TRUE,
              show_column_names = FALSE,
              row_names_gp = gpar(fontsize=8),
              heatmap_legend_param = list(title="Euclidean\nDistance"),
              column_title = "Sample Distance Matrix (VST)")

pdf(file.path(FIG_DIR, "Fig1B_sample_distance.pdf"), width=10, height=9)
draw(ht)
dev.off()
cat("Fig1B saved\n")

# ============================================================
# Fig 2: DEG overview
# ============================================================
cat("Fig 2: DEG barplot...\n")

deg_summary <- lapply(names(res_list), function(nm) {
  res <- res_list[[nm]]
  sig <- res %>% filter(!is.na(padj), padj<0.05, abs(log2FoldChange)>=1)
  data.frame(
    contrast  = nm,
    n_up      = sum(sig$log2FoldChange > 0),
    n_down    = sum(sig$log2FoldChange < 0),
    n_total   = nrow(sig),
    stringsAsFactors = FALSE
  )
}) %>% bind_rows()

deg_long <- deg_summary %>%
  pivot_longer(c(n_up, n_down), names_to="direction", values_to="n") %>%
  mutate(
    direction = factor(direction, levels=c("n_up","n_down"),
                       labels=c("Up-regulated","Down-regulated")),
    n_signed  = ifelse(direction=="Down-regulated", -n, n),
    contrast  = factor(contrast, levels=rev(names(res_list)))
  )

p_bar <- ggplot(deg_long, aes(x=contrast, y=n_signed, fill=direction)) +
  geom_col(width=0.7) +
  geom_hline(yintercept=0, linewidth=0.5) +
  scale_fill_manual(values=c("Up-regulated"="#D62728","Down-regulated"="#1F77B4"),
                    name="Direction") +
  coord_flip() +
  scale_y_continuous(labels=function(x) abs(x),
                     breaks=seq(-8000,8000,2000)) +
  labs(x=NULL, y="Number of DEGs (|log2FC| >= 1, padj < 0.05)",
       title="Differential gene expression overview",
       subtitle="Host (A. millepora), n=38,598 genes tested") +
  theme_nature() +
  theme(legend.position="bottom")

ggsave(file.path(FIG_DIR, "Fig2A_DEG_barplot.pdf"), p_bar, width=9, height=5.5)
ggsave(file.path(FIG_DIR, "Fig2A_DEG_barplot.png"), p_bar, width=9, height=5.5, dpi=300)
cat("Fig2A saved\n")

# ============================================================
# Fig 2B-E: Volcano plots for 4 key contrasts
# ============================================================
make_volcano <- function(res, title, highlight_n=15) {
  df <- res %>%
    mutate(
      sig = case_when(
        is.na(padj) ~ "ns",
        padj >= 0.05 | abs(log2FoldChange) < 1 ~ "ns",
        log2FoldChange >= 1 ~ "up",
        log2FoldChange <= -1 ~ "down",
        TRUE ~ "ns"
      )
    ) %>%
    left_join(ann %>% select(gene_id=transcript_id, sp_desc, product), by="gene_id") %>%
    mutate(label = case_when(
      sp_desc != "" & sp_desc != "NA" ~ sp_desc,
      TRUE ~ sub(".*protein ", "", product) %>% sub(" \\[.*", "", .)
    )) %>%
    mutate(mlog10p = pmin(-log10(pvalue + 1e-320), 150))

  # Top genes to label
  top_up <- df %>% filter(sig=="up")   %>% slice_min(padj, n=highlight_n)
  top_dn <- df %>% filter(sig=="down") %>% slice_min(padj, n=highlight_n)
  to_label <- bind_rows(top_up, top_dn)

  n_up   <- sum(df$sig=="up",   na.rm=TRUE)
  n_down <- sum(df$sig=="down", na.rm=TRUE)

  ggplot(df, aes(log2FoldChange, mlog10p, color=sig)) +
    geom_point(data=. %>% filter(sig=="ns"), size=0.5, alpha=0.3, color="grey70") +
    geom_point(data=. %>% filter(sig!="ns"), size=1.2, alpha=0.8) +
    geom_text_repel(data=to_label, aes(label=label),
                    size=2.3, max.overlaps=20, segment.size=0.2,
                    box.padding=0.3, force=2) +
    geom_vline(xintercept=c(-1,1), linetype="dashed", linewidth=0.4, color="grey40") +
    geom_hline(yintercept=-log10(0.05), linetype="dashed", linewidth=0.4, color="grey40") +
    scale_color_manual(values=c("up"="#D62728","down"="#1F77B4","ns"="grey70"),
                       guide="none") +
    annotate("text", x=Inf, y=Inf, hjust=1.1, vjust=1.5,
             label=sprintf("Up: %d", n_up), color="#D62728", size=3.5, fontface="bold") +
    annotate("text", x=-Inf, y=Inf, hjust=-0.1, vjust=1.5,
             label=sprintf("Down: %d", n_down), color="#1F77B4", size=3.5, fontface="bold") +
    labs(x="log2 Fold Change", y="-log10(p-value)", title=title) +
    theme_nature()
}

volcano_contrasts <- list(
  list(res=res_list[["CO2 vs Ctrl"]],           nm="CO2 vs Control",            fn="Fig2B_volcano_CO2"),
  list(res=res_list[["Alk NaOH vs Ctrl"]],      nm="Alk NaOH vs Control",       fn="Fig2C_volcano_NaOH"),
  list(res=res_list[["Alk CaOH2 vs Alk NaOH"]], nm="Alk CaOH2 vs Alk NaOH (Ca2+ effect)", fn="Fig3A_volcano_Ca"),
  list(res=res_list[["CO2+CaOH2 vs CO2+NaOH"]], nm="CO2+CaOH2 vs CO2+NaOH (Acid+Ca2+ effect)", fn="Fig3B_volcano_AcidCa")
)

for (vc in volcano_contrasts) {
  p <- make_volcano(vc$res, vc$nm)
  ggsave(file.path(FIG_DIR, paste0(vc$fn, ".pdf")), p, width=7, height=6)
  ggsave(file.path(FIG_DIR, paste0(vc$fn, ".png")), p, width=7, height=6, dpi=300)
  cat(vc$fn, "saved\n")
}

# ============================================================
# Fig 3C: Ca gene set overlap (UpSet-style with ggplot2)
# ============================================================
cat("Fig 3C: Ca2+ gene overlap plot...\n")
ca_sets <- read_tsv(file.path(ANN_DIR, "ca_specific_gene_sets.tsv"), show_col_types=FALSE)

set_counts <- ca_sets %>% count(set) %>%
  mutate(set = factor(set, levels=c("Ca_specific_UP","Ca_specific_DOWN",
                                     "Ca_shared_UP","Ca_shared_DOWN")))

p_sets <- ggplot(set_counts, aes(set, n, fill=set)) +
  geom_col(width=0.6) +
  geom_text(aes(label=n), vjust=-0.3, size=3.5, fontface="bold") +
  scale_fill_manual(values=c(
    "Ca_specific_UP"   = "#D62728",
    "Ca_specific_DOWN" = "#1F77B4",
    "Ca_shared_UP"     = "#FF7F0E",
    "Ca_shared_DOWN"   = "#AEC7E8"
  ), guide="none") +
  scale_x_discrete(labels=c(
    "Ca_specific_UP"   = "Ca2+-specific\nUp-regulated",
    "Ca_specific_DOWN" = "Ca2+-specific\nDown-regulated",
    "Ca_shared_UP"     = "Shared with\nacid+Ca2+ Up",
    "Ca_shared_DOWN"   = "Shared with\nacid+Ca2+ Down"
  )) +
  labs(y="Number of genes", x=NULL,
       title="Ca2+ effect gene sets",
       subtitle="Alk CaOH2 vs NaOH vs CO2+CaOH2 vs CO2+NaOH") +
  theme_nature() +
  theme(axis.text.x=element_text(size=9))

ggsave(file.path(FIG_DIR, "Fig3C_Ca_gene_sets.pdf"), p_sets, width=7, height=5)
ggsave(file.path(FIG_DIR, "Fig3C_Ca_gene_sets.png"), p_sets, width=7, height=5, dpi=300)
cat("Fig3C saved\n")

# ============================================================
# Fig 3D: DEG comparison heatmap (key contrasts side-by-side)
# ============================================================
cat("Fig 3D: DEG comparison heatmap...\n")
deg_summary2 <- deg_summary %>%
  mutate(contrast = factor(contrast, levels=names(res_list)))

p_comp <- ggplot(deg_summary, aes(x=reorder(contrast, n_total))) +
  geom_segment(aes(xend=contrast, y=0, yend=n_up), color="#D62728", linewidth=5, alpha=0.8) +
  geom_segment(aes(xend=contrast, y=0, yend=-n_down), color="#1F77B4", linewidth=5, alpha=0.8) +
  geom_hline(yintercept=0, linewidth=0.5) +
  coord_flip() +
  scale_y_continuous(labels=abs) +
  labs(x=NULL, y="DEGs", title="DEG counts by contrast") +
  theme_nature()
ggsave(file.path(FIG_DIR, "Fig3D_DEG_comparison.pdf"), p_comp, width=8, height=5)
ggsave(file.path(FIG_DIR, "Fig3D_DEG_comparison.png"), p_comp, width=8, height=5, dpi=300)

# ============================================================
# Fig 4A: GO enrichment bubble plot
# ============================================================
cat("Fig 4A: GO bubble plot...\n")
enr_files <- list.files(file.path(ANN_DIR, "enrichment"), pattern="_GO_BP.tsv$", full.names=TRUE)

if (length(enr_files) > 0) {
  all_enr <- lapply(enr_files, function(f) {
    df <- read_tsv(f, show_col_types=FALSE)
    contrast <- gsub("_GO_BP.tsv$", "", basename(f))
    df$contrast <- contrast; df
  }) %>% bind_rows()

  # Top terms per contrast
  top_enr <- all_enr %>%
    filter(!is.na(p.adjust), p.adjust < 0.05) %>%
    group_by(contrast) %>%
    slice_min(p.adjust, n=8) %>%
    ungroup()

  if (nrow(top_enr) > 0) {
    top_enr <- top_enr %>%
      mutate(
        Description2 = coalesce(get("Description.x"), ID),
        GeneRatio_num = sapply(GeneRatio, function(x) {
          parts <- strsplit(x, "/")[[1]]; as.numeric(parts[1])/as.numeric(parts[2])
        })
      )

    p_bubble <- ggplot(top_enr, aes(contrast, reorder(Description2, -p.adjust),
                                     size=GeneRatio_num, color=-log10(p.adjust))) +
      geom_point(alpha=0.85) +
      scale_color_gradient(low="#74C476", high="#B2182B", name="-log10(padj)") +
      scale_size_continuous(range=c(2, 8), name="Gene Ratio") +
      labs(x=NULL, y=NULL, title="GO Biological Process enrichment") +
      theme_nature(base_size=10) +
      theme(axis.text.x=element_text(angle=30, hjust=1, size=8))

    ggsave(file.path(FIG_DIR, "Fig4A_GO_bubble.pdf"), p_bubble,
           width=max(8, length(unique(top_enr$contrast))*2.5), height=8)
    ggsave(file.path(FIG_DIR, "Fig4A_GO_bubble.png"), p_bubble,
           width=max(8, length(unique(top_enr$contrast))*2.5), height=8, dpi=300)
    cat("Fig4A saved\n")
  } else {
    cat("No significant GO terms found for bubble plot\n")
  }
}

# ============================================================
# Fig 4B: Functional module heatmap
# ============================================================
cat("Fig 4B: Functional module heatmap...\n")
mod_df <- read_tsv(file.path(ANN_DIR, "functional_modules_summary.tsv"), show_col_types=FALSE)

mod_matrix <- mod_df %>%
  select(contrast, module, mean_lfc) %>%
  pivot_wider(names_from=contrast, values_from=mean_lfc) %>%
  as.data.frame() %>% { rownames(.) <- .[["module"]]; .[,-1] } %>%
  as.matrix()

mod_n <- mod_df %>%
  select(contrast, module, n_DEG) %>%
  pivot_wider(names_from=contrast, values_from=n_DEG) %>%
  as.data.frame() %>% { rownames(.) <- .[["module"]]; .[,-1] } %>%
  as.matrix()

# Replace NA with 0
mod_matrix[is.na(mod_matrix)] <- 0
mod_n[is.na(mod_n)] <- 0

col_fun2 <- colorRamp2(c(-3, 0, 3), c("#2166AC","white","#D6604D"))

cell_fn <- function(j, i, x, y, width, height, fill) {
  n_val <- mod_n[i, j]
  if (n_val > 0) {
    grid.text(sprintf("%d", n_val), x, y, gp=gpar(fontsize=8, col="black"))
  }
}

ht2 <- Heatmap(mod_matrix,
               name="Mean log2FC",
               col=col_fun2,
               cell_fun=cell_fn,
               row_names_gp=gpar(fontsize=9),
               column_names_gp=gpar(fontsize=8),
               column_names_rot=30,
               column_title="Functional module responses across contrasts",
               heatmap_legend_param=list(title="Mean\nlog2FC"))

pdf(file.path(FIG_DIR, "Fig4B_module_heatmap.pdf"), width=12, height=7)
draw(ht2)
dev.off()
cat("Fig4B saved\n")

# ============================================================
# Fig 5: Mechanism model (SVG)
# ============================================================
cat("Fig 5: Mechanism SVG...\n")
svg_content <- '<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink"
     width="900" height="600" viewBox="0 0 900 600">
  <defs>
    <marker id="arrow" markerWidth="10" markerHeight="7" refX="10" refY="3.5" orient="auto">
      <polygon points="0 0, 10 3.5, 0 7" fill="#333"/>
    </marker>
    <marker id="arrow_red" markerWidth="10" markerHeight="7" refX="10" refY="3.5" orient="auto">
      <polygon points="0 0, 10 3.5, 0 7" fill="#D62728"/>
    </marker>
    <marker id="arrow_blue" markerWidth="10" markerHeight="7" refX="10" refY="3.5" orient="auto">
      <polygon points="0 0, 10 3.5, 0 7" fill="#1F77B4"/>
    </marker>
    <marker id="blunt" markerWidth="10" markerHeight="10" refX="10" refY="5" orient="auto">
      <line x1="10" y1="0" x2="10" y2="10" stroke="#555" stroke-width="2"/>
    </marker>
  </defs>

  <!-- Background -->
  <rect width="900" height="600" fill="#F8F9FA"/>

  <!-- Title -->
  <text x="450" y="35" text-anchor="middle" font-family="Arial" font-size="18" font-weight="bold" fill="#222">
    Proposed mechanisms of Ca2+ independent effects in coral under alkalinization
  </text>

  <!-- ========== Ca2+ Box ========== -->
  <rect x="370" y="70" width="160" height="55" rx="12" fill="#D62728" opacity="0.85"/>
  <text x="450" y="98" text-anchor="middle" font-family="Arial" font-size="15" font-weight="bold" fill="white">Ca2+ addition</text>
  <text x="450" y="116" text-anchor="middle" font-family="Arial" font-size="11" fill="#FFE0E0">(CaOH2 vs NaOH)</text>

  <!-- ========== CO2 Box ========== -->
  <rect x="50" y="70" width="160" height="55" rx="12" fill="#EE854A" opacity="0.85"/>
  <text x="130" y="98" text-anchor="middle" font-family="Arial" font-size="15" font-weight="bold" fill="white">CO2 acidification</text>
  <text x="130" y="116" text-anchor="middle" font-family="Arial" font-size="11" fill="#FFF0E0">(1,356 DEGs)</text>

  <!-- ========== pH Box ========== -->
  <rect x="690" y="70" width="160" height="55" rx="12" fill="#6ACC65" opacity="0.85"/>
  <text x="770" y="98" text-anchor="middle" font-family="Arial" font-size="15" font-weight="bold" fill="white">Alkalinization</text>
  <text x="770" y="116" text-anchor="middle" font-family="Arial" font-size="11" fill="#E0FFE0">(NaOH, pH only)</text>

  <!-- ========== Downstream modules ========== -->
  <!-- Ion transport -->
  <rect x="50" y="220" width="175" height="70" rx="8" fill="#AEC7E8" stroke="#1F77B4" stroke-width="1.5"/>
  <text x="138" y="248" text-anchor="middle" font-family="Arial" font-size="12" font-weight="bold" fill="#1F3A6E">Ion Transport /</text>
  <text x="138" y="266" text-anchor="middle" font-family="Arial" font-size="12" font-weight="bold" fill="#1F3A6E">Ca2+ Signaling</text>
  <text x="138" y="283" text-anchor="middle" font-family="Arial" font-size="10" fill="#444">calmodulin, pumps, channels</text>

  <!-- ECM -->
  <rect x="250" y="220" width="175" height="70" rx="8" fill="#FFBB78" stroke="#EE8A00" stroke-width="1.5"/>
  <text x="338" y="248" text-anchor="middle" font-family="Arial" font-size="12" font-weight="bold" fill="#5C3A00">ECM Remodeling</text>
  <text x="338" y="266" text-anchor="middle" font-family="Arial" font-size="10" fill="#444">collagen, MMP, fibrillin</text>
  <text x="338" y="283" text-anchor="middle" font-family="Arial" font-size="10" fill="#444">integrin, laminin</text>

  <!-- Calcification -->
  <rect x="450" y="220" width="175" height="70" rx="8" fill="#C5B0D5" stroke="#7B4F96" stroke-width="1.5"/>
  <text x="538" y="248" text-anchor="middle" font-family="Arial" font-size="12" font-weight="bold" fill="#3A1B5C">Calcification /</text>
  <text x="538" y="266" text-anchor="middle" font-family="Arial" font-size="12" font-weight="bold" fill="#3A1B5C">Biomineralization</text>
  <text x="538" y="283" text-anchor="middle" font-family="Arial" font-size="10" fill="#444">carbonic anhydrase, SAARP</text>

  <!-- Stress / Oxidative -->
  <rect x="650" y="220" width="200" height="70" rx="8" fill="#F7B6D2" stroke="#C43060" stroke-width="1.5"/>
  <text x="750" y="248" text-anchor="middle" font-family="Arial" font-size="12" font-weight="bold" fill="#5C0020">Stress Response /</text>
  <text x="750" y="266" text-anchor="middle" font-family="Arial" font-size="12" font-weight="bold" fill="#5C0020">Oxidative Stress</text>
  <text x="750" y="283" text-anchor="middle" font-family="Arial" font-size="10" fill="#444">HSP, catalase, glutathione</text>

  <!-- Arrows from Ca2+ -->
  <line x1="420" y1="125" x2="170" y2="220" stroke="#D62728" stroke-width="2" marker-end="url(#arrow_red)" stroke-dasharray="4,2"/>
  <line x1="440" y1="125" x2="345" y2="220" stroke="#D62728" stroke-width="2.5" marker-end="url(#arrow_red)"/>
  <line x1="460" y1="125" x2="525" y2="220" stroke="#D62728" stroke-width="2.5" marker-end="url(#arrow_red)"/>
  <line x1="480" y1="125" x2="720" y2="220" stroke="#D62728" stroke-width="2" marker-end="url(#arrow_red)" stroke-dasharray="4,2"/>

  <!-- CO2 arrows -->
  <line x1="200" y1="125" x2="170" y2="220" stroke="#EE854A" stroke-width="2" marker-end="url(#arrow)"/>
  <line x1="160" y1="125" x2="720" y2="220" stroke="#EE854A" stroke-width="1.5" marker-end="url(#arrow)" stroke-dasharray="3,2"/>

  <!-- pH arrows -->
  <line x1="720" y1="125" x2="750" y2="220" stroke="#6ACC65" stroke-width="2" marker-end="url(#arrow_blue)"/>
  <line x1="700" y1="125" x2="545" y2="220" stroke="#6ACC65" stroke-width="2" marker-end="url(#arrow_blue)" stroke-dasharray="4,2"/>

  <!-- ========== Outcome boxes ========== -->
  <rect x="150" y="380" width="260" height="80" rx="10" fill="#FFFFFF" stroke="#D62728" stroke-width="2"/>
  <text x="280" y="408" text-anchor="middle" font-family="Arial" font-size="13" font-weight="bold" fill="#D62728">Ca2+-Specific Response</text>
  <text x="280" y="428" text-anchor="middle" font-family="Arial" font-size="11" fill="#333">7,144 DEGs (CaOH2 vs NaOH)</text>
  <text x="280" y="446" text-anchor="middle" font-family="Arial" font-size="11" fill="#333">Only 126 shared with acid+Ca background</text>

  <rect x="490" y="380" width="260" height="80" rx="10" fill="#FFFFFF" stroke="#6ACC65" stroke-width="2"/>
  <text x="620" y="408" text-anchor="middle" font-family="Arial" font-size="13" font-weight="bold" fill="#2A7A2A">Alkalinization Response</text>
  <text x="620" y="428" text-anchor="middle" font-family="Arial" font-size="11" fill="#333">7,476 DEGs (NaOH vs Ctrl)</text>
  <text x="620" y="446" text-anchor="middle" font-family="Arial" font-size="11" fill="#333">pH elevation dominant driver</text>

  <!-- Arrows to outcomes -->
  <line x1="338" y1="290" x2="290" y2="380" stroke="#888" stroke-width="1.5" marker-end="url(#arrow)"/>
  <line x1="138" y1="290" x2="230" y2="380" stroke="#888" stroke-width="1.5" marker-end="url(#arrow)"/>
  <line x1="538" y1="290" x2="560" y2="380" stroke="#888" stroke-width="1.5" marker-end="url(#arrow)"/>
  <line x1="750" y1="290" x2="670" y2="380" stroke="#888" stroke-width="1.5" marker-end="url(#arrow)"/>

  <!-- ========== Key finding box ========== -->
  <rect x="120" y="500" width="660" height="70" rx="10" fill="#FFF9C4" stroke="#F0A000" stroke-width="2"/>
  <text x="450" y="527" text-anchor="middle" font-family="Arial" font-size="13" font-weight="bold" fill="#6B4000">
    Key Finding: Ca2+ exerts independent biological effects beyond pH elevation alone
  </text>
  <text x="450" y="548" text-anchor="middle" font-family="Arial" font-size="11" fill="#555">
    ECM remodeling and calcification pathways specifically activated by Ca2+,
  </text>
  <text x="450" y="565" text-anchor="middle" font-family="Arial" font-size="11" fill="#555">
    partially suppressed under CO2 acidification context (126 vs 7,144 DEGs)
  </text>

  <!-- Legend -->
  <line x1="50" y1="540" x2="90" y2="540" stroke="#D62728" stroke-width="2.5"/>
  <text x="95" y="544" font-family="Arial" font-size="10" fill="#333">Ca2+ effect</text>
  <line x1="50" y1="558" x2="90" y2="558" stroke="#EE854A" stroke-width="2" stroke-dasharray="4,2"/>
  <text x="95" y="562" font-family="Arial" font-size="10" fill="#333">Acidification</text>
</svg>'

writeLines(svg_content, file.path(FIG_DIR, "Fig5_mechanism_model.svg"))
cat("Fig5 SVG saved\n")

cat("\n=== All figures saved to", FIG_DIR, "===\n")
