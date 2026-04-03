#!/usr/bin/env Rscript
# ============================================================
# STEP 2-5: Enrichment Analysis + Ca2+ gene sets + Functional modules
# ============================================================
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(enrichplot)
  library(GO.db)
  library(ggplot2)
  library(ggrepel)
  library(DESeq2)
  library(dplyr)
  library(tidyr)
  library(readr)
})

BASE    <- "/mnt/e/reanalysis_host_symbiont"
HOST_DIR <- file.path(BASE, "05_deseq2/host")
ANN_DIR  <- file.path(BASE, "07_annotation")
OUT_ENR  <- file.path(ANN_DIR, "enrichment")
dir.create(OUT_ENR, showWarnings=FALSE, recursive=TRUE)

cat("=== Loading data ===\n")

# --- Load DESeq2 results ---
load_res <- function(fname) {
  df <- read.csv(file.path(HOST_DIR, fname), row.names=1)
  df$gene_id <- rownames(df)
  df
}
res_co2     <- load_res("CO2_vs_Ctrl.csv")
res_naoh    <- load_res("Alk_NaOH_vs_Ctrl.csv")
res_caoh2   <- load_res("Alk_CaOH2_vs_Ctrl.csv")
res_ca_vs_naoh  <- load_res("Alk_CaOH2_vs_Alk_NaOH.csv")
res_co2ca_vs_co2naoh <- load_res("CO2Alk_CaOH2_vs_CO2Alk_NaOH.csv")
res_co2naoh_ctrl <- load_res("CO2Alk_NaOH_vs_Ctrl.csv")
res_co2caoh2_ctrl <- load_res("CO2Alk_CaOH2_vs_Ctrl.csv")

# --- Load annotation ---
ann <- read_tsv(file.path(ANN_DIR, "host_annotation_full.tsv"),
                col_types=cols(.default="c"), show_col_types=FALSE)

# Build TERM2GENE for GO BP
term2gene_bp <- ann %>%
  filter(GO_BP != "-") %>%
  separate_rows(GO_BP, sep=";") %>%
  filter(grepl("^GO:", GO_BP)) %>%
  select(GOTERM=GO_BP, GENE=transcript_id) %>%
  distinct()

term2gene_mf <- ann %>%
  filter(GO_MF != "-") %>%
  separate_rows(GO_MF, sep=";") %>%
  filter(grepl("^GO:", GO_MF)) %>%
  select(GOTERM=GO_MF, GENE=transcript_id) %>%
  distinct()

# GO term descriptions
go_terms <- as.list(GOTERM)
go_desc <- data.frame(
  GOTERM = names(go_terms),
  Description = sapply(go_terms, Term),
  Ontology = sapply(go_terms, Ontology),
  stringsAsFactors=FALSE
)

cat(sprintf("BP terms: %d, MF terms: %d\n",
    n_distinct(term2gene_bp$GOTERM), n_distinct(term2gene_mf$GOTERM)))

# Background gene universe
universe <- ann$transcript_id

# ============================================================
# Function: run enrichment and save
# ============================================================
run_enrich <- function(res, contrast_name, lfc_cut=1, padj_cut=0.05) {
  sig <- res %>% filter(!is.na(padj), padj < padj_cut, abs(log2FoldChange) >= lfc_cut)
  up  <- sig %>% filter(log2FoldChange > 0) %>% pull(gene_id)
  dn  <- sig %>% filter(log2FoldChange < 0) %>% pull(gene_id)
  cat(sprintf("[%s] UP=%d, DOWN=%d\n", contrast_name, length(up), length(dn)))

  results <- list()
  for (direction in c("UP","DOWN")) {
    genes <- if (direction=="UP") up else dn
    if (length(genes) < 5) { cat(sprintf("  %s: too few genes (%d)\n", direction, length(genes))); next }

    # GO BP enrichment
    enr_bp <- enricher(genes, TERM2GENE=term2gene_bp, universe=universe,
                       pAdjustMethod="BH", pvalueCutoff=0.05, qvalueCutoff=0.2,
                       minGSSize=5, maxGSSize=500)
    if (!is.null(enr_bp) && nrow(enr_bp@result) > 0) {
      r <- enr_bp@result %>% left_join(go_desc[go_desc$Ontology=="BP",], by=c("ID"="GOTERM"))
      write_tsv(r, file.path(OUT_ENR, sprintf("%s_%s_GO_BP.tsv", contrast_name, direction)))
      results[[paste0(direction,"_BP")]] <- r
    }

    # GO MF enrichment
    enr_mf <- enricher(genes, TERM2GENE=term2gene_mf, universe=universe,
                       pAdjustMethod="BH", pvalueCutoff=0.05, qvalueCutoff=0.2,
                       minGSSize=5, maxGSSize=500)
    if (!is.null(enr_mf) && nrow(enr_mf@result) > 0) {
      r <- enr_mf@result %>% left_join(go_desc[go_desc$Ontology=="MF",], by=c("ID"="GOTERM"))
      write_tsv(r, file.path(OUT_ENR, sprintf("%s_%s_GO_MF.tsv", contrast_name, direction)))
      results[[paste0(direction,"_MF")]] <- r
    }
  }
  results
}

# ============================================================
# STEP 3: Ca2+ specific gene sets
# ============================================================
cat("\n=== STEP 3: Ca2+ specific genes ===\n")

DEG_cut <- function(res, lfc=1, padj=0.05) {
  res %>% filter(!is.na(.data$padj), .data$padj < padj, abs(log2FoldChange) >= lfc) %>%
    mutate(direction = ifelse(log2FoldChange > 0, "UP", "DOWN"))
}

degs_ca_naoh     <- res_ca_vs_naoh    %>% filter(!is.na(padj), padj<0.05, abs(log2FoldChange)>=1) %>%
  mutate(direction=ifelse(log2FoldChange>0,"UP","DOWN"), gene_id=rownames(.))
degs_co2ca_naoh  <- res_co2ca_vs_co2naoh %>% filter(!is.na(padj), padj<0.05, abs(log2FoldChange)>=1) %>%
  mutate(direction=ifelse(log2FoldChange>0,"UP","DOWN"), gene_id=rownames(.))

# Ca-specific = in Alk_CaOH2 vs NaOH, NOT in CO2+CaOH2 vs CO2+NaOH
ca_up_only   <- setdiff(degs_ca_naoh %>% filter(direction=="UP") %>% pull(gene_id),
                         degs_co2ca_naoh %>% filter(direction=="UP") %>% pull(gene_id))
ca_down_only <- setdiff(degs_ca_naoh %>% filter(direction=="DOWN") %>% pull(gene_id),
                         degs_co2ca_naoh %>% filter(direction=="DOWN") %>% pull(gene_id))
ca_shared_up <- intersect(degs_ca_naoh %>% filter(direction=="UP") %>% pull(gene_id),
                           degs_co2ca_naoh %>% filter(direction=="UP") %>% pull(gene_id))
ca_shared_dn <- intersect(degs_ca_naoh %>% filter(direction=="DOWN") %>% pull(gene_id),
                           degs_co2ca_naoh %>% filter(direction=="DOWN") %>% pull(gene_id))

cat(sprintf("Ca-specific UP (no acidification): %d\n", length(ca_up_only)))
cat(sprintf("Ca-specific DOWN (no acidification): %d\n", length(ca_down_only)))
cat(sprintf("Ca UP shared with acidification background: %d\n", length(ca_shared_up)))
cat(sprintf("Ca DOWN shared with acidification background: %d\n", length(ca_shared_dn)))

# Save gene set table
make_gene_set_df <- function(ids, set_name) {
  if (length(ids) == 0) return(data.frame(gene_id=character(0), set=character(0), stringsAsFactors=FALSE))
  data.frame(gene_id=ids, set=set_name, stringsAsFactors=FALSE)
}
ca_gene_sets <- bind_rows(
  make_gene_set_df(ca_up_only,   "Ca_specific_UP"),
  make_gene_set_df(ca_down_only, "Ca_specific_DOWN"),
  make_gene_set_df(ca_shared_up, "Ca_shared_UP"),
  make_gene_set_df(ca_shared_dn, "Ca_shared_DOWN")
) %>% left_join(ann %>% select(gene_id=transcript_id, product, swissprot_hit, sp_desc), by="gene_id")

write_tsv(ca_gene_sets, file.path(ANN_DIR, "ca_specific_gene_sets.tsv"))

# UpSet data
upset_data <- data.frame(
  gene_id = unique(c(degs_ca_naoh$gene_id, degs_co2ca_naoh$gene_id))
) %>%
  mutate(
    Ca_NaOH    = as.integer(gene_id %in% degs_ca_naoh$gene_id),
    Acid_Ca    = as.integer(gene_id %in% degs_co2ca_naoh$gene_id)
  )
write_tsv(upset_data, file.path(ANN_DIR, "ca_upset_data.tsv"))

# ============================================================
# STEP 4: Functional modules
# ============================================================
cat("\n=== STEP 4: Functional modules ===\n")

modules <- list(
  "Ion_transport_Ca_signaling" = c(
    "calcium", "ion transport", "channel", "ATPase", "pump", "transporter",
    "calmodulin", "calcineurin", "STIM", "ORAI", "cation", "voltage-gated"
  ),
  "ECM_remodeling" = c(
    "collagen", "fibronectin", "laminin", "integrin", "matrix metalloproteinase",
    "MMP", "ECM", "extracellular matrix", "tenascin", "fibrillin", "elastin",
    "proteoglycan", "heparan", "aggrecan"
  ),
  "Calcification_skeleton" = c(
    "carbonic anhydrase", "skeleton", "calcification", "biomineralization",
    "secreted acidic", "SAARP", "coral acid-rich", "CARPs", "aragonite",
    "calcite", "calcium carbonate", "shell", "spicule"
  ),
  "pH_regulation" = c(
    "carbonic anhydrase", "v-type ATPase", "vacuolar ATPase", "proton pump",
    "bicarbonate", "acid-base", "pH", "H\\+", "solute carrier"
  ),
  "Oxidative_stress" = c(
    "superoxide dismutase", "catalase", "peroxidase", "glutathione",
    "reactive oxygen", "ROS", "antioxidant", "thioredoxin", "heat shock",
    "HSP", "chaperone", "oxidoreductase"
  ),
  "Apoptosis_stress_response" = c(
    "apoptosis", "caspase", "Bcl-2", "cytochrome c", "p53", "BAX",
    "tumor necrosis", "NF-kB", "JNK", "MAPK", "stress response",
    "unfolded protein", "ER stress", "autophagy"
  ),
  "Immune_innate_immunity" = c(
    "innate immunity", "toll-like", "TLR", "NLR", "lectin", "complement",
    "immunoglobulin", "defensin", "antimicrobial", "interferon", "cytokine"
  ),
  "Lipid_metabolism" = c(
    "lipase", "fatty acid", "phospholipid", "sphingolipid", "lipid metabolism",
    "steroid", "ceramide", "triglyceride", "cholesterol"
  )
)

calc_module_stats <- function(res, contrast_name) {
  sig <- res %>% filter(!is.na(padj), padj < 0.05, abs(log2FoldChange) >= 1)
  ann_sig <- sig %>% left_join(ann %>% select(gene_id=transcript_id, product, sp_desc), by="gene_id") %>%
    mutate(desc = tolower(paste(product, sp_desc, sep=" ")))

  rows <- lapply(names(modules), function(mod) {
    keywords <- modules[[mod]]
    pattern <- paste(keywords, collapse="|")
    hits <- ann_sig %>% filter(grepl(pattern, desc, ignore.case=TRUE))
    data.frame(
      contrast = contrast_name,
      module   = mod,
      n_DEG    = nrow(hits),
      n_up     = sum(hits$log2FoldChange > 0),
      n_down   = sum(hits$log2FoldChange < 0),
      mean_lfc = if(nrow(hits)>0) mean(hits$log2FoldChange, na.rm=TRUE) else NA,
      stringsAsFactors=FALSE
    )
  })
  bind_rows(rows)
}

module_results <- bind_rows(
  calc_module_stats(res_co2,           "CO2_vs_Ctrl"),
  calc_module_stats(res_naoh,          "Alk_NaOH_vs_Ctrl"),
  calc_module_stats(res_caoh2,         "Alk_CaOH2_vs_Ctrl"),
  calc_module_stats(res_ca_vs_naoh,    "Alk_CaOH2_vs_Alk_NaOH"),
  calc_module_stats(res_co2ca_vs_co2naoh, "CO2Alk_CaOH2_vs_CO2Alk_NaOH"),
  calc_module_stats(res_co2naoh_ctrl,  "CO2Alk_NaOH_vs_Ctrl"),
  calc_module_stats(res_co2caoh2_ctrl, "CO2Alk_CaOH2_vs_Ctrl")
)

write_tsv(module_results, file.path(ANN_DIR, "functional_modules_summary.tsv"))
cat("Functional modules summary saved.\n")

# ============================================================
# Run enrichment for 4 key contrasts
# ============================================================
cat("\n=== Running GO enrichment ===\n")
enr_ca_naoh    <- run_enrich(res_ca_vs_naoh,     "Alk_CaOH2_vs_Alk_NaOH")
enr_co2ca_naoh <- run_enrich(res_co2ca_vs_co2naoh,"CO2Alk_CaOH2_vs_CO2Alk_NaOH")
enr_co2        <- run_enrich(res_co2,             "CO2_vs_Ctrl")
enr_naoh       <- run_enrich(res_naoh,            "Alk_NaOH_vs_Ctrl")

# Merge key enrichment files for Ca
for (f in c("Alk_CaOH2_vs_Alk_NaOH_UP_GO_BP.tsv",
            "Alk_CaOH2_vs_Alk_NaOH_DOWN_GO_BP.tsv")) {
  fp <- file.path(OUT_ENR, f)
  if (file.exists(fp)) {
    cat(sprintf("  %s: %d terms\n", f, nrow(read_tsv(fp, show_col_types=FALSE))))
  }
}

# Save Ca vs NaOH enrichment summary
if (length(enr_ca_naoh) > 0) {
  top_terms <- bind_rows(lapply(names(enr_ca_naoh), function(n) {
    df <- enr_ca_naoh[[n]]
    if (!is.null(df) && nrow(df) > 0) {
      df %>% slice_min(p.adjust, n=10) %>%
        mutate(direction=n)
    }
  }))
  write_tsv(top_terms, file.path(OUT_ENR, "Ca_specific_GO.tsv"))
  cat(sprintf("Ca GO enrichment: %d top terms saved\n", nrow(top_terms)))
}

if (length(enr_co2ca_naoh) > 0) {
  top_terms2 <- bind_rows(lapply(names(enr_co2ca_naoh), function(n) {
    df <- enr_co2ca_naoh[[n]]
    if (!is.null(df) && nrow(df) > 0) {
      df %>% slice_min(p.adjust, n=10) %>% mutate(direction=n)
    }
  }))
  write_tsv(top_terms2, file.path(OUT_ENR, "Acid_Ca_GO.tsv"))
}

cat("\n=== STEP 2-4 complete ===\n")
