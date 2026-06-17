# ══════════════════════════════════════════════════════════════════════════════
# 16S MICROBIOME PIPELINE
# Taxonomy: SILVA v138.2
# Analysis: Composition plots + Abundance tables + DESeq2 | (Order, Genus and Family))
# ══════════════════════════════════════════════════════════════════════════════

# ── 0. Setup ─────────────────────────────────────────────
# Load libraries 
library(dada2)
library(phyloseq)
library(ggplot2)
library(dplyr)
library(readxl)
library(stringr)
library(tidyr)
library(DESeq2)
library(writexl)

# Global settings
multithread <- TRUE


# ── 1. Paths and input files ─────────────────────────────
setwd("/home/daniel/Escritorio/Workbench/corales")
path <- "/home/daniel/Escritorio/Workbench/corales/ViafaraV3V4"
silva_trainset <- "/home/daniel/Escritorio/Workbench/databases/silva_nr99_v138.2_toGenus_trainset.fa.gz"
out_results_table <- "/home/daniel/Escritorio/Workbench/corales/results_taxa_16S.txt"
filtPath <- "/home/daniel/Escritorio/Workbench/corales/tmp"

# ── 2. Load and organise FASTQ files ─────────────────────
# List all forward (R1) and reverse (R2) reads and pair them by sample name
include_failed <- FALSE  # if FALSE, excludes weak/failed samples from analysis

allF <- list.files(path, pattern = "_R1_001\\.fastq\\.gz$", full.names = TRUE, recursive = TRUE)
allR <- list.files(path, pattern = "_R2_001\\.fastq\\.gz$", full.names = TRUE, recursive = TRUE)
df <- data.frame(sample = sub("_R1_001.fastq.gz$", "", basename(allF)), F = allF, R = allR)
df <- df[order(df$sample), ]
df
if (!include_failed) {df <- df[!grepl("weak_failed", df$F) & !grepl("weak_failed", df$R), ]}

fnFs <- df$F
fnFs
fnRs <- df$R
fnRs
sample.names <- df$sample


# ── 3. Quality check (raw reads) ────────────────────
plotQualityProfile(fnFs[1:9]) + ggtitle("Raw reads — Forward (R1)")
plotQualityProfile(fnRs[1:9]) + ggtitle("Raw reads — Reverse (R2)")


# ── 4. Filtering and trimming ──────────────────────────── (~1 min)
filtFs <- file.path(filtPath, paste0(sample.names, "_F_filt.fastq.gz"))
filtRs <- file.path(filtPath, paste0(sample.names, "_R_filt.fastq.gz"))
names(filtFs) <- sample.names
names(filtRs) <- sample.names

out <- filterAndTrim(
  fnFs, filtFs,
  fnRs, filtRs,
  truncLen = c(280, 280),
  maxN = 0,
  maxEE = c(2, 2),
  rm.phix = TRUE,
  trimLeft = c(17, 21),
  compress = TRUE,
  multithread = multithread
)


# ── 5. ASV inference (DADA2) ───────────────────────────── (~16 minutes)
# Converts raw sequencing reads into real biological sequences (ASVs) using DADA2 
errF <- learnErrors(filtFs, multithread = TRUE)
errR <- learnErrors(filtRs, multithread = TRUE)

dadaFs <- dada(filtFs, err = errF, multithread = TRUE)
dadaRs <- dada(filtRs, err = errR, multithread = TRUE)

mergers <- mergePairs(dadaFs, filtFs, dadaRs, filtRs, verbose = TRUE)
seqtab  <- makeSequenceTable(mergers)
if (nrow(seqtab) == length(sample.names)) rownames(seqtab) <- sample.names


# ── 6. Quality check (filtered reads) ───────────────
plotQualityProfile(filtFs[1:9]) + ggtitle("Filtered reads — Forward (R1)")
plotQualityProfile(filtRs[1:9]) + ggtitle("Filtered reads — Reverse (R2)")


# ── 7. Chimera removal and taxonomy assignment against SILVA v138.2 ────────── (~10 minutes)
# Remove chimeras
seqtab.nochim <- removeBimeraDenovo(seqtab, method = "consensus",
                                    multithread = TRUE, verbose = TRUE)
if (nrow(seqtab.nochim) == length(sample.names))
  rownames(seqtab.nochim) <- sample.names

# Assign taxonomy
taxa <- assignTaxonomy(seqtab.nochim, silva_trainset, multithread = TRUE)
table(taxa[,1])
write.table(taxa, file = out_results_table, sep = "\t", quote = FALSE, col.names = NA)

# Export TSV
write.table(taxa,
            file = out_results_table,
            sep = "\t",
            quote = FALSE,
            col.names = NA)

# Export XLSX
taxa_df <- as.data.frame(taxa)
taxa_df <- cbind(Sequence = rownames(taxa_df), taxa_df)
rownames(taxa_df) <- NULL
write_xlsx(taxa_df,
           path = sub("\\.txt$", ".xlsx", out_results_table))


# ── 8. Metadata integration ──────────────────────────────
meta <- read_excel("Metadatos_16S_leptogorgia.xlsx")
colnames(meta) <- make.names(colnames(meta))
meta$Muestra <- as.character(meta$Muestra)

match_index <- sapply(sample.names, function(s) {
  which(startsWith(s, meta$Muestra))
})
match_index <- unlist(match_index)
meta_matched <- meta[match_index, ]

meta_matched$Treatment <- factor(
  case_when(
    tolower(meta_matched$Estado.de.salud) == "malo"       ~ "Poor",
    tolower(meta_matched$Estado.de.salud) == "intermedio" ~ "Intermediate",
    tolower(meta_matched$Estado.de.salud) == "bueno"      ~ "Healthy"
  ),
  levels = c("Poor", "Intermediate", "Healthy")
)

meta_matched <- as.data.frame(meta_matched)
rownames(meta_matched) <- sample.names

samdf <- meta_matched[, c("Treatment", "Zona", "Especie", 
                          "Replica", "Profundidad", "Temperatura")]
rownames(samdf) <- sample.names
rownames(seqtab.nochim) <- sample.names


# ── 9. Build phyloseq object ─────────────────────────────
# Object that integrates ASV abundance, taxonomic assignments and sample metadata 
taxa <- taxa[colnames(seqtab.nochim), ]
taxa_mat <- as.matrix(taxa)
tax_tab <- tax_table(taxa_mat)

physeq <- phyloseq(
  otu_table(seqtab.nochim, taxa_are_rows = FALSE),
  tax_tab,
  sample_data(samdf)
)
physeq <- subset_taxa(physeq, Kingdom %in% c("Bacteria", "Archaea"))
physeq <- subset_taxa(physeq, Order != "Chloroplast" | is.na(Order))
physeq <- subset_taxa(physeq, Family != "Mitochondria" | is.na(Family))

taxa_filtered <- as.data.frame(tax_table(physeq))
taxa_filtered <- cbind(Sequence = rownames(taxa_filtered), taxa_filtered)
write_xlsx(taxa_filtered, "results_taxa_16S_filtered.xlsx")


# ── 10. Sample size table ─────────────────────────────────────────────────────
df_n <- sample_data(physeq) %>%
  as.data.frame() %>%
  group_by(Especie, Zona, Treatment) %>%
  summarise(n = n(), .groups = "drop") %>%
  arrange(Especie, Zona, Treatment)

print(df_n)
write.csv(df_n, "sample_sizes_16S.csv", row.names = FALSE)


# ── 11. Plot functions ────────────────────────────────────
plot_order <- function(ps, title_suffix = "") {
  ps_order <- tax_glom(ps, taxrank = "Order")
  ps_order_rel <- transform_sample_counts(ps_order, function(x) 100 * x / sum(x))
  mean_ab_order <- taxa_sums(ps_order_rel) / nsamples(ps_order_rel)
  ps_order_top <- prune_taxa(mean_ab_order > 1, ps_order_rel)

  df_bar <- psmelt(ps_order_top) %>%
    mutate(
      Order = str_wrap(Order, 25),
      Treatment = factor(Treatment, levels = c("Poor", "Intermediate", "Healthy"))
    ) %>%
    group_by(Treatment, Order) %>%
    summarise(Abundance = mean(Abundance), .groups = "drop") %>%
    group_by(Treatment) %>%
    mutate(Abundance = 100 * Abundance / sum(Abundance)) %>%
    ungroup()

  order_order_levels <- df_bar %>%
    group_by(Order) %>%
    summarise(mean_ab = mean(Abundance)) %>%
    arrange(desc(mean_ab)) %>%
    pull(Order)

  df_bar$Order <- factor(df_bar$Order, levels = order_order_levels)

  ggplot(df_bar, aes(x = Treatment, y = Abundance, fill = Order)) +
    geom_bar(stat = "identity", position = "stack") +
    labs(y = "Relative Abundance (%)", x = "Health status",
         title = title_suffix, fill = "Order (> 1% Abundance)") +
    coord_cartesian(ylim = c(0, 100)) +
    theme_bw(base_size = 12) +
    theme(plot.title = element_text(size = 12, hjust = 0.5),
          axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "right", legend.text = element_text(size = 8),
          legend.key.size = unit(0.4, "cm"), plot.margin = margin(10, 10, 10, 10)) +
    guides(fill = guide_legend(ncol = 1, title.position = "top"))
}

plot_genus <- function(ps, title_suffix = "") {
  ps_genus <- tax_glom(ps, taxrank = "Genus")
  ps_genus_rel <- transform_sample_counts(ps_genus, function(x) 100 * x / sum(x))
  mean_ab_genus <- taxa_sums(ps_genus_rel) / nsamples(ps_genus_rel)
  ps_genus_top <- prune_taxa(mean_ab_genus > 1, ps_genus_rel)

  df_bar <- psmelt(ps_genus_top) %>%
    mutate(
      Genus = str_wrap(Genus, 25),
      Treatment = factor(Treatment, levels = c("Poor", "Intermediate", "Healthy"))
    ) %>%
    group_by(Treatment, Genus) %>%
    summarise(Abundance = mean(Abundance), .groups = "drop") %>%
    group_by(Treatment) %>%
    mutate(Abundance = 100 * Abundance / sum(Abundance)) %>%
    ungroup()

  genus_order <- df_bar %>%
    group_by(Genus) %>%
    summarise(mean_ab = mean(Abundance)) %>%
    arrange(desc(mean_ab)) %>%
    pull(Genus)

  df_bar$Genus <- factor(df_bar$Genus, levels = genus_order)

  ggplot(df_bar, aes(x = Treatment, y = Abundance, fill = Genus)) +
    geom_bar(stat = "identity", position = "stack") +
    labs(y = "Relative Abundance (%)", x = "Health status",
         title = title_suffix, fill = "Genus (> 1% Abundance)") +
    coord_cartesian(ylim = c(0, 100)) +
    theme_bw(base_size = 12) +
    theme(plot.title = element_text(size = 12, hjust = 0.5),
          axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "right", legend.text = element_text(size = 8),
          legend.key.size = unit(0.4, "cm"), plot.margin = margin(10, 10, 10, 10)) +
    guides(fill = guide_legend(ncol = 1, title.position = "top"))
}

plot_family <- function(ps, title_suffix = "") {
  ps_family <- tax_glom(ps, taxrank = "Family")
  ps_family_rel <- transform_sample_counts(ps_family, function(x) 100 * x / sum(x))
  mean_ab_family <- taxa_sums(ps_family_rel) / nsamples(ps_family_rel)
  ps_family_top <- prune_taxa(mean_ab_family > 1, ps_family_rel)

  df_bar <- psmelt(ps_family_top) %>%
    mutate(
      Family = str_wrap(Family, 25),
      Treatment = factor(Treatment, levels = c("Poor", "Intermediate", "Healthy"))
    ) %>%
    group_by(Treatment, Family) %>%
    summarise(Abundance = mean(Abundance), .groups = "drop") %>%
    group_by(Treatment) %>%
    mutate(Abundance = 100 * Abundance / sum(Abundance)) %>%
    ungroup()

  family_order <- df_bar %>%
    group_by(Family) %>%
    summarise(mean_ab = mean(Abundance)) %>%
    arrange(desc(mean_ab)) %>%
    pull(Family)

  df_bar$Family <- factor(df_bar$Family, levels = family_order)

  ggplot(df_bar, aes(x = Treatment, y = Abundance, fill = Family)) +
    geom_bar(stat = "identity", position = "stack") +
    labs(y = "Relative Abundance (%)", x = "Health status",
         title = title_suffix, fill = "Family (> 1% Abundance)") +
    coord_cartesian(ylim = c(0, 100)) +
    theme_bw(base_size = 12) +
    theme(plot.title = element_text(size = 12, hjust = 0.5),
          axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "right", legend.text = element_text(size = 8),
          legend.key.size = unit(0.4, "cm"), plot.margin = margin(10, 10, 10, 10)) +
    guides(fill = guide_legend(ncol = 1, title.position = "top"))
}


# ── 12. DESeq2 functions ──────────────────────────────────
run_deseq2 <- function(ps, contrast, taxrank) {
  ps_agg <- tax_glom(ps, taxrank = taxrank)
  otu <- round(otu_table(ps_agg))
  otu_table(ps_agg) <- otu_table(otu, taxa_are_rows = FALSE)

  treatment_vals <- as.character(sample_data(ps_agg)$Treatment)
  sample_data(ps_agg)$Treatment <- factor(treatment_vals, levels = unique(treatment_vals))

  dds <- phyloseq_to_deseq2(ps_agg, ~ Treatment)
  dds <- estimateSizeFactors(dds, type = "poscounts")
  dds <- DESeq(dds, fitType = "parametric", test = "Wald", quiet = TRUE)

  # p-values adjusted using Benjamini-Hochberg (FDR control)
  res <- results(dds, contrast = contrast, pAdjustMethod = "BH")
  res_df <- as.data.frame(res)
  tax <- as.data.frame(tax_table(ps_agg))
  res_df <- cbind(res_df, tax[rownames(res_df), ])
  res_df$Sequence <- rownames(res_df)
  rownames(res_df) <- NULL

  res_df %>%
    filter(!is.na(pvalue)) %>%
    mutate(
      significance = case_when(
        padj < 0.05   ~ "FDR < 0.05",
        padj < 0.10   ~ "FDR < 0.10",
        padj < 0.20   ~ "FDR < 0.20",
        pvalue < 0.05 ~ "p < 0.05",
        TRUE          ~ "ns"
      ),
      direction = ifelse(log2FoldChange > 0,
                         "Enriched (numerator)", "Enriched (denominator)")
    ) %>%
    arrange(pvalue)
}

print_cascade <- function(res_df, label, taxrank) {
  cat("\n══════════════════════════════════\n")
  cat(label, "\n")
  cat("══════════════════════════════════\n")

  cols <- c(taxrank, "log2FoldChange", "pvalue", "padj", "significance")

  print_tier <- function(df, tier_label) {
    cat("\n──", tier_label, "──\n")
    if (nrow(df) > 0) {
      rownames(df) <- make.unique(as.character(df[[taxrank]]))
      print(df[, cols])
    } else {
      cat("  (none)\n")
    }
  }

  print_tier(res_df %>% filter(pvalue < 0.05),                    "p < 0.05 (uncorrected)")
  print_tier(res_df %>% filter(padj < 0.05),                      "FDR < 0.05")
  print_tier(res_df %>% filter(padj >= 0.05 & padj < 0.10),       "FDR < 0.10")
  print_tier(res_df %>% filter(padj >= 0.10 & padj < 0.20),       "FDR < 0.20")
}

plot_deseq2 <- function(res_df, title, taxrank, numerator, denominator,
                        min_tier = "p < 0.05 (uncorrected)") {

  num_label <- numerator
  den_label <- denominator

  tiers_to_show <- switch(min_tier,
    "FDR < 0.05"             = c("FDR < 0.05"),
    "FDR < 0.10"             = c("FDR < 0.05", "FDR < 0.10"),
    "FDR < 0.20"             = c("FDR < 0.05", "FDR < 0.10", "FDR < 0.20"),
    "p < 0.05 (uncorrected)" = c("FDR < 0.05", "FDR < 0.10", "FDR < 0.20", "p < 0.05")
  )

  plot_df <- res_df %>%
    filter(significance %in% tiers_to_show) %>%
    mutate(direction = case_when(
      direction == "Enriched (numerator)"   ~ paste0("Enriched (", num_label, ")"),
      direction == "Enriched (denominator)" ~ paste0("Enriched (", den_label, ")"),
      TRUE ~ direction
    ))

  if (nrow(plot_df) == 0) { message("No taxa to plot for: ", title); return(NULL) }

  plot_df$label <- plot_df[[taxrank]]
  plot_df$label <- ifelse(is.na(plot_df$label) | plot_df$label == "",
                          paste0("Unknown_", seq_len(nrow(plot_df))), plot_df$label)
  plot_df$significance <- factor(plot_df$significance,
    levels = c("FDR < 0.05", "FDR < 0.10", "FDR < 0.20", "p < 0.05"))

  fill_values <- c("#e05c5c", "#5c8de0")
  names(fill_values) <- c(paste0("Enriched (", num_label, ")"),
                          paste0("Enriched (", den_label, ")"))

  ggplot(plot_df, aes(x = log2FoldChange, y = reorder(label, log2FoldChange),
                      fill = direction, alpha = significance)) +
    geom_bar(stat = "identity") +
    geom_vline(xintercept = 0, linewidth = 0.4, linetype = "dashed") +
    scale_fill_manual(values = fill_values) +
    scale_alpha_manual(values = c("FDR < 0.05" = 1.00, "FDR < 0.10" = 0.75,
                                  "FDR < 0.20" = 0.50, "p < 0.05"   = 0.30)) +
    labs(title = title, x = "log2 Fold Change", y = taxrank,
         fill = NULL, alpha = "Significance") +
    theme_bw(base_size = 12) +
    theme(plot.title = element_text(hjust = 0.5, size = 12),
          legend.position = "bottom", legend.box = "vertical",
          axis.text.y = element_text(size = 9)) +
    guides(fill = guide_legend(order = 1), alpha = guide_legend(order = 2))
}

export_deseq2 <- function(res_df, numerator, denominator) {
  num_label <- numerator
  den_label <- denominator

  res_df %>%
    mutate(direction = ifelse(log2FoldChange > 0,
                              paste0("Enriched (", num_label, ")"),
                              paste0("Enriched (", den_label, ")"))) %>%
    arrange(pvalue) %>%
    select(Kingdom, Phylum, Class, Order, Family, Genus,
           pvalue, padj, significance, direction,
           log2FoldChange, lfcSE, stat, baseMean, Sequence)
}


# ── 13. Analysis by Zone and Species ─────────────────────
zones   <- c("Los Gigantes", "Santa Úrsula", "Gran Canaria 1", "Gran Canaria 2")
species <- c("Leptogorgia viminalis", "Leptogorgia ruberrima")

zone_short <- c("Los Gigantes"      = "los_gigantes",
                "Santa Úrsula" = "santa_ursula",
                "Gran Canaria 1"    = "gran_canaria_1",
                "Gran Canaria 2"    = "gran_canaria_2")
species_short <- c("Leptogorgia viminalis" = "viminalis",
                   "Leptogorgia ruberrima" = "ruberrima")

comparisons <- list(
  Poor_vs_Healthy       = c("Treatment", "Poor", "Healthy"),
  Poor_vs_Intermediate  = c("Treatment", "Poor", "Intermediate"),
  Intermediate_vs_Healthy = c("Treatment", "Intermediate", "Healthy")
)

# ── 13a. Composition plots ───────────────────────────────
# Bar charts at Order, Genus and Family level

for (zone in zones) {
  for (sp in species) {

    zone_id <- zone_short[zone]
    sp_id   <- species_short[sp]
    prefix  <- paste0(zone_id, "_", sp_id)

    cat("\n\n════════════════════════════════════════\n")
    cat(sp, "—", zone, "\n")
    cat("════════════════════════════════════════\n")

    ps_sub <- subset_samples(physeq, Zona == zone & Especie == sp)
    ps_sub <- subset_samples(ps_sub, !is.na(Treatment))

    if (nsamples(ps_sub) == 0) {
      cat("  Skipping: no samples\n")
      next
    }

    p_ord <- plot_order(ps_sub, paste0("Order composition ", sp, " - ", zone))
    p_gen <- plot_genus(ps_sub,  paste0("Genus composition ", sp, " - ", zone))
    p_fam <- plot_family(ps_sub, paste0("Family composition ", sp, " - ", zone))

    print(p_ord)
    print(p_gen)
    print(p_fam)

    ggsave(paste0("order_", prefix, ".png"), p_ord, width = 7, height = 8, dpi = 300)
    ggsave(paste0("genus_",  prefix, ".png"), p_gen, width = 7, height = 8, dpi = 300)
    ggsave(paste0("family_", prefix, ".png"), p_fam, width = 7, height = 8, dpi = 300)
  }
}


# ── 13b. Abundance tables ────────────────────────────────
# Count tables per sample and grouped by health status

for (zone in zones) {
  for (sp in species) {

    zone_id <- zone_short[zone]
    sp_id   <- species_short[sp]
    prefix  <- paste0(zone_id, "_", sp_id)

    ps_sub <- subset_samples(physeq, Zona == zone & Especie == sp)
    ps_sub <- subset_samples(ps_sub, !is.na(Treatment))

    if (nsamples(ps_sub) == 0) next

    for (taxrank in c("Order", "Genus", "Family")) {
      ps_counts <- tax_glom(ps_sub, taxrank = taxrank)
      otu_mat   <- as.data.frame(t(otu_table(ps_counts)))
      tax_mat   <- as.data.frame(tax_table(ps_counts))

      if (taxrank == "Order") {
        tax_label <- paste0(
          ifelse(is.na(tax_mat$Class), "Unknown_Class", tax_mat$Class), "__",
          ifelse(is.na(tax_mat$Order), "Unknown_Order", tax_mat$Order)
        )
      } else if (taxrank == "Family") {
        tax_label <- paste0(
          ifelse(is.na(tax_mat$Phylum), "Unknown_Phylum", tax_mat$Phylum), "__",
          ifelse(is.na(tax_mat$Family), "Unknown_Family", tax_mat$Family)
        )
      } else {
        tax_label <- paste0(
          ifelse(is.na(tax_mat$Family), "Unknown_Family", tax_mat$Family), "__",
          ifelse(is.na(tax_mat$Genus),  "Unknown_Genus",  tax_mat$Genus)
        )
      }
      tax_label         <- make.unique(tax_label)
      rownames(otu_mat) <- tax_label

      # 1. Taxa × samples
      write.csv(otu_mat,
                paste0("abundance_", tolower(taxrank), "_", prefix, ".csv"))

      # 2. Grouped by health status
      samdf_sub    <- as.data.frame(sample_data(ps_counts))
      health_table <- sapply(c("Poor", "Intermediate", "Healthy"), function(estado) {
        smp <- rownames(samdf_sub)[samdf_sub$Treatment == estado]
        if (length(smp) == 0) return(rep(NA, nrow(otu_mat)))
        if (length(smp) == 1) return(otu_mat[, smp])
        rowSums(otu_mat[, smp, drop = FALSE])
      })
      health_table           <- as.data.frame(health_table)
      rownames(health_table) <- rownames(otu_mat)

      write.csv(health_table,
                paste0("health_abundance_", tolower(taxrank), "_", prefix, ".csv"))
    }
  }
}


# ── 13c. DESeq2 — Differential abundance analysis ────────
# Identification of taxa with statistically significant differences in abundance between treatments using count-based models

skipped_no_samples    <- character(0)
skipped_no_replicates <- character(0)
deseq2_errors         <- character(0)

for (zone in zones) {
  for (sp in species) {

    zone_id <- zone_short[zone]
    sp_id   <- species_short[sp]
    prefix  <- paste0(zone_id, "_", sp_id)
    label   <- paste0(sp, " — ", zone)

    cat("\n\n════════════════════════════════════════\n")
    cat(label, "\n")
    cat("════════════════════════════════════════\n")

    ps_sub <- subset_samples(physeq, Zona == zone & Especie == sp)

    if (nsamples(ps_sub) == 0) {
      cat("  Skipping: no samples\n")
      skipped_no_samples <- c(skipped_no_samples, label)
      next
    }

    ps_sub <- subset_samples(ps_sub, !is.na(Treatment))

    if (nsamples(ps_sub) == 0) {
      cat("  Skipping: all samples have NA Treatment\n")
      skipped_no_samples <- c(skipped_no_samples, paste0(label, " (all NA Treatment)"))
      next
    }

    trt <- as.character(as.data.frame(sample_data(ps_sub))$Treatment)

    can_run_comp <- function(trt, comp, min_n = 2) {
      n_num <- sum(trt == comp[2])
      n_den <- sum(trt == comp[3])
      list(ok = (n_num >= min_n && n_den >= min_n), n_num = n_num, n_den = n_den)
    }

    res_order_sub  <- list()
    res_genus_sub  <- list()
    res_family_sub <- list()

    for (comp_name in names(comparisons)) {
      comp  <- comparisons[[comp_name]]
      check <- can_run_comp(trt, comp, min_n = 2)

      if (!check$ok) {
        msg <- paste0(label, " | ", comp_name, " skipped (n_", comp[2], "=",
                      check$n_num, ", n_", comp[3], "=", check$n_den, ")")
        cat(" ", msg, "\n")
        skipped_no_replicates <- c(skipped_no_replicates, msg)
        next
      }

      res_order_sub[[comp_name]] <- tryCatch(
        run_deseq2(ps_sub, comp, taxrank = "Order"),
        error = function(e) {
          msg <- paste0(label, " | ", comp[2], " vs ", comp[3],
                        " [order]: ", conditionMessage(e))
          cat("  DESeq2 order error:", msg, "\n")
          deseq2_errors <<- c(deseq2_errors, msg)
          return(NULL)
        }
      )

      res_genus_sub[[comp_name]] <- tryCatch(
        run_deseq2(ps_sub, comp, taxrank = "Genus"),
        error = function(e) {
          msg <- paste0(label, " | ", comp[2], " vs ", comp[3],
                        " [genus]: ", conditionMessage(e))
          cat("  DESeq2 genus error:", msg, "\n")
          deseq2_errors <<- c(deseq2_errors, msg)
          return(NULL)
        }
      )

      res_family_sub[[comp_name]] <- tryCatch(
        run_deseq2(ps_sub, comp, taxrank = "Family"),
        error = function(e) {
          msg <- paste0(label, " | ", comp[2], " vs ", comp[3],
                        " [family]: ", conditionMessage(e))
          cat("  DESeq2 family error:", msg, "\n")
          deseq2_errors <<- c(deseq2_errors, msg)
          return(NULL)
        }
      )
    }

    # ── Print cascade ─────────────────────────────────────

        cat("\n── Order level ──\n")
    for (comp_name in names(res_order_sub)) {
      if (!is.null(res_order_sub[[comp_name]]))
        print_cascade(res_order_sub[[comp_name]],
                      paste0(comp_name, " | ", label), taxrank = "Order")
    }

    cat("\n── Genus level ──\n")
    for (comp_name in names(res_genus_sub)) {
      if (!is.null(res_genus_sub[[comp_name]]))
        print_cascade(res_genus_sub[[comp_name]],
                      paste0(comp_name, " | ", label), taxrank = "Genus")
    }

    cat("\n── Family level ──\n")
    for (comp_name in names(res_family_sub)) {
      if (!is.null(res_family_sub[[comp_name]]))
        print_cascade(res_family_sub[[comp_name]],
                      paste0(comp_name, " | ", label), taxrank = "Family")
    }

    # ── Plots and CSVs ────────────────────────────────────
    for (comp_name in names(res_genus_sub)) {
      num        <- comparisons[[comp_name]][2]
      den        <- comparisons[[comp_name]][3]
      comp_label <- paste0(num, " vs ", den)

      if (!is.null(res_order_sub[[comp_name]])) {
        p <- plot_deseq2(res_order_sub[[comp_name]],
                         paste0("Differentially abundant orders — ", sp,
                                " (", zone, ")\n", comp_label),
                         taxrank = "Order", numerator = num, denominator = den)
        if (!is.null(p)) {
          print(p)
          ggsave(paste0("deseq2_order_", prefix, "_", comp_name, ".png"),
                 p, width = 8, height = 6, dpi = 300)
        }
        write.csv(export_deseq2(res_order_sub[[comp_name]], num, den),
                  paste0("deseq2_order_", prefix, "_", comp_name, ".csv"),
                  row.names = FALSE)
      }
    
      if (!is.null(res_genus_sub[[comp_name]])) {
        p <- plot_deseq2(res_genus_sub[[comp_name]],
                         paste0("Differentially abundant genera — ", sp,
                                " (", zone, ")\n", comp_label),
                         taxrank = "Genus", numerator = num, denominator = den)
        if (!is.null(p)) {
          print(p)
          ggsave(paste0("deseq2_genus_", prefix, "_", comp_name, ".png"),
                 p, width = 8, height = 6, dpi = 300)
        }
        write.csv(export_deseq2(res_genus_sub[[comp_name]], num, den),
                  paste0("deseq2_genus_", prefix, "_", comp_name, ".csv"),
                  row.names = FALSE)
      }

      if (!is.null(res_family_sub[[comp_name]])) {
        p <- plot_deseq2(res_family_sub[[comp_name]],
                         paste0("Differentially abundant families — ", sp,
                                " (", zone, ")\n", comp_label),
                         taxrank = "Family", numerator = num, denominator = den)
        if (!is.null(p)) {
          print(p)
          ggsave(paste0("deseq2_family_", prefix, "_", comp_name, ".png"),
                 p, width = 8, height = 6, dpi = 300)
        }
        write.csv(export_deseq2(res_family_sub[[comp_name]], num, den),
                  paste0("deseq2_family_", prefix, "_", comp_name, ".csv"),
                  row.names = FALSE)
      }
    }
  }
}

# ── Log summary ───────────────────────────────────────────
log_lines <- c(
  "════════════════════════════════════════",
  paste0("Analysis log — ", Sys.time()),
  "════════════════════════════════════════",
  "",
  "── Skipped entirely (no samples) ──",
  if (length(skipped_no_samples) > 0) skipped_no_samples else "  (none)",
  "",
  "── Skipped DESeq2 (insufficient replicates) ──",
  if (length(skipped_no_replicates) > 0) skipped_no_replicates else "  (none)",
  "",
  "── DESeq2 runtime errors ──",
  if (length(deseq2_errors) > 0) deseq2_errors else "  (none)"
)

writeLines(log_lines, "analysis_log_16S.txt")
cat("\nLog written to analysis_log_16S.txt\n")



# ── 13d. Analysis by Species only (all zones combined) ───
for (sp in species) {

  sp_id  <- species_short[sp]
  prefix <- sp_id
  label  <- paste0(sp, " - all zones")

  cat("\n\n════════════════════════════════════════\n")
  cat(label, "\n")
  cat("════════════════════════════════════════\n")

  ps_sp <- subset_samples(physeq, Especie == sp)
  ps_sp <- subset_samples(ps_sp, !is.na(Treatment))

  if (nsamples(ps_sp) == 0) {
    cat("  Skipping: no samples\n")
    next
  }

  # ── Composition plots ─────────────────────────────────
  p_ord <- plot_order(ps_sp,  paste0("Order composition - ", sp, " (all zones)"))
  p_gen <- plot_genus(ps_sp,  paste0("Genus composition - ", sp, " (all zones)"))
  p_fam <- plot_family(ps_sp, paste0("Family composition - ", sp, " (all zones)"))

  print(p_ord); print(p_gen); print(p_fam)

  ggsave(paste0("order_",  prefix, "_all_zones.png"), p_ord, width = 7, height = 8, dpi = 300)
  ggsave(paste0("genus_",  prefix, "_all_zones.png"), p_gen, width = 7, height = 8, dpi = 300)
  ggsave(paste0("family_", prefix, "_all_zones.png"), p_fam, width = 7, height = 8, dpi = 300)

  # ── Abundance tables ──────────────────────────────────
  for (taxrank in c("Order", "Genus", "Family")) {
    ps_counts <- tax_glom(ps_sp, taxrank = taxrank)
    otu_mat   <- as.data.frame(t(otu_table(ps_counts)))
    tax_mat   <- as.data.frame(tax_table(ps_counts))

    if (taxrank == "Order") {
      tax_label <- paste0(
        ifelse(is.na(tax_mat$Class),  "Unknown_Class",  tax_mat$Class), "__",
        ifelse(is.na(tax_mat$Order),  "Unknown_Order",  tax_mat$Order)
      )
    } else if (taxrank == "Family") {
      tax_label <- paste0(
        ifelse(is.na(tax_mat$Phylum), "Unknown_Phylum", tax_mat$Phylum), "__",
        ifelse(is.na(tax_mat$Family), "Unknown_Family", tax_mat$Family)
      )
    } else {
      tax_label <- paste0(
        ifelse(is.na(tax_mat$Family), "Unknown_Family", tax_mat$Family), "__",
        ifelse(is.na(tax_mat$Genus),  "Unknown_Genus",  tax_mat$Genus)
      )
    }
    tax_label         <- make.unique(tax_label)
    rownames(otu_mat) <- tax_label

    write.csv(otu_mat,
              paste0("abundance_", tolower(taxrank), "_", prefix, "_all_zones.csv"))

    samdf_sp     <- as.data.frame(sample_data(ps_counts))
    health_table <- sapply(c("Poor", "Intermediate", "Healthy"), function(estado) {
      smp <- rownames(samdf_sp)[samdf_sp$Treatment == estado]
      if (length(smp) == 0) return(rep(NA, nrow(otu_mat)))
      if (length(smp) == 1) return(otu_mat[, smp])
      rowSums(otu_mat[, smp, drop = FALSE])
    })
    health_table           <- as.data.frame(health_table)
    rownames(health_table) <- rownames(otu_mat)

    write.csv(health_table,
              paste0("health_abundance_", tolower(taxrank), "_", prefix, "_all_zones.csv"))
  }

  # ── DESeq2 ───────────────────────────────────────────
  trt <- as.character(as.data.frame(sample_data(ps_sp))$Treatment)

  res_order_sp  <- list()
  res_genus_sp  <- list()
  res_family_sp <- list()

  for (comp_name in names(comparisons)) {
    comp  <- comparisons[[comp_name]]
    check <- can_run_comp(trt, comp, min_n = 2)

    if (!check$ok) {
      cat("  Skipped:", comp_name, "(n_", comp[2], "=", check$n_num,
          ", n_", comp[3], "=", check$n_den, ")\n")
      next
    }

    res_order_sp[[comp_name]] <- tryCatch(
      run_deseq2(ps_sp, comp, taxrank = "Order"),
      error = function(e) { cat("  DESeq2 order error:", conditionMessage(e), "\n"); NULL }
    )
    res_genus_sp[[comp_name]] <- tryCatch(
      run_deseq2(ps_sp, comp, taxrank = "Genus"),
      error = function(e) { cat("  DESeq2 genus error:", conditionMessage(e), "\n"); NULL }
    )
    res_family_sp[[comp_name]] <- tryCatch(
      run_deseq2(ps_sp, comp, taxrank = "Family"),
      error = function(e) { cat("  DESeq2 family error:", conditionMessage(e), "\n"); NULL }
    )
  }

  # ── Print cascade ─────────────────────────────────────
  cat("\n── Order level ──\n")
  for (comp_name in names(res_order_sp)) {
    if (!is.null(res_order_sp[[comp_name]]))
      print_cascade(res_order_sp[[comp_name]], paste0(comp_name, " | ", label), taxrank = "Order")
  }
  cat("\n── Genus level ──\n")
  for (comp_name in names(res_genus_sp)) {
    if (!is.null(res_genus_sp[[comp_name]]))
      print_cascade(res_genus_sp[[comp_name]], paste0(comp_name, " | ", label), taxrank = "Genus")
  }
  cat("\n── Family level ──\n")
  for (comp_name in names(res_family_sp)) {
    if (!is.null(res_family_sp[[comp_name]]))
      print_cascade(res_family_sp[[comp_name]], paste0(comp_name, " | ", label), taxrank = "Family")
  }

  # ── Plots and CSVs ────────────────────────────────────
  for (comp_name in names(res_genus_sp)) {
    num        <- comparisons[[comp_name]][2]
    den        <- comparisons[[comp_name]][3]
    comp_label <- paste0(num, " vs ", den)

    if (!is.null(res_order_sp[[comp_name]])) {
      p <- plot_deseq2(res_order_sp[[comp_name]],
                       paste0("Differentially abundant orders - ", sp,
                              " (all zones)\n", comp_label),
                       taxrank = "Order", numerator = num, denominator = den)
      if (!is.null(p)) { print(p); ggsave(paste0("deseq2_order_", prefix, "_all_zones_", comp_name, ".png"), p, width = 8, height = 6, dpi = 300) }
      write.csv(export_deseq2(res_order_sp[[comp_name]], num, den),
                paste0("deseq2_order_", prefix, "_all_zones_", comp_name, ".csv"), row.names = FALSE)
    }
    if (!is.null(res_genus_sp[[comp_name]])) {
      p <- plot_deseq2(res_genus_sp[[comp_name]],
                       paste0("Differentially abundant genera - ", sp,
                              " (all zones)\n", comp_label),
                       taxrank = "Genus", numerator = num, denominator = den)
      if (!is.null(p)) { print(p); ggsave(paste0("deseq2_genus_", prefix, "_all_zones_", comp_name, ".png"), p, width = 8, height = 6, dpi = 300) }
      write.csv(export_deseq2(res_genus_sp[[comp_name]], num, den),
                paste0("deseq2_genus_", prefix, "_all_zones_", comp_name, ".csv"), row.names = FALSE)
    }
    if (!is.null(res_family_sp[[comp_name]])) {
      p <- plot_deseq2(res_family_sp[[comp_name]],
                       paste0("Differentially abundant families - ", sp,
                              " (all zones)\n", comp_label),
                       taxrank = "Family", numerator = num, denominator = den)
      if (!is.null(p)) { print(p); ggsave(paste0("deseq2_family_", prefix, "_all_zones_", comp_name, ".png"), p, width = 8, height = 6, dpi = 300) }
      write.csv(export_deseq2(res_family_sp[[comp_name]], num, den),
                paste0("deseq2_family_", prefix, "_all_zones_", comp_name, ".csv"), row.names = FALSE)
    }
  }
}




# ── 14. Health combined ───────────────────────────────
# Comparison between zones (by species and health status)
health_levels <- c("Poor", "Intermediate", "Healthy")

zone_comparisons <- list(
  los_gigantes_vs_santa_ursula     = c("Zona", "Los Gigantes",      "Santa Úrsula"),
  los_gigantes_vs_gc1        = c("Zona", "Los Gigantes",      "Gran Canaria 1"),
  los_gigantes_vs_gc2        = c("Zona", "Los Gigantes",      "Gran Canaria 2"),
  santa_ursula_vs_gc1              = c("Zona", "Santa Úrsula", "Gran Canaria 1"),
  santa_ursula_vs_gc2              = c("Zona", "Santa Úrsula", "Gran Canaria 2"),
  gc1_vs_gc2                 = c("Zona", "Gran Canaria 1",    "Gran Canaria 2")
)

skipped_no_samples_z    <- character(0)
skipped_no_replicates_z <- character(0)
deseq2_errors_z         <- character(0)



# ── 14.0 Heatmap function ─────────────────────────────
plot_lrt_heatmap <- function(ps, res_lrt, taxrank, title) {

  sig_taxa <- res_lrt %>%
    filter(significance != "ns") %>%
    pull(Sequence)

  if (length(sig_taxa) == 0) { message("No significant taxa for: ", title); return(NULL) }

  ps_agg <- tax_glom(ps, taxrank = taxrank)
  ps_agg <- prune_taxa(taxa_names(ps_agg) %in% sig_taxa, ps_agg)
  ps_rel <- transform_sample_counts(ps_agg, function(x) 100 * x / sum(x))

  df <- psmelt(ps_rel) %>%
    group_by(Zona, .data[[taxrank]]) %>%
    summarise(Abundance = mean(Abundance), .groups = "drop") %>%
    filter(!is.na(.data[[taxrank]]))

  ggplot(df, aes(x = Zona, y = .data[[taxrank]], fill = Abundance)) +
    geom_tile(color = "white") +
    scale_fill_gradient(low = "white", high = "#2166ac", name = "Mean relative\nabundance (%)") +
    labs(title = title, x = "Zone", y = taxrank) +
    theme_bw(base_size = 11) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          plot.title = element_text(hjust = 0.5, size = 11))
}


for (sp in species) {
  sp_id <- species_short[sp]

  for (health in health_levels) {

    label      <- paste0(sp, " — ", health)
    prefix_lrt <- paste0(sp_id, "_", health)

    ps_sub <- subset_samples(physeq, Especie == sp & Treatment == health)
    ps_sub <- prune_taxa(taxa_sums(ps_sub) > 0, ps_sub)

    if (nsamples(ps_sub) == 0) next

    for (taxrank in c("Order", "Genus", "Family")) {

      csv_path <- paste0("deseq2_zone_lrt_", tolower(taxrank), "_", prefix_lrt, ".csv")
      if (!file.exists(csv_path)) next

      res_lrt <- read.csv(csv_path)

      p_heat <- plot_lrt_heatmap(ps_sub, res_lrt, taxrank = taxrank,
                                 title = paste0(label, " — ", taxrank))
      if (!is.null(p_heat)) {
        print(p_heat)
        ggsave(paste0("deseq2_zone_lrt_heatmap_", tolower(taxrank), "_", prefix_lrt, ".png"),
               p_heat, width = 7, height = 6, dpi = 300)
      }
    }
  }
}

# ── 14.1 LRT global──────────────────
run_deseq2_zona_lrt <- function(ps, taxrank) {
  ps_agg <- tax_glom(ps, taxrank = taxrank)
  otu <- round(otu_table(ps_agg))
  otu_table(ps_agg) <- otu_table(otu, taxa_are_rows = FALSE)

  zona_vals <- as.character(sample_data(ps_agg)$Zona)
  sample_data(ps_agg)$Zona <- factor(zona_vals)

  dds <- phyloseq_to_deseq2(ps_agg, ~ Zona)
  dds <- estimateSizeFactors(dds, type = "poscounts")
  dds <- DESeq(dds, test = "LRT", reduced = ~ 1, quiet = TRUE)

  res <- results(dds, pAdjustMethod = "BH")
  res_df <- as.data.frame(res)
  tax <- as.data.frame(tax_table(ps_agg))
  res_df <- cbind(res_df, tax[rownames(res_df), ])
  res_df$Sequence <- rownames(res_df)
  rownames(res_df) <- NULL

  res_df %>%
    filter(!is.na(pvalue)) %>%
    mutate(significance = case_when(
      padj < 0.05   ~ "FDR < 0.05",
      padj < 0.10   ~ "FDR < 0.10",
      padj < 0.20   ~ "FDR < 0.20",
      pvalue < 0.05 ~ "p < 0.05",
      TRUE          ~ "ns"
    )) %>%
    arrange(pvalue)
}

print_cascade_lrt <- function(res_df, label, taxrank) {
  cat("\n══════════════════════════════════\n")
  cat(label, "\n")
  cat("══════════════════════════════════\n")

  cols <- c(taxrank, "baseMean", "pvalue", "padj", "significance")

  print_tier <- function(df, tier_label) {
    cat("\n──", tier_label, "──\n")
    if (nrow(df) > 0) {
      rownames(df) <- make.unique(as.character(df[[taxrank]]))
      print(df[, cols])
    } else {
      cat("  (none)\n")
    }
  }

  print_tier(res_df %>% filter(pvalue < 0.05), "p < 0.05 (uncorrected)")
  print_tier(res_df %>% filter(padj < 0.05),   "FDR < 0.05")
  print_tier(res_df %>% filter(padj >= 0.05 & padj < 0.10), "FDR < 0.10")
  print_tier(res_df %>% filter(padj >= 0.10 & padj < 0.20), "FDR < 0.20")
}

for (sp in species) {
  sp_id <- species_short[sp]

  for (health in health_levels) {

    label <- paste0(sp, " — ", health)
    prefix_lrt <- paste0(sp_id, "_", health)

    cat("\n\n════════════════════════════════════════\n")
    cat("[LRT] ", label, "\n")
    cat("════════════════════════════════════════\n")

    ps_sub <- subset_samples(physeq, Especie == sp & Treatment == health)
    ps_sub <- prune_taxa(taxa_sums(ps_sub) > 0, ps_sub)

    if (nsamples(ps_sub) == 0) {
      cat("  Skipping: no samples\n")
      skipped_no_samples_z <- c(skipped_no_samples_z, paste0("[LRT] ", label))
      next
    }

    zonas_present <- unique(as.character(sample_data(ps_sub)$Zona))
    if (length(zonas_present) < 2) {
      cat("  Skipping: fewer than 2 zones present\n")
      skipped_no_samples_z <- c(skipped_no_samples_z,
                                paste0("[LRT] ", label, " (< 2 zones)"))
      next
    }

    for (taxrank in c("Order", "Genus", "Family")) {
      res_lrt <- tryCatch(
        run_deseq2_zona_lrt(ps_sub, taxrank = taxrank),
        error = function(e) {
          msg <- paste0("[LRT] ", label, " [", tolower(taxrank), "]: ", conditionMessage(e))
          cat("  DESeq2 LRT error:", msg, "\n")
          deseq2_errors_z <<- c(deseq2_errors_z, msg)
          return(NULL)
        }
      )

      if (!is.null(res_lrt)) {
        cat("\n──", taxrank, "level ──\n")
        print_cascade_lrt(res_lrt, paste0("[LRT] ", label), taxrank = taxrank)

        write.csv(
          res_lrt %>%
            arrange(pvalue) %>%
            select(Kingdom, Phylum, Class, Order, Family, Genus,
                   baseMean, pvalue, padj, significance, Sequence),
          paste0("deseq2_zone_lrt_", tolower(taxrank), "_", prefix_lrt, ".csv"),
          row.names = FALSE
        )
      }
    }
  }
}


# ── 14.2 Pairwise zone comparisons ───────────────────────
run_deseq2_zona <- function(ps, contrast, taxrank) {
  ps_agg <- tax_glom(ps, taxrank = taxrank)
  otu <- round(otu_table(ps_agg))
  otu_table(ps_agg) <- otu_table(otu, taxa_are_rows = FALSE)

  zona_vals <- as.character(sample_data(ps_agg)$Zona)
  sample_data(ps_agg)$Zona <- factor(zona_vals, levels = unique(zona_vals))

  dds <- phyloseq_to_deseq2(ps_agg, ~ Zona)
  dds <- estimateSizeFactors(dds, type = "poscounts")
  dds <- DESeq(dds, fitType = "parametric", test = "Wald", quiet = TRUE)

  res <- results(dds, contrast = contrast, pAdjustMethod = "BH")
  res_df <- as.data.frame(res)
  tax <- as.data.frame(tax_table(ps_agg))
  res_df <- cbind(res_df, tax[rownames(res_df), ])
  res_df$Sequence <- rownames(res_df)
  rownames(res_df) <- NULL

  res_df %>%
    filter(!is.na(pvalue)) %>%
    mutate(
      significance = case_when(
        padj < 0.05   ~ "FDR < 0.05",
        padj < 0.10   ~ "FDR < 0.10",
        padj < 0.20   ~ "FDR < 0.20",
        pvalue < 0.05 ~ "p < 0.05",
        TRUE          ~ "ns"
      ),
      direction = ifelse(log2FoldChange > 0,
                         "Enriched (numerator)", "Enriched (denominator)")
    ) %>%
    arrange(pvalue)
}

for (sp in species) {
  sp_id <- species_short[sp]

  for (health in health_levels) {

    label <- paste0(sp, " — ", health)

    cat("\n\n════════════════════════════════════════\n")
    cat("[Pairwise] ", label, "\n")
    cat("════════════════════════════════════════\n")

    ps_sub <- subset_samples(physeq, Especie == sp & Treatment == health)
    ps_sub <- prune_taxa(taxa_sums(ps_sub) > 0, ps_sub)

    if (nsamples(ps_sub) == 0) {
      cat("  Skipping: no samples\n")
      skipped_no_samples_z <- c(skipped_no_samples_z, paste0("[Pairwise] ", label))
      next
    }

    zonas_present <- as.character(unique(sample_data(ps_sub)$Zona))

    res_order_z  <- list()
    res_genus_z  <- list()
    res_family_z <- list()

    for (comp_name in names(zone_comparisons)) {
      comp  <- zone_comparisons[[comp_name]]
      zona1 <- comp[2]
      zona2 <- comp[3]

      if (!zona1 %in% zonas_present || !zona2 %in% zonas_present) next

      n1 <- sum(as.character(sample_data(ps_sub)$Zona) == zona1)
      n2 <- sum(as.character(sample_data(ps_sub)$Zona) == zona2)

      if (n1 < 2 || n2 < 2) {
        msg <- paste0("[Pairwise] ", label, " | ", comp_name,
                      " skipped (n_", zona1, "=", n1, ", n_", zona2, "=", n2, ")")
        cat(" ", msg, "\n")
        skipped_no_replicates_z <- c(skipped_no_replicates_z, msg)
        next
      }

      ps_pair <- subset_samples(ps_sub, Zona %in% c(zona1, zona2))
      ps_pair <- prune_taxa(taxa_sums(ps_pair) > 0, ps_pair)

      res_order_z[[comp_name]] <- tryCatch(
        run_deseq2_zona(ps_pair, comp, taxrank = "Order"),
        error = function(e) {
          msg <- paste0("[Pairwise] ", label, " | ", comp_name,
                        " [order]: ", conditionMessage(e))
          deseq2_errors_z <<- c(deseq2_errors_z, msg); return(NULL)
        }
      )
      res_genus_z[[comp_name]] <- tryCatch(
        run_deseq2_zona(ps_pair, comp, taxrank = "Genus"),
        error = function(e) {
          msg <- paste0("[Pairwise] ", label, " | ", comp_name,
                        " [genus]: ", conditionMessage(e))
          deseq2_errors_z <<- c(deseq2_errors_z, msg); return(NULL)
        }
      )
      res_family_z[[comp_name]] <- tryCatch(
        run_deseq2_zona(ps_pair, comp, taxrank = "Family"),
        error = function(e) {
          msg <- paste0("[Pairwise] ", label, " | ", comp_name,
                        " [family]: ", conditionMessage(e))
          deseq2_errors_z <<- c(deseq2_errors_z, msg); return(NULL)
        }
      )
    }

    # ── Print cascade ──────────────────────────────────────
    cat("\n── Order level ──\n")
    for (comp_name in names(res_order_z)) {
      if (!is.null(res_order_z[[comp_name]]))
        print_cascade(res_order_z[[comp_name]],
                      paste0(comp_name, " | ", label), taxrank = "Order")
    }
    cat("\n── Genus level ──\n")
    for (comp_name in names(res_genus_z)) {
      if (!is.null(res_genus_z[[comp_name]]))
        print_cascade(res_genus_z[[comp_name]],
                      paste0(comp_name, " | ", label), taxrank = "Genus")
    }
    cat("\n── Family level ──\n")
    for (comp_name in names(res_family_z)) {
      if (!is.null(res_family_z[[comp_name]]))
        print_cascade(res_family_z[[comp_name]],
                      paste0(comp_name, " | ", label), taxrank = "Family")
    }

    # ── Plots and CSVs ─────────────────────────────────────
    for (comp_name in names(res_genus_z)) {
      num        <- zone_comparisons[[comp_name]][2]
      den        <- zone_comparisons[[comp_name]][3]
      comp_label <- paste0(num, " vs ", den)
      prefix_z   <- paste0(sp_id, "_", health, "_", comp_name)

      if (!is.null(res_order_z[[comp_name]])) {
        p <- plot_deseq2(res_order_z[[comp_name]],
                         paste0("Differentially abundant orders — ", sp,
                                " (", health, ")\n", comp_label),
                         taxrank = "Order", numerator = num, denominator = den)
        if (!is.null(p)) { print(p); ggsave(paste0("deseq2_zone_order_", prefix_z, ".png"), p, width = 8, height = 6, dpi = 300) }
        write.csv(export_deseq2(res_order_z[[comp_name]], num, den),
                  paste0("deseq2_zone_order_", prefix_z, ".csv"), row.names = FALSE)
      }
      if (!is.null(res_genus_z[[comp_name]])) {
        p <- plot_deseq2(res_genus_z[[comp_name]],
                         paste0("Differentially abundant genera — ", sp,
                                " (", health, ")\n", comp_label),
                         taxrank = "Genus", numerator = num, denominator = den)
        if (!is.null(p)) { print(p); ggsave(paste0("deseq2_zone_genus_", prefix_z, ".png"), p, width = 8, height = 6, dpi = 300) }
        write.csv(export_deseq2(res_genus_z[[comp_name]], num, den),
                  paste0("deseq2_zone_genus_", prefix_z, ".csv"), row.names = FALSE)
      }
      if (!is.null(res_family_z[[comp_name]])) {
        p <- plot_deseq2(res_family_z[[comp_name]],
                         paste0("Differentially abundant families — ", sp,
                                " (", health, ")\n", comp_label),
                         taxrank = "Family", numerator = num, denominator = den)
        if (!is.null(p)) { print(p); ggsave(paste0("deseq2_zone_family_", prefix_z, ".png"), p, width = 8, height = 6, dpi = 300) }
        write.csv(export_deseq2(res_family_z[[comp_name]], num, den),
                  paste0("deseq2_zone_family_", prefix_z, ".csv"), row.names = FALSE)
      }
    }
  }
}

# ── Log summary zones ─────────────────────────────────────
log_lines_z <- c(
  "════════════════════════════════════════",
  paste0("Zone comparison log — ", Sys.time()),
  "════════════════════════════════════════",
  "",
  "── Skipped entirely (no samples) ──",
  if (length(skipped_no_samples_z) > 0) skipped_no_samples_z else "  (none)",
  "",
  "── Skipped DESeq2 (insufficient replicates) ──",
  if (length(skipped_no_replicates_z) > 0) skipped_no_replicates_z else "  (none)",
  "",
  "── DESeq2 runtime errors ──",
  if (length(deseq2_errors_z) > 0) deseq2_errors_z else "  (none)"
)

writeLines(log_lines_z, "analysis_log_16S_zones.txt")
cat("\nZone comparison log written to analysis_log_16S_zones.txt\n")
