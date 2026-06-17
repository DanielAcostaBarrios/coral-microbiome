# ══════════════════════════════════════════════════════════════════════════════
# 18S MICROBIOME PIPELINE — ALPHA & BETA DIVERSITY + STATISTICAL TESTING (PERMANOVA)
#   ALPHA:
#     - All samples × Species
#     - All samples × Treatment
#     - All samples × Zone
#     - Species × Treatment
#     - Species × Zone
#     - Species × Zone × Treatment
#
#   BETA:
#     - Bray-Curtis distances
#     - Jaccard distances
#     - Same grouping comparisons as alpha
#
#   PERMANOVA:
#     - Global multifactorial PERMANOVA 
#     - Marginal tests for Species, Zone, Treatment
# ══════════════════════════════════════════════════════════════════════════════

# ── 0. Libraries ──────────────────────────────────────────
library(phyloseq)
library(ggplot2)
library(dplyr)
library(tidyr)
library(vegan)
library(writexl)
library(stringr)
library(gridExtra)

# ── 1. Output folders ─────────────────────────────────────
out_dir_base <- "diversity_results_18S"
dir.create(out_dir_base, showWarnings = FALSE, recursive = TRUE)


# ── 2. Helpers ─────────────────────────────────────
safe_label <- function(x) {
  x %>%
    as.character() %>%
    tolower() %>%
    str_replace_all("[^a-z0-9]+", "_") %>%
    str_remove("^_|_$")
}

treat_labels <- c(
  malo = "Poor",
  intermedio = "Intermediate",
  bueno = "Healthy"
)

subset_by_value <- function(ps, var, value) {
  meta <- as.data.frame(sample_data(ps))
  if (!var %in% colnames(meta)) stop("Variable not found in metadata: ", var)

  keep <- !is.na(meta[[var]]) & as.character(meta[[var]]) == as.character(value)
  prune_samples(keep, ps)
}

subset_by_two_values <- function(ps, var1, value1, var2, value2) {
  meta <- as.data.frame(sample_data(ps))
  if (!all(c(var1, var2) %in% colnames(meta))) {
    stop("One or more variables not found in metadata.")
  }

  keep <- !is.na(meta[[var1]]) & !is.na(meta[[var2]]) &
    as.character(meta[[var1]]) == as.character(value1) &
    as.character(meta[[var2]]) == as.character(value2)

  prune_samples(keep, ps)
}

alpha_metrics <- c("Observed", "Chao1", "ACE", "Shannon", "Simpson", "InvSimpson")


# ── 3. ALPHA DIVERSITY ─────────────────────────────────────
run_alpha <- function(ps, group_var, label, out_prefix) {

  ps <- prune_samples(sample_sums(ps) > 0, ps)
  meta <- as.data.frame(sample_data(ps))

  if (!group_var %in% colnames(meta)) {
    message("  [SKIP alpha] Variable not found: ", group_var)
    return(invisible(NULL))
  }

  grp <- as.character(meta[[group_var]])
  grp_counts <- table(grp)

  if (length(grp_counts) < 2 || any(grp_counts < 2)) {
    message("  [SKIP alpha] Not enough samples per group for: ", label)
    return(invisible(NULL))
  }

  rich <- estimate_richness(ps, measures = alpha_metrics)
  rich$Sample <- rownames(rich)
  rich[[group_var]] <- as.character(meta[[group_var]][match(rich$Sample, rownames(meta))])

  rich_long <- rich %>%
    pivot_longer(
      cols = all_of(alpha_metrics),
      names_to = "Metric",
      values_to = "Value"
    )

  stat_results <- lapply(alpha_metrics, function(m) {
    df <- rich_long %>%
      filter(Metric == m) %>%
      transmute(
        Value = Value,
        Group = as.factor(.data[[group_var]])
      ) %>%
      filter(!is.na(Value), !is.na(Group))

    if (nrow(df) < 4 || length(unique(df$Group)) < 2) {
      return(list(metric = m, kruskal = NULL))
    }

    kw <- tryCatch(
      kruskal.test(Value ~ Group, data = df),
      error = function(e) NULL
    )

    list(metric = m, kruskal = kw)
  })

  summary_tbl <- rich_long %>%
    group_by(across(all_of(group_var)), Metric) %>%
    summarise(
      n      = n(),
      Median = round(median(Value, na.rm = TRUE), 3),
      IQR    = round(IQR(Value, na.rm = TRUE), 3),
      Mean   = round(mean(Value, na.rm = TRUE), 3),
      SD     = round(sd(Value, na.rm = TRUE), 3),
      .groups = "drop"
    )

  kw_tbl <- data.frame(
    Metric  = alpha_metrics,
    KW_pval = sapply(stat_results, function(x) {
      if (is.null(x$kruskal)) return(NA_real_)
      round(x$kruskal$p.value, 4)
    }),
    KW_sig  = sapply(stat_results, function(x) {
      if (is.null(x$kruskal)) return(NA_character_)
      p <- x$kruskal$p.value
      ifelse(p < 0.001, "***",
             ifelse(p < 0.01, "**",
                    ifelse(p < 0.05, "*", "ns")))
    })
  )

  p <- ggplot(rich_long, aes(x = .data[[group_var]], y = Value, fill = .data[[group_var]])) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.5) +
    geom_jitter(width = 0.15, size = 1.5, alpha = 0.6) +
    facet_wrap(~ Metric, scales = "free_y", ncol = 3) +
    labs(
      title = label,
      x = NULL,
      y = "Alpha Diversity Index",
      fill = group_var
    ) +
    theme_bw(base_size = 11) +
    theme(
      strip.background = element_rect(fill = "grey90"),
      legend.position  = "bottom",
      axis.text.x      = element_text(angle = 30, hjust = 1),
      plot.title       = element_text(hjust = 0.5, size = 12)
    ) +
    scale_fill_brewer(palette = "Set2")

  if (group_var == "Treatment") {
    p <- p +
      scale_x_discrete(labels = treat_labels) +
      scale_fill_brewer(palette = "Set2", labels = treat_labels)
  }

  ggsave(
    file.path(out_dir, "alpha", paste0(out_prefix, "_alpha.png")),
    p, width = 10, height = 7
  )

  write_xlsx(
    list(
      Summary = summary_tbl,
      Kruskal = kw_tbl
    ),
    file.path(out_dir, "alpha", paste0(out_prefix, "_alpha_stats.xlsx"))
  )

  message("  [OK] Alpha diversity saved: ", out_prefix)
  invisible(list(plot = p, summary = summary_tbl, kw = kw_tbl))
}


# ── 4. BETA DIVERSITY ─────────────────────────────────────
run_beta <- function(ps, group_var, label, out_prefix) {

  ps <- prune_samples(sample_sums(ps) > 0, ps)
  meta <- as.data.frame(sample_data(ps))

  if (!group_var %in% colnames(meta)) {
    message("  [SKIP beta] Variable not found: ", group_var)
    return(invisible(NULL))
  }

  grp <- as.character(meta[[group_var]])
  grp_counts <- table(grp)

  if (length(grp_counts) < 2 || any(grp_counts < 2)) {
    message("  [SKIP beta] Not enough samples per group for: ", label)
    return(invisible(NULL))
  }

  if (nsamples(ps) < 3) {
    message("  [SKIP beta] Too few samples for PCoA: ", label)
    return(invisible(NULL))
  }

  otu <- as(otu_table(ps), "matrix")
  if (taxa_are_rows(ps)) otu <- t(otu)

  results <- list()

  for (dist_method in c("bray", "jaccard")) {

    d <- vegdist(otu, method = dist_method, binary = (dist_method == "jaccard"))

    perm_formula <- as.formula(paste("d ~", group_var))
    df_meta <- data.frame(sample_data(ps))
    df_meta$Group <- df_meta[[group_var]]

    set.seed(42)
    perm <- adonis2(perm_formula, data = df_meta, permutations = 999)

    bd <- betadisper(d, as.factor(grp))
    disp <- permutest(bd, permutations = 999)
    disp_df <- data.frame(
      Source = rownames(disp$tab),
      disp$tab,
      row.names = NULL
    )

    k <- min(nrow(otu) - 1, 10)
    pcoa <- cmdscale(d, eig = TRUE, k = k)

    eig_vals <- pcoa$eig
    eig_vals[eig_vals < 0] <- 0
    var_exp <- round(100 * eig_vals / sum(eig_vals), 1)

    scores_df <- as.data.frame(pcoa$points[, 1:2, drop = FALSE])
    colnames(scores_df) <- c("PCoA1", "PCoA2")
    scores_df[[group_var]] <- as.factor(grp)

    p_title <- sprintf(
      "%s\n%s | PERMANOVA R²=%.3f p=%s",
      label,
      toupper(dist_method),
      perm$R2[1],
      ifelse(perm$`Pr(>F)`[1] < 0.001, "<0.001", round(perm$`Pr(>F)`[1], 3))
    )

    p_pcoa <- ggplot(
      scores_df,
      aes(
        x = PCoA1,
        y = PCoA2,
        color = .data[[group_var]],
        shape = .data[[group_var]]
      )
    )

    if (all(table(grp) >= 3)) {
      p_pcoa <- p_pcoa +
        stat_ellipse(
          aes(group = .data[[group_var]]),
          level = 0.95,
          linetype = "dashed",
          linewidth = 0.6
        )
    }

    p_pcoa <- p_pcoa +
      geom_point(size = 3, alpha = 0.85) +
      labs(
        title = p_title,
        x = paste0("PCoA1 (", var_exp[1], "%)"),
        y = paste0("PCoA2 (", var_exp[2], "%)"),
        color = group_var,
        shape = group_var
      ) +
      theme_bw(base_size = 11) +
      theme(
        plot.title = element_text(hjust = 0.5, size = 9),
        legend.position = "bottom"
      ) +
      scale_color_brewer(palette = "Set1") +
      scale_shape_manual(values = c(16, 17, 15, 18, 8, 3, 4, 7, 9, 10)[seq_along(unique(grp))])

    if (group_var == "Treatment") {
      p_pcoa <- p_pcoa +
        scale_color_brewer(
          palette = "Set1",
          labels = treat_labels
        ) +
        scale_shape_manual(
          values = c(16, 17, 15, 18, 8, 3, 4, 7, 9, 10)[seq_along(unique(grp))],
          labels = treat_labels
        )
    }

    ggsave(
      file.path(out_dir, "beta", paste0(out_prefix, "_", dist_method, "_pcoa.png")),
      p_pcoa,
      width = 6,
      height = 5.5
    )

    results[[dist_method]] <- list(
      permanova = as.data.frame(perm),
      betadisper = disp_df,
      plot = p_pcoa
    )
  }

  xl_sheets <- list(
    PERMANOVA_bray    = results$bray$permanova,
    PERMDISP_bray     = results$bray$betadisper,
    PERMANOVA_jaccard = results$jaccard$permanova,
    PERMDISP_jaccard   = results$jaccard$betadisper
  )

  write_xlsx(
    xl_sheets,
    file.path(out_dir, "beta", paste0(out_prefix, "_beta_stats.xlsx"))
  )

  message("  [OK] Beta diversity saved: ", out_prefix)
  invisible(results)
}


# ── 5. RUN DIVERSITY ANALYSES ─────────────────────────────────────

# ═══════════════════════════════════════
# LOOP 1 — DIVERSITY ANALYSES
# ═══════════════════════════════════════
for (ds_name in names(datasets)) {

  physeq  <- datasets[[ds_name]]
  out_dir <- file.path(out_dir_base, ds_name)   # "diversity_results_18S/all" o ".../filtered"
  dir.create(file.path(out_dir, "alpha"), showWarnings = FALSE, recursive = TRUE)
  dir.create(file.path(out_dir, "beta"),  showWarnings = FALSE, recursive = TRUE)

  message("\n╔══════════════════════════════════════╗")
  message("  DATASET: ", if (ds_name == "all") "All taxa" else "Anthozoa filtered")
  message("╚══════════════════════════════════════╝\n")

  # ── MAIN EXECUTION ──────────────────────────────────────────────
  message("\n══════════════════════════════════════════════════════")
  message("Running global comparisons...")
  message("══════════════════════════════════════════════════════\n")

  # ── Global ──────────────────────────────────────────────
  run_alpha(physeq, "Especie",   "All samples - Species",    "all_species")
  run_alpha(physeq, "Treatment", "All samples - Health",     "all_health")
  run_alpha(physeq, "Zona",      "All samples - Zone",       "all_zone")

  run_beta(physeq, "Especie",   "All samples - Species",    "all_species")
  run_beta(physeq, "Treatment", "All samples - Health",     "all_health")
  run_beta(physeq, "Zona",      "All samples - Zone",        "all_zone")

  # ── Species ──────────────────────────────────────
  species_levels <- sort(unique(as.character(sample_data(physeq)$Especie)))

  for (sp in species_levels) {
    ps_sp <- subset_by_value(physeq, "Especie", sp)

    if (nsamples(ps_sp) < 4) next

    message("\n[Species] ", sp)

    # Alpha
    run_alpha(
      ps_sp,
      "Treatment",
      paste(sp, " - Health status"),
      paste0(safe_label(sp), "_health")
    )

    run_alpha(
      ps_sp,
      "Zona",
      paste(sp, " - Zone"),
      paste0(safe_label(sp), "_zone")
    )

    # Beta
    run_beta(
      ps_sp,
      "Treatment",
      paste(sp, " - Health status"),
      paste0(safe_label(sp), "_health")
    )

    run_beta(
      ps_sp,
      "Zona",
      paste(sp, " - Zone"),
      paste0(safe_label(sp), "_zone")
    )

    # ── Species × zone ────────────────
    zone_levels <- sort(unique(as.character(sample_data(ps_sp)$Zona)))

    for (zo in zone_levels) {

      ps_sp_zo <- subset_by_value(ps_sp, "Zona", zo)

      if (nsamples(ps_sp_zo) < 4) next

      run_alpha(
        ps_sp_zo,
        "Treatment",
        paste(sp, zo, "Health status", sep = " - "),
        paste0(safe_label(sp), "_", safe_label(zo), "_health")
      )

      run_beta(
        ps_sp_zo,
        "Treatment",
        paste(sp, zo, "Health status", sep = " - "),
        paste0(safe_label(sp), "_", safe_label(zo), "_health")
      )
    }
  }
  message("\n══════════════════════════════════════════════════════")
  message("All done! Results saved in: ", normalizePath(out_dir))
  message("══════════════════════════════════════════════════════\n")
}


# ══════════════════════════════════════════════════════════════════════════════
# LOOP 2 — SUMMARY PANEL: Alpha diversity (Shannon)
# ══════════════════════════════════════════════════════════════════════════════

for (ds_name in names(datasets)) {

  physeq  <- datasets[[ds_name]]
  out_dir <- file.path(out_dir_base, ds_name)

  message("Generating summary panel (Shannon index)...")



  panel_plots <- list()

  sdata_full <- as.data.frame(sample_data(physeq))

  rich_full <- estimate_richness(physeq, measures = "Shannon")
  rich_full$Sample <- rownames(rich_full)

  rich_full <- merge(rich_full, sdata_full,
                    by.x = "Sample",
                    by.y = "row.names",
                    all.x = TRUE,
                    sort = FALSE)

  # Helper labels 
  safe_labels <- function(x) {
    x <- as.character(x)
    x[x == "malo"] <- "Poor"
    x[x == "intermedio"] <- "Intermediate"
    x[x == "bueno"] <- "Healthy"
    x
  }

  # Layout control 
  ncols <- 3

  # Overview plots 
  overview_groups <- list(
    list(var = "Treatment", label = "All samples - Health status"),
    list(var = "Especie",   label = "All samples - Species"),
    list(var = "Zona",      label = "All samples - Zone")
  )

  for (og in overview_groups) {
    
    df_tmp <- rich_full
    df_tmp$Group <- df_tmp[[og$var]]
    
    p_tmp <- ggplot(df_tmp, aes(x = Group, y = Shannon, fill = Group)) +
      geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.5) +
      geom_jitter(width = 0.15, size = 1.5, alpha = 0.6) +
      scale_fill_brewer(palette = "Set2") +
      labs(title = og$label, x = NULL, y = "Shannon Index") +
      theme_bw(base_size = 10) +
      theme(
        legend.position = "none",
        axis.text.x = element_text(angle = 30, hjust = 1),
        plot.title = element_text(hjust = 0.5, size = 9)
      )
    
    panel_plots[[length(panel_plots) + 1]] <- p_tmp
  }

  # Species × treatment 
  for (sp in unique(rich_full$Especie)) {
    
    df_tmp <- rich_full %>%
      filter(Especie == sp)
    
    if (length(unique(df_tmp$Treatment)) < 2) next
    
    df_tmp$Treatment <- safe_labels(df_tmp$Treatment)
    
    p_tmp <- ggplot(df_tmp, aes(x = Treatment, y = Shannon, fill = Treatment)) +
      geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.5) +
      geom_jitter(width = 0.15, size = 1.5, alpha = 0.6) +
      scale_fill_brewer(palette = "Set2") +
      labs(title = paste(sp, " - Health status"),
          x = NULL, y = "Shannon Index") +
      theme_bw(base_size = 10) +
      theme(
        legend.position = "none",
        axis.text.x = element_text(angle = 30, hjust = 1),
        plot.title = element_text(hjust = 0.5, size = 9)
      )
    
    panel_plots[[length(panel_plots) + 1]] <- p_tmp
  }

  # Species × zone × treatment 
  for (sp in unique(rich_full$Especie)) {

    df_sp <- rich_full %>%
      filter(Especie == sp)

    for (zo in unique(df_sp$Zona)) {

      df_tmp <- df_sp %>%
        filter(Zona == zo)

      if (length(unique(df_tmp$Treatment)) < 2) next

      df_tmp$Treatment <- safe_labels(df_tmp$Treatment)

      p_tmp <- ggplot(df_tmp, aes(x = Treatment, y = Shannon, fill = Treatment)) +
        geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.5) +
        geom_jitter(width = 0.15, size = 1.5, alpha = 0.6) +
        scale_fill_brewer(palette = "Set2") +
        labs(
          title = paste(sp, " - ", zo, " - Health status"),
          x = NULL,
          y = "Shannon Index"
        ) +
        theme_bw(base_size = 10) +
        theme(
          legend.position = "none",
          axis.text.x = element_text(angle = 30, hjust = 1),
          plot.title = element_text(hjust = 0.5, size = 9)
        )

      panel_plots[[length(panel_plots) + 1]] <- p_tmp
    }
  }

  # Export 
  if (length(panel_plots) > 0) {
    
    out_panel <- file.path(out_dir, "alpha_summary_panel_Shannon.pdf")
    
    pdf(out_panel,
        width  = ncols * 4,
        height = ceiling(length(panel_plots) / ncols) * 4)
    
    do.call(grid.arrange, c(panel_plots, ncol = ncols))
    
    dev.off()
    
    message("Summary panel saved: alpha_summary_panel_Shannon.pdf")
  }

  message("\nDone.\n")
}


# ── 6. RUN PERMANOVA ANALYSES ─────────────────────────────────────

# ═══════════════════════════════════════
# LOOP 3 — GLOBAL MULTIFACTORIAL PERMANOVA
# Tests: Especie * Zona * Treatment
# Includes global model + marginal effects
# ═══════════════════════════════════════

run_global_permanova <- function(physeq) {

  df_meta <- as.data.frame(sample_data(physeq))
  
  otu <- as(otu_table(physeq), "matrix")
  if (!taxa_are_rows(physeq)) otu <- t(otu)
  otu <- t(otu)  
  
  results <- list()
  
  for (dist_method in c("bray", "jaccard")) {
    
    message("  Distance: ", dist_method)
    
    d <- vegdist(otu,
                method = dist_method,
                binary = (dist_method == "jaccard"))
    
    df_meta <- data.frame(sample_data(physeq), stringsAsFactors = FALSE)
    df_meta <- df_meta[rownames(otu), , drop = FALSE]

    df_meta$Especie  <- as.factor(df_meta$Especie)
    df_meta$Zona     <- as.factor(df_meta$Zona)
    df_meta$Treatment <- as.factor(df_meta$Treatment)
    
    set.seed(42)
    perm <- adonis2(
    d ~ Especie * Zona * Treatment,
    data = df_meta,
    permutations = 999
    )
    
    bd <- betadisper(d, df_meta$Treatment)
    disp <- permutest(bd, permutations = 999)
    
    disp_df <- data.frame(
      Source = rownames(disp$tab),
      disp$tab
    )
    
    results[[dist_method]] <- list(
      permanova = as.data.frame(perm),
      betadisper = disp_df
    )
  }

  write_xlsx(
    list(
      PERMANOVA_bray    = results$bray$permanova,
      PERMANOVA_jaccard = results$jaccard$permanova,
      PERMDISP_bray     = results$bray$betadisper,
      PERMDISP_jaccard  = results$jaccard$betadisper
    ),
    file.path(out_dir, "beta", "global_multifactorial_PERMANOVA.xlsx")
  )
  
  message("  [OK] Global multifactorial PERMANOVA saved")
  
  invisible(results)
}


run_global_permanova_marginal <- function(physeq) {

  message("\nRunning GLOBAL marginal PERMANOVA...")

  otu <- as(otu_table(physeq), "matrix")
  if (!taxa_are_rows(physeq)) otu <- t(otu)
  otu <- t(otu)

  d_list <- list()

  for (dist_method in c("bray", "jaccard")) {

    message("  Distance: ", dist_method)

    d <- vegdist(otu,
                method = dist_method,
                binary = (dist_method == "jaccard"))

    df_meta <- data.frame(sample_data(physeq))
    df_meta <- as.data.frame(df_meta)
    df_meta <- df_meta[rownames(otu), , drop = FALSE]
    df_meta <- df_meta[, sapply(df_meta, function(x) !is.list(x)), drop = FALSE]

    df_meta$Especie   <- factor(df_meta$Especie)
    df_meta$Zona      <- factor(df_meta$Zona)
    df_meta$Treatment <- factor(df_meta$Treatment)

    df_meta <- droplevels(df_meta)

    set.seed(42)

    perm_margin <- adonis2(
      d ~ Especie + Zona + Treatment,
      data = df_meta,
      by = "margin",
      permutations = 999
    )

    d_list[[dist_method]] <- as.data.frame(perm_margin)
  }

  write_xlsx(
    list(
      PERMANOVA_margin_bray    = d_list$bray,
      PERMANOVA_margin_jaccard = d_list$jaccard
    ),
    file.path(out_dir, "beta", "global_PERMANOVA_marginal.xlsx")
  )

  message("  [OK] Marginal PERMANOVA saved")

  invisible(d_list)
}


# Run multifactorial PERMANOVA
for (ds_name in names(datasets)) {

  physeq  <- datasets[[ds_name]]
  out_dir <- file.path(out_dir_base, ds_name)

  message("\nRunning GLOBAL PERMANOVA for: ", ds_name)

  global_perm <- run_global_permanova(physeq)
  global_perm_margin <- run_global_permanova_marginal(physeq)
}

