# ══════════════════════════════════════════════════════════════════════════════
# BUBBLE PLOT: Mean Relative Abundance (bubble size) + Prevalence (outer ring)
# ══════════════════════════════════════════════════════════════════════════════

library(phyloseq)
library(ggplot2)
library(dplyr)
library(tidyr)
library(stringr)
library(scales)

# ── Parameters ───────────────────────────────────────────────────────────────
MAX_BUBBLE_SIZE <- 18

# ── Mapping zones to locality ────────────────────────────────────────────────
zona_to_location <- c(
  "Los Gigantes"       = "Tenerife",
  "Santa Úrsula"      = "Tenerife",
  "Gran Canaria 1"    = "Gran Canaria",
  "Gran Canaria 2"    = "Gran Canaria"
)

location_colors <- c(
  "Tenerife"     = "#d4e8ff",
  "Gran Canaria" = "#ffd4d4"
)


# ── 1. Aggregate at Order level and compute relative abundance ───────────────
ps_order <- tax_glom(physeq_filtered, taxrank = "Order")
ps_rel   <- transform_sample_counts(ps_order, function(x) 100 * x / sum(x))

df_melt <- psmelt(ps_rel) %>%
  filter(!is.na(Order), Order != "") %>%
  mutate(
    Order    = str_wrap(Order, 30),
    Division   = ifelse(is.na(Division) | Division == "", "Unknown", Division),
    Location = zona_to_location[Zona]
  )


# ── 2. Division color palette ──────────────────────────────────────────────────
phyla_all <- sort(unique(df_melt$Division))
n_phyla   <- length(phyla_all)

extended_palette <- c(
  "#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00",
  "#A65628", "#F781BF", "#999999", "#66C2A5", "#FC8D62",
  "#8DA0CB", "#E78AC3", "#A6D854", "#FFD92F", "#B3B3B3",
  "#1B9E77", "#D95F02", "#7570B3", "#E7298A", "#E6AB02"
)

if (n_phyla > length(extended_palette)) {
  extra <- hcl(
    h = seq(0, 360, length.out = n_phyla - length(extended_palette) + 1)[-1],
    c = 80, l = 55
  )
  extended_palette <- c(extended_palette, extra)
}

division_colors <- setNames(extended_palette[seq_len(n_phyla)], phyla_all)


# ── 3. Plot function ─────────────────────────────────────────
make_bubble_plot <- function(df_full, x_var, x_levels, x_labels = NULL,
                             title_str, fname) {

  # ── Mean abundance ─────────────────────────────────────────────────────────
  df_abund <- df_full %>%
    group_by(Division, Order, .data[[x_var]]) %>%
    summarise(MeanAbund = mean(Abundance, na.rm = TRUE), .groups = "drop")

  # ── Prevalence  ────────────────────────────
  df_prev <- df_full %>%
    group_by(Order, .data[[x_var]]) %>%
    summarise(
      Prevalence = 100 * mean(Abundance > 0, na.rm = TRUE),
      .groups = "drop"
    )

  df_bubble <- left_join(df_abund, df_prev, by = c("Order", x_var))

  # ── Select top orders ──────────────────────────────────────────────────────
  orders_keep <- df_bubble %>%
    group_by(Order) %>%
    summarise(global_mean = mean(MeanAbund)) %>%
    slice_max(global_mean, n = 15) %>%
    pull(Order)

  df_bubble <- df_bubble %>%
    filter(Order %in% orders_keep)

  # ── Sort by the y-axis ──────────────────────────────────────────────────────────
  order_levels <- df_bubble %>%
    group_by(Order) %>%
    summarise(global_mean = mean(MeanAbund)) %>%
    arrange(global_mean) %>%
    pull(Order)

  df_bubble <- df_bubble %>%
    mutate(
      Order = factor(Order, levels = order_levels),
      x_fac = factor(.data[[x_var]], levels = x_levels)
    )

  # ── Background bands ───────────────────────────────────────────────────────
  band_df <- data.frame(
    x_fac = factor(x_levels, levels = x_levels),
    xnum  = seq_along(x_levels)
  )

  if (x_var == "Zona") {
    band_df$Location <- zona_to_location[x_levels]
    band_df$fill     <- location_colors[band_df$Location]
  } else {
    alt_cols <- c("#f0f4ff", "#fff4f0", "#f0fff4")
    band_df$fill <- alt_cols[seq_along(x_levels) %% length(alt_cols) + 1]
    band_df$Location <- NA
  }

  band_df <- band_df %>%
    mutate(xmin = xnum - 0.5, xmax = xnum + 0.5)

  df_plot <- df_bubble %>% filter(MeanAbund > 0)
  df_rings <- df_bubble %>% filter(Prevalence > 0)

  # ── Plot ───────────────────────────────────────────────────────────────────
  p <- ggplot() +

    # Background bands
    geom_rect(
      data = band_df,
      aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
      fill  = band_df$fill,
      inherit.aes = FALSE, alpha = 0.6
    ) +

    # Dummy Island legend
    geom_rect(
      data = band_df %>% filter(!is.na(Location)),
      aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = Location),
      alpha = 0, inherit.aes = FALSE
    ) +
    scale_fill_manual(
      name   = "Island",
      values = location_colors
    ) +

    #── Outer ring (Prevalence) ───────────────────────────────────────────────
    geom_point(
    data  = df_rings,
    aes(
        x = x_fac,
        y = Order,
        size = Prevalence,
        colour = Division,
        fill = after_scale(alpha(colour, 0.15))
    ),
    shape = 21,
    stroke = 0.8
    ) +

    # Inner bubble (Abundance)
    geom_point(
      data = df_plot,
      aes(x = x_fac, y = Order, size = MeanAbund, colour = Division),
      alpha = 0.85
    ) +

    # Scales and labels
    scale_size_continuous(
      name   = "Mean Relative\nAbundance (%)",
      range  = c(1, MAX_BUBBLE_SIZE),
      breaks = c(1, 5, 10, 20, 40)
    ) +
    scale_colour_manual(values = division_colors) +

    {
      if (!is.null(x_labels)) scale_x_discrete(labels = x_labels)
      else scale_x_discrete()
    } +

    # Title and legend
     labs(title = title_str, x = NULL, y = "Order") +
    labs(title = title_str, x = NULL, y = "Order") +
    theme_bw(base_size = 11) +
    theme(
      axis.text.x = element_text(angle = 40, hjust = 1, size = 9),
      axis.text.y = element_text(size = 8),
      legend.position = "right",
      legend.box = "vertical",
      legend.text = element_text(size = 8),
      legend.key.size = unit(0.45, "cm"),
      plot.title = element_text(hjust = 0.5, size = 12, face = "italic"),
      panel.grid.major = element_line(colour = "grey88"),
      panel.grid.minor = element_blank()
    ) +

    guides(
      colour = guide_legend(ncol = 1, override.aes = list(size = 4)),
      size   = guide_legend(ncol = 1),
      fill   = guide_legend(ncol = 1, override.aes = list(alpha = 0.6, fill = location_colors[c("Gran Canaria", "Tenerife")])),
    )

  ggsave(fname, p, width = 10, height = 9, dpi = 300)
  message("[OK] Saved: ", fname)
  invisible(p)
}

# ── 4. Execution loop ─────────────────────────────────────────────────────────

zone_levels_ordered <- c(
  "Los Gigantes",
  "Santa Úrsula",
  "Gran Canaria 1",
  "Gran Canaria 2"
)

for (sp in c("Leptogorgia viminalis", "Leptogorgia ruberrima")) {

  sp_id  <- species_short[sp]
  df_sp  <- df_melt %>% filter(Especie == sp)

  message("\n── ", sp, " ──────────────────────────────────────────")

  zones_present <- intersect(zone_levels_ordered, unique(df_sp$Zona))

  make_bubble_plot(
    df_full   = df_sp,
    x_var     = "Zona",
    x_levels  = zones_present,
    title_str = sp,
    fname     = paste0("bubble_order_", sp_id, ".png")
  )
}