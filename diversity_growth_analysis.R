# =============================================================================
# Canopy Height Time Series Show Opposite Diversity-Growth Associations Between
# Broadleaves and Conifers in Intensively Managed Forests
# de Lame et al., Remote Sensing
# =============================================================================
#
# Refits the main models of the paper from the public plot-level dataset and
# writes the corresponding figures and tables:
#   Tables 2 and S1   sample descriptives
#   Table S7, Fig 3   region-wide diversity slopes (Eq. 2)
#   Figs 4 and S1     growth performance by richness and Gini class
#   Figs 6 and S2     diversity slopes along the climatic water balance
#   Table S5 (part)   joint model and models by main species; piecewise slopes
#
# Input:   data/DPR_minimal_dataset.csv, version 2
#          https://doi.org/10.5281/zenodo.25151671
# Output:  output/ (tables as CSV, figures as PNG and PDF)
# Usage:   source("diversity_growth_analysis.R") from the repository folder
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)      # >= 3.5.0
  library(patchwork)
  library(fixest)       # results of the paper: version 0.14.2
})

DATA_PATH <- "data/DPR_minimal_dataset.csv"
OUT_DIR   <- "output"
if (!file.exists(DATA_PATH))
  stop("Not found: ", DATA_PATH, "\nDownload DPR_minimal_dataset.csv (version 2) from ",
       "https://doi.org/10.5281/zenodo.25151671 and place it in the data/ folder.")
if (packageVersion("ggplot2") < "3.5.0") stop("ggplot2 >= 3.5.0 is needed.")
dir.create(OUT_DIR, showWarnings = FALSE)

GINI_STEP  <- 0.05      # structural slopes are given per +0.05 Gini
MIN_COVER  <- 0.05      # other forest type present if it covers >= 5% of the plot
N_QUINTILE <- 5
MIN_CLASS  <- 100       # classes with fewer plots are not drawn (Figs 4, S1)
MIN_CELL   <- 20        # cells with fewer plots are not drawn (Figs 6, S2)

save_table <- function(x, name) write.csv(x, file.path(OUT_DIR, name), row.names = FALSE)
save_fig   <- function(fig, name, height, width = 180 / 25.4) {
  ggsave(file.path(OUT_DIR, paste0(name, ".png")), fig, width = width, height = height,
         dpi = 500, bg = "white")
  ggsave(file.path(OUT_DIR, paste0(name, ".pdf")), fig, width = width, height = height,
         device = cairo_pdf)
}

# =============================================================================
# 1. DATA
# =============================================================================
d <- read.csv(DATA_PATH, stringsAsFactors = FALSE)

needed <- c("cell_id", "forest_type", "main_species", "delta_cm_yr", "h0_m", "species_richness",
            "height_gini", "other_type_share", "altitude_z", "eastness_z", "tpi100_z", "twi_z",
            "swc_z", "trophic_level_z", "water_balance_mm")
if (!all(needed %in% names(d)))
  stop("Missing column(s): ", paste(setdiff(needed, names(d)), collapse = ", "),
       ". Version 2 of the dataset is needed.")

d <- d %>%
  mutate(h0_z  = as.numeric(scale(h0_m)),
         gini  = height_gini / GINI_STEP,                     # slopes per +0.05 Gini
         share = other_type_share,
         share_broadleaf = if_else(forest_type == "broadleaf", share, 0),   # pooled models:
         share_conifer   = if_else(forest_type == "conifer",   share, 0),   # one share term per type
         mixture = case_when(species_richness == 1 ~ "single",
                             share >= MIN_COVER    ~ "cross",
                             TRUE                  ~ "same"))

SITE  <- c("h0_z", "altitude_z", "eastness_z", "tpi100_z", "twi_z", "swc_z", "trophic_level_z")
TYPES <- c("broadleaf", "conifer")

# =============================================================================
# 2. SAMPLE DESCRIPTIVES -- Tables 2 and S1
# =============================================================================
mean_sd <- function(x, digits) sprintf("%.*f \u00b1 %.*f", digits, mean(x), digits, sd(x))

describe <- function(df) {
  df %>% summarise(
    plots             = n(),
    species_richness  = mean_sd(species_richness, 2),
    single_species_pct = round(100 * mean(mixture == "single")),
    same_type_pct     = round(100 * mean(mixture == "same")),
    cross_type_pct    = round(100 * mean(mixture == "cross")),
    other_type_share_in_cross_pct = mean_sd(100 * share[mixture == "cross"], 0),
    height_gini       = mean_sd(height_gini, 3),
    h0_m              = mean_sd(h0_m, 1),
    delta_cm_yr       = mean_sd(delta_cm_yr, 1), .groups = "drop")
}
table_2 <- bind_rows(
  d %>% group_by(forest_type) %>% describe(),
  d %>% describe() %>% mutate(forest_type = "all plots", .before = 1))
table_s1 <- d %>% group_by(forest_type, main_species) %>% describe() %>%
  arrange(forest_type, desc(plots))
save_table(table_2,  "table_2.csv")
save_table(table_s1, "table_S1.csv")

# =============================================================================
# 3. REGION-WIDE MODELS (Eq. 2) -- Table S7 and Figure 3
# =============================================================================
# delta ~ diversity + site + initial height [+ other-type share] | cell + main species
# Standard errors clustered by 5-km cell. fixest drops the plots that are alone
# in their cell (fixed-effect singletons): 7 plots in the forest-type models,
# 6 in the pooled models.

fixed_effects <- function(df) if (n_distinct(df$main_species) > 1) "cell_id + main_species" else "cell_id"

fit_model <- function(df, terms, response = "delta_cm_yr") {
  f <- as.formula(paste(response, "~", paste(terms, collapse = " + "), "|", fixed_effects(df)))
  feols(f, data = df, cluster = ~ cell_id, notes = FALSE, warn = FALSE)
}

# Residuals aligned with the rows of df (NA for dropped singletons)
residuals_of <- function(df, terms, response) {
  m <- fit_model(df, terms, response)
  out <- rep(NA_real_, nrow(df))
  out[obs(m)] <- resid(m)
  out
}

# Partial correlation: both variables residualized on all other terms
partial_r <- function(df, x, controls) {
  cor(residuals_of(df, controls, "delta_cm_yr"), residuals_of(df, controls, x), use = "complete.obs")
}

slope_of <- function(m, x) {
  b <- unname(coef(m)[x]); s <- unname(se(m)[x])
  tibble(slope = b, se = s, ci_low = b - 1.96 * s, ci_high = b + 1.96 * s, n = nobs(m))
}

pool_data <- function(pool) if (pool == "pooled") d else d[d$forest_type == pool, ]

controls_of <- function(pool, model) {
  if (model == "base") return(SITE)
  c(SITE, if (pool == "pooled") c("share_broadleaf", "share_conifer") else "share")
}

region_slope <- function(pool, diversity, model) {
  df       <- pool_data(pool)
  controls <- controls_of(pool, model)
  full     <- fit_model(df, c(diversity, controls))
  reduced  <- fit_model(df, controls)
  r2_full    <- unname(r2(full, "r2"))
  r2_reduced <- unname(r2(reduced, "r2"))
  r2_fixed   <- 1 - (1 - r2_reduced) / (1 - unname(r2(reduced, "wr2")))   # fixed effects alone
  slope_of(full, diversity) %>%
    mutate(pool = pool, diversity = diversity, model = model, .before = 1) %>%
    mutate(partial_r          = partial_r(df, diversity, controls),
           fixed_effects_pct  = 100 * r2_fixed,
           covariates_pct     = 100 * (r2_reduced - r2_fixed),
           diversity_pct      = 100 * (r2_full - r2_reduced),
           r2_pct             = 100 * r2_full)
}

POOLS       <- c("pooled", TYPES)
DIVERSITIES <- c("species_richness", "gini")
grid <- expand_grid(diversity = DIVERSITIES, pool = POOLS, model = c("base", "share_adjusted"))
region <- bind_rows(Map(region_slope, grid$pool, grid$diversity, grid$model))
print(as.data.frame(region %>% mutate(across(where(is.double), ~ round(.x, 3)))))
save_table(region, "region_wide_slopes.csv")                                   # Fig 3, both models
save_table(filter(region, model == "share_adjusted"), "table_S7.csv")

# ---- Figure style --------------------------------------------------------------
TYPE_COL <- c(broadleaf = "#BD5630", conifer = "darkgreen", pooled = "grey25")
TYPE_LAB <- c(broadleaf = "Broadleaf", conifer = "Conifer", pooled = "All plots")
Y_GROWTH <- "Growth performance \u03b4 (cm/yr)"
X_LAB    <- c(species_richness = "Canopy species richness", gini = "Height Gini")
UNIT_LAB <- c(species_richness = "per additional species", gini = "per +0.05 Gini")
number   <- function(...) scales::label_number(style_negative = "minus", ...)

theme_paper <- function(base = 9) {
  theme_bw(base_size = base) +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major = element_line(colour = "grey92", linewidth = 0.3),
          panel.border     = element_rect(colour = "grey20", fill = NA, linewidth = 0.4),
          axis.ticks       = element_line(colour = "grey20", linewidth = 0.3),
          axis.text        = element_text(colour = "grey15", size = base - 1),
          axis.title       = element_text(colour = "grey10", size = base),
          legend.title     = element_text(size = base - 0.5, face = "bold"),
          legend.text      = element_text(size = base - 1),
          legend.key.size  = unit(0.4, "cm"),
          plot.margin      = margin(4, 6, 4, 4),
          plot.tag.location = "panel", plot.tag.position = c(0, 1),
          plot.tag         = element_text(size = base, hjust = -0.25, vjust = 1.5))
}
zero_line <- function() geom_hline(yintercept = 0, linetype = "dashed", colour = "grey30", linewidth = 0.3)

# ---- Figure 3 ------------------------------------------------------------------
fig3_data <- region %>%
  mutate(y = match(pool, c("conifer", "broadleaf", "pooled")),
         fill_key = if_else(model == "base", "open", pool))
row_labels <- fig3_data %>% distinct(pool, y, n) %>% arrange(y) %>%
  mutate(label = sprintf("%s\n(n = %s)", TYPE_LAB[pool], format(n, big.mark = ",", trim = TRUE)))

fig3_panel <- function(div, tag) {
  p    <- filter(fig3_data, diversity == div)
  band <- p %>% select(pool, y, model, slope) %>% pivot_wider(names_from = model, values_from = slope)
  ggplot(p) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = 2.5, ymax = Inf, fill = "grey97") +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey30", linewidth = 0.3) +
    geom_segment(data = band, aes(x = base, xend = share_adjusted, y = y, yend = y, colour = pool),
                 linewidth = 3.6, alpha = 0.22, lineend = "round", show.legend = FALSE) +
    geom_linerange(aes(xmin = ci_low, xmax = ci_high, y = y, colour = pool),
                   linewidth = 0.5, show.legend = FALSE) +
    geom_point(aes(slope, y, colour = pool, fill = fill_key, shape = model), size = 2.4, stroke = 0.65) +
    scale_colour_manual(values = TYPE_COL, guide = "none") +
    scale_fill_manual(values = c(TYPE_COL, open = "white"), guide = "none") +
    scale_shape_manual(values = c(base = 21, share_adjusted = 21), name = "Other-type\nshare",
                       labels = c(base = "Not controlled", share_adjusted = "Controlled"),
                       guide = guide_legend(override.aes = list(fill = c("white", "grey25"),
                                                                colour = "grey25"))) +
    scale_x_continuous(labels = number(accuracy = 1), expand = expansion(mult = 0.08)) +
    scale_y_continuous(breaks = row_labels$y, labels = row_labels$label,
                       limits = c(0.45, 3.55), expand = c(0, 0)) +
    labs(x = paste0(Y_GROWTH, "\n", UNIT_LAB[[div]]), y = NULL, tag = tag) +
    theme_paper() +
    theme(plot.tag = element_text(hjust = 0, vjust = -0.5), plot.margin = margin(12, 6, 4, 4))
}
fig3 <- (fig3_panel("species_richness", "(a)") |
           (fig3_panel("gini", "(b)") +
              theme(axis.text.y = element_blank(), axis.ticks.y = element_blank()))) +
  plot_layout(guides = "collect")
save_fig(fig3, "figure_3", height = 2.05)

# =============================================================================
# 4. GROWTH PERFORMANCE BY DIVERSITY CLASS -- Figures 4 and S1
# =============================================================================
# Fig 4: growth performance adjusted for site, initial height, cell and main
# species (not for the other-type share). Fig S1: raw values.
d$adjusted <- residuals_of(d, SITE, "delta_cm_yr") + mean(d$delta_cm_yr)
d$gini_class <- round(round(d$height_gini / GINI_STEP) * GINI_STEP, 2)        # class centre

class_means <- function(value) {
  one <- function(diversity, x) {
    long <- bind_rows(mutate(d, group = "pooled"), mutate(d, group = forest_type))
    long$x <- long[[x]]; long$value <- long[[value]]
    long %>% filter(!is.na(value)) %>% group_by(group, x) %>%
      summarise(n = n(), mean = mean(value), se = sd(value) / sqrt(n()), share = mean(share),
                .groups = "drop") %>%
      filter(n >= MIN_CLASS) %>% mutate(diversity = diversity)
  }
  bind_rows(one("species_richness", "species_richness"),
            one("gini", "gini_class") %>% filter(x >= 0.05 - 1e-6, x <= 0.40 + 1e-6)) %>%
    group_by(diversity, x) %>% filter(any(group != "pooled")) %>% ungroup() %>%
    mutate(group = factor(group, names(TYPE_COL)))
}

figure_classes <- function(means, y_label) {
  y_range   <- range(means$mean - 1.96 * means$se, means$mean + 1.96 * means$se, 0)
  share_max <- max(means$share)
  column <- function(div, tags, first) {
    m    <- filter(means, diversity == div)
    step <- if (div == "gini") GINI_STEP else 1
    x_scale <- scale_x_continuous(
      breaks = seq(min(m$x), max(m$x), by = step), minor_breaks = NULL,
      labels = number(accuracy = if (div == "gini") 0.01 else 1),
      limits = range(m$x) + c(-0.6, 0.6) * step, expand = c(0, 0))
    no_y <- if (first) theme() else
      theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank())
    top <- ggplot(m, aes(x, mean, colour = group, fill = group)) +
      zero_line() +
      geom_ribbon(aes(ymin = mean - 1.96 * se, ymax = mean + 1.96 * se), alpha = 0.18, colour = NA,
                  show.legend = FALSE) +
      geom_line(linewidth = 0.8) +
      geom_point(size = 1.6, show.legend = FALSE) +
      scale_colour_manual(values = TYPE_COL, labels = TYPE_LAB, name = "Forest type") +
      scale_fill_manual(values = TYPE_COL, guide = "none") +
      scale_y_continuous(labels = number()) + x_scale +
      coord_cartesian(ylim = y_range) + labs(y = y_label, tag = tags[1]) + theme_paper() +
      theme(axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank()) +
      no_y
    strip <- ggplot(m, aes(x, share, colour = group)) +
      geom_line(linewidth = 0.7, show.legend = FALSE) +
      scale_colour_manual(values = TYPE_COL) +
      scale_y_continuous(labels = scales::label_percent(accuracy = 1), limits = c(0, share_max),
                         breaks = scales::breaks_pretty(3), expand = expansion(mult = c(0, 0.05))) +
      x_scale + labs(x = X_LAB[[div]], y = "Other-type\nshare", tag = tags[2]) + theme_paper() + no_y
    top / strip + plot_layout(heights = c(1, 0.38))
  }
  wrap_plots(column("species_richness", c("(a)", "(c)"), TRUE),
             column("gini", c("(b)", "(d)"), FALSE), nrow = 1) + plot_layout(guides = "collect")
}

means_adjusted <- class_means("adjusted")
means_raw      <- class_means("delta_cm_yr")
save_table(means_adjusted, "figure_4_class_means.csv")
save_table(means_raw,      "figure_S1_class_means.csv")
save_fig(figure_classes(means_adjusted, "Adjusted growth performance \u03b4 (cm/yr)"),
         "figure_4", height = 3.9)
save_fig(figure_classes(means_raw, Y_GROWTH), "figure_S1", height = 3.9)

# =============================================================================
# 5. CLIMATIC WATER BALANCE -- Figures 6 and S2
# =============================================================================
# Cells holding plots of a forest type are split into quintiles of water
# balance, and the share-adjusted model is refitted within each quintile.
water_balance_models <- function(type, diversity) {
  df    <- d[d$forest_type == type, ]
  cells <- distinct(df, cell_id, water_balance_mm)
  edges <- unname(quantile(cells$water_balance_mm, seq(0, 1, length.out = N_QUINTILE + 1)))
  df$quintile <- as.integer(cut(df$water_balance_mm, edges, include.lowest = TRUE, labels = FALSE))
  controls <- c(SITE, "share")

  quintiles <- bind_rows(lapply(seq_len(N_QUINTILE), function(q) {
    dq <- df[df$quintile == q, ]
    slope_of(fit_model(dq, c(diversity, controls)), diversity) %>%
      mutate(forest_type = type, quintile = q, mean_mm = mean(dq$water_balance_mm),
             low_mm = edges[q], high_mm = edges[q + 1], .before = 1)
  }))
  # one slope per cell, from the residuals of the share-adjusted model
  df$ry <- residuals_of(df, controls, "delta_cm_yr")
  df$rx <- residuals_of(df, controls, diversity)
  cell_slopes <- df %>% filter(!is.na(rx), !is.na(ry)) %>%
    group_by(cell_id) %>%
    summarise(forest_type = type, water_balance_mm = first(water_balance_mm), n = n(),
              slope = sum(rx * ry) / sum(rx^2), .groups = "drop") %>%
    filter(n >= MIN_CELL, is.finite(slope))
  list(quintiles = quintiles, cells = cell_slopes)
}

# above: quintiles whose "n = " label is drawn above the band (below otherwise)
figure_water_balance <- function(diversity, name, above) {
  fits      <- lapply(TYPES, water_balance_models, diversity = diversity)
  quintiles <- bind_rows(lapply(fits, `[[`, "quintiles"))
  cells     <- bind_rows(lapply(fits, `[[`, "cells"))
  save_table(quintiles, paste0(name, "_quintiles.csv"))

  ci     <- range(quintiles$ci_low, quintiles$ci_high, 0)
  y_lim  <- ci + c(-1, 1) * 0.35 * diff(ci)
  inside <- filter(cells, slope >= y_lim[1], slope <= y_lim[2])
  message(name, ": ", nrow(cells) - nrow(inside), " of ", nrow(cells), " cell slopes outside the y-axis")

  quintiles <- quintiles %>%
    mutate(x     = mean_mm + if_else(forest_type == "conifer", -1.5, 1.5),    # separates the two series
           up    = unname(mapply(function(t, q) q %in% above[[t]], forest_type, quintile)),
           lab_y = if_else(up, ci_high, ci_low) + if_else(up, 1, -1) * 0.012 * diff(y_lim))

  fig <- ggplot(quintiles, aes(colour = forest_type, fill = forest_type)) +
    zero_line() +
    geom_point(data = inside, aes(water_balance_mm, slope), size = 1.1, alpha = 0.18, stroke = 0,
               show.legend = FALSE) +
    geom_rect(aes(xmin = low_mm, xmax = high_mm, ymin = ci_low, ymax = ci_high), alpha = 0.20,
              colour = NA, show.legend = FALSE) +
    geom_linerange(aes(x = x, ymin = ci_low, ymax = ci_high), linewidth = 0.75, show.legend = FALSE) +
    geom_point(aes(x, slope), shape = 21, colour = "white", size = 2.8, stroke = 0.7) +
    geom_text(aes(x, lab_y, label = paste("n =", n), vjust = if_else(up, 0, 1)), size = 1.83,
              fontface = "bold", show.legend = FALSE) +
    scale_colour_manual(values = TYPE_COL[TYPES], labels = TYPE_LAB[TYPES], name = "Forest type") +
    scale_fill_manual(values = TYPE_COL[TYPES], labels = TYPE_LAB[TYPES], name = "Forest type") +
    scale_x_continuous(breaks = seq(-50, 200, 50), labels = number()) +
    scale_y_continuous(labels = number()) +
    coord_cartesian(ylim = y_lim, expand = FALSE) +
    labs(x = "Growing-season climatic water balance, 2006\u20132021 (mm)",
         y = paste0(Y_GROWTH, "\n", UNIT_LAB[[diversity]])) +
    theme_paper() + theme(panel.grid.major.x = element_blank())
  save_fig(fig, name, height = 3.4)
  quintiles
}
wb_gini     <- figure_water_balance("gini", "figure_6",
                                    above = list(broadleaf = c(1, 2, 4, 5), conifer = c(2, 4)))
wb_richness <- figure_water_balance("species_richness", "figure_S2",
                                    above = list(broadleaf = 1:5, conifer = integer(0)))

# =============================================================================
# 6. ADDITIONAL MODELS -- part of Table S5, and piecewise slopes (Results 3.3)
# =============================================================================
controls <- c(SITE, "share")

joint <- bind_rows(lapply(TYPES, function(type) {
  m <- fit_model(pool_data(type), c("species_richness", "gini", controls))
  bind_rows(slope_of(m, "species_richness") %>% mutate(term = "species_richness"),
            slope_of(m, "gini") %>% mutate(term = "gini")) %>%
    mutate(model = "richness and Gini in one model", subset = type)
}))

by_species <- bind_rows(lapply(c("Spruce", "Douglas_fir", "Larch", "Pine", "Other_coniferous"), function(s) {
  df <- d[d$main_species == s, ]
  slope_of(fit_model(df, c("gini", controls)), "gini") %>%
    mutate(term = "gini", model = "Gini, by main species", subset = s,
           partial_r = partial_r(df, "gini", controls))
}))

conifers <- pool_data("conifer") %>%
  mutate(gini_below = pmin(height_gini, 0.20) / GINI_STEP,
         gini_above = pmax(height_gini - 0.20, 0) / GINI_STEP)
m_piecewise <- fit_model(conifers, c("gini_below", "gini_above", controls))
piecewise <- bind_rows(slope_of(m_piecewise, "gini_below") %>% mutate(term = "gini below 0.20"),
                       slope_of(m_piecewise, "gini_above") %>% mutate(term = "gini above 0.20")) %>%
  mutate(model = "piecewise Gini", subset = "conifer")

additional <- bind_rows(joint, by_species, piecewise) %>%
  select(model, subset, term, slope, se, ci_low, ci_high, partial_r, n)
print(as.data.frame(additional %>% mutate(across(where(is.double), ~ round(.x, 2)))))
save_table(additional, "additional_models.csv")

# =============================================================================
# 7. CHECK AGAINST THE PUBLISHED VALUES
# =============================================================================
published <- tribble(
  ~result,                                              ~published, ~value,
  "Richness slope, broadleaf, base",                     2.32, filter(region, pool == "broadleaf", diversity == "species_richness", model == "base")$slope,
  "Richness slope, conifer, base",                      -1.66, filter(region, pool == "conifer",   diversity == "species_richness", model == "base")$slope,
  "Richness slope, broadleaf, share-adjusted (S7)",      0.34, filter(region, pool == "broadleaf", diversity == "species_richness", model == "share_adjusted")$slope,
  "Richness slope, conifer, share-adjusted (S7)",       -0.38, filter(region, pool == "conifer",   diversity == "species_richness", model == "share_adjusted")$slope,
  "Richness slope, all plots, share-adjusted (S7)",     -0.07, filter(region, pool == "pooled",    diversity == "species_richness", model == "share_adjusted")$slope,
  "Gini slope, broadleaf, share-adjusted (S7)",          0.33, filter(region, pool == "broadleaf", diversity == "gini", model == "share_adjusted")$slope,
  "Gini slope, conifer, share-adjusted (S7)",           -2.32, filter(region, pool == "conifer",   diversity == "gini", model == "share_adjusted")$slope,
  "Gini slope, all plots, share-adjusted (S7)",         -0.95, filter(region, pool == "pooled",    diversity == "gini", model == "share_adjusted")$slope,
  "Gini slope, Douglas-fir (S5)",                       -4.83, filter(by_species, subset == "Douglas_fir")$slope,
  "Gini slope, spruce (S5)",                            -1.29, filter(by_species, subset == "Spruce")$slope,
  "Gini slope, conifer, joint model (S5)",              -2.36, filter(joint, subset == "conifer", term == "gini")$slope,
  "Plots, broadleaf models",                            27208, filter(region, pool == "broadleaf")$n[1],
  "Plots, conifer models",                              32628, filter(region, pool == "conifer")$n[1],
  "Plots, pooled models",                               59837, filter(region, pool == "pooled")$n[1]) %>%
  mutate(matches = abs(value - published) < 0.015)
print(as.data.frame(published %>% mutate(value = round(value, 2))))
save_table(published, "check_published_values.csv")
if (all(published$matches)) {
  message("All values match the paper.")
} else {
  warning("Some values differ from the paper: see output/check_published_values.csv. ",
          "Check the dataset version (2) and the fixest version (0.14.2).")
}

writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
message("Done. Results are in ", OUT_DIR, "/")
