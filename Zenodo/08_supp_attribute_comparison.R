# ============================================================
# 08_supp_attribute_comparison.R  (produces Table S6, Figs. S5-S7)
#
# Purpose:
#   Compare watershed attributes between sites with significant
#   DOC trends vs. non-significant sites. Two-panel analysis:
#
#   Panel A — Static watershed attributes
#     "Are trending sites inherently different kinds of places?"
#     Source: site_attributes_full.rds
#
#   Panel B — Co-occurring trend slopes
#     "Are trending DOC sites also experiencing different trajectories?"
#     Source: trajectory_biplot_table.rds (Sen slopes)
#
# Each panel: forest plot (left) + 3 key boxplots (right)
#
# Inputs:
#   data_working/plot_data/trajectory_biplot_table.rds
#   data_working/site_attributes_full.rds
#
# Outputs:
#   figures/paper/attr_panel_A.png   — static attributes
#   figures/paper/attr_panel_B.png   — co-occurring trends
#   figures/paper/attr_combined.png  — stacked A + B
#   figures/paper/attr_table_A.csv
#   figures/paper/attr_table_B.csv
# ============================================================

rm(list = ls())

suppressPackageStartupMessages({
    library(here)
    library(tidyverse)
    library(ggrepel)
    library(patchwork)
    library(cowplot)
    library(macrosheds)
})

# ============================================================
# CONFIG
# ============================================================
PATH_TRENDS <- here("data_working", "plot_data", "trajectory_biplot_table.rds")
PATH_ATTRS  <- here("data_working", "site_attributes_full.rds")
OUT_DIR     <- here("figures", "paper")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ---- Panel A: static watershed attributes ----
# ALL vars tested — used for stats table and joined_A
PANEL_A_VARS_ALL <- c(
    "geo_MgO_mean", "CaO_mean", "geo_Na2O_mean",
    "forest_perc", "wetland_perc",
    "elev_mean", "slope_mean", "swe_mean",
    "soilC_mean", "soil_pH_mean", "soil_CEC_mean",
    "ag_perc",
    "temp_mean", "ppt_mean",
    "gpp_mean", "ndvi_mean"
)

# Vars shown in forest plot — thematic blocks, effect-size ordered within block
# Geology (MgO first — only BH-significant result), Land cover, Topography/snow
PANEL_A_VARS <- c(
    "geo_MgO_mean", "CaO_mean", "geo_Na2O_mean",
    "forest_perc", "wetland_perc",
    "swe_mean", "elev_mean", "slope_mean",
    "temp_mean", "ppt_mean"
)

PANEL_A_LABELS <- c(
    geo_MgO_mean  = "Soil MgO (%)",
    CaO_mean      = "Soil CaO (%)",
    geo_Na2O_mean = "Soil Na\u2082O (%)",
    forest_perc   = "Forest cover (%)",
    wetland_perc  = "Wetland cover (%)",
    ag_perc       = "Agriculture cover (%)",
    elev_mean     = "Elevation (m)",
    slope_mean    = "Slope (\u00b0)",
    swe_mean      = "SWE (mm)",
    temp_mean     = "Mean air temp (\u00b0C)",
    ppt_mean      = "Mean precip (mm yr\u207b\u00b9)",
    soilC_mean    = "Soil C (%) \u00b9",
    soil_pH_mean  = "Soil pH \u00b9",
    soil_CEC_mean = "Soil CEC \u00b9",
    gpp_mean      = "GPP (g C m\u207b\u00b2 yr\u207b\u00b9)",
    ndvi_mean     = "NDVI"
)

LOW_COV_VARS_A <- c("soilC_mean", "soil_pH_mean", "soil_CEC_mean")  # flagged in CSV, excluded from plot

# ---- Panel B: co-occurring trend slopes ----
PANEL_B_VARS <- c(
    # Acid recovery signals
    "atm_dep_SO4_slope_sen", "pH_slope_sen", "spCond_slope_sen",
    # Climate trends
    "temp_trend", "precip_trend", "productivity_trend",
    # Hydrology
    "q_mean_slope_sen", "runoff_ratio_slope_sen",
    "q_rbi_slope_sen", "q_cv_slope_sen"
)

PANEL_B_LABELS <- c(
    temp_trend             = "Air temp. trend (\u00b0C yr\u207b\u00b9)",
    precip_trend           = "Precip. trend (mm day\u207b\u00b9 yr\u207b\u00b9)",
    productivity_trend     = "GPP trend (g C m\u207b\u00b2 yr\u207b\u00b9)",
    pH_slope_sen           = "Stream pH slope (pH units yr\u207b\u00b9)",
    spCond_slope_sen       = "Sp. cond. slope (\u03bcS cm\u207b\u00b9 yr\u207b\u00b9)",
    atm_dep_SO4_slope_sen  = "Atm. SO\u2084 dep. slope (kg ha\u207b\u00b9 yr\u207b\u00b9)",
    q_mean_slope_sen       = "Q mean slope (mm day\u207b\u00b9 yr\u207b\u00b9)",
    runoff_ratio_slope_sen = "Runoff ratio slope (yr\u207b\u00b9)",
    q_rbi_slope_sen        = "Flashiness slope (RBI yr\u207b\u00b9)",
    q_cv_slope_sen         = "Flow CV slope (yr\u207b\u00b9)"
)

# Q variables have lower site coverage — flag visually
LOW_COV_VARS_B <- c("q_mean_slope_sen", "runoff_ratio_slope_sen",
                    "q_rbi_slope_sen", "q_cv_slope_sen")

# all sig-trend sites — labeled in boxplots
focal_sites <- c("w8", "w9", "W-9", "NAVAJO", "ALBION", "GREEN4", "WS77", "WS79", "CJ", "N01B")



site_label_map <- c(
    "w8"="HBEF W8", "w9"="HBEF W9", "W-9"="Sleepers R.", "NAVAJO"="Niwot Navajo",
    "ALBION"="Niwot Albion", "GREEN4"="Niwot Green L.", "WS77"="Santee WS77",
    "WS79"="Santee WS79", "CJ"="Bonanza CJ", "N01B"="Konza Prairie"
)

group_colors <- c(
    "Sig. increase"   = "#D7191C",
    "Sig. decrease"   = "#2C7BB6",
    "Non-significant" = "grey50"
)

# ============================================================
# CONUS FILTER + LOAD
# ============================================================
site_data <- ms_load_sites()

conus_sites <- site_data %>%
    filter(!timezone_olson %in% c("Antarctica/McMurdo",
                                  "Europe/Stockholm",
                                  "America/Puerto_Rico")) %>%
    pull(site_code)

plum_sites <- site_data %>%
    filter(domain == "plum") %>%
    pull(site_code)

trends_raw <- readRDS(PATH_TRENDS) %>%
    filter(site_code %in% conus_sites) %>%
    distinct(site_code, .keep_all = TRUE)

trends <- trends_raw %>%
    mutate(
        trend_group = case_when(
            DOC_trend_reason == "ok" & DOC_trend_class == "sig_positive" ~ "Sig. increase",
            DOC_trend_reason == "ok" & DOC_trend_class == "sig_negative" ~ "Sig. decrease",
            DOC_trend_reason == "ok" & DOC_trend_class == "non_sig"      ~ "Non-significant",
            TRUE ~ NA_character_
        ),
        site_label = site_label_map[site_code]
    ) %>%
    filter(!is.na(trend_group))

cat("\nSite counts by trend group:\n")
print(trends %>% count(trend_group))

n_inc <- sum(trends$trend_group == "Sig. increase")
n_dec <- sum(trends$trend_group == "Sig. decrease")
n_non <- sum(trends$trend_group == "Non-significant")

# ============================================================
# BUILD JOINED DATASETS
# ============================================================
attrs <- readRDS(PATH_ATTRS)

joined_A <- trends %>%
    select(site_code, trend_group, site_label) %>%
    left_join(
        attrs %>% select(site_code, any_of(PANEL_A_VARS_ALL)),
        by = "site_code"
    ) %>%
    mutate(trend_group = factor(trend_group,
                                levels = c("Sig. increase", "Sig. decrease",
                                           "Non-significant")))

joined_B <- trends %>%
    select(site_code, trend_group, site_label) %>%
    left_join(
        trends_raw %>% select(site_code, all_of(PANEL_B_VARS)),
        by = "site_code"
    ) %>%
    mutate(trend_group = factor(trend_group,
                                levels = c("Sig. increase", "Sig. decrease",
                                           "Non-significant")))

# ============================================================
# WILCOXON + EFFECT SIZE
# ============================================================
signed_r <- function(x_grp, x_ref) {
    x_grp <- x_grp[is.finite(x_grp)]
    x_ref  <- x_ref[is.finite(x_ref)]
    if (length(x_grp) < 3 | length(x_ref) < 3) return(NA_real_)
    wt <- suppressWarnings(wilcox.test(x_grp, x_ref, exact = FALSE))
    Z  <- qnorm(wt$p.value / 2) * sign(median(x_grp) - median(x_ref))
    Z / sqrt(length(x_grp) + length(x_ref))
}

wilcox_row3 <- function(var, df) {
    x_inc <- df %>% filter(trend_group == "Sig. increase")   %>%
        pull(.data[[var]]) %>% .[is.finite(.)]
    x_dec <- df %>% filter(trend_group == "Sig. decrease")   %>%
        pull(.data[[var]]) %>% .[is.finite(.)]
    x_non <- df %>% filter(trend_group == "Non-significant") %>%
        pull(.data[[var]]) %>% .[is.finite(.)]

    wt_inc <- if (length(x_inc) >= 3 & length(x_non) >= 3)
        suppressWarnings(wilcox.test(x_inc, x_non, exact = FALSE))$p.value
    else NA_real_
    wt_dec <- if (length(x_dec) >= 3 & length(x_non) >= 3)
        suppressWarnings(wilcox.test(x_dec, x_non, exact = FALSE))$p.value
    else NA_real_

    tibble(
        variable     = var,
        median_inc   = if (length(x_inc) > 0) median(x_inc) else NA_real_,
        median_dec   = if (length(x_dec) > 0) median(x_dec) else NA_real_,
        median_non   = if (length(x_non) > 0) median(x_non) else NA_real_,
        n_inc        = length(x_inc),
        n_dec        = length(x_dec),
        n_non        = length(x_non),
        wilcox_p_inc = wt_inc,
        wilcox_p_dec = wt_dec,
        effect_r_inc = signed_r(x_inc, x_non),
        effect_r_dec = signed_r(x_dec, x_non)
    )
}

build_summary <- function(vars, joined_df, labels, low_cov_vars) {
    map_dfr(vars, wilcox_row3, df = joined_df) %>%
        mutate(
            label     = labels[variable],
            low_cov   = variable %in% low_cov_vars,
            p_adj_inc = p.adjust(wilcox_p_inc, method = "BH"),
            p_adj_dec = p.adjust(wilcox_p_dec, method = "BH"),
            sig_inc   = case_when(
                !is.na(p_adj_inc) & p_adj_inc < 0.05 ~ "*",
                !is.na(p_adj_inc) & p_adj_inc < 0.10 ~ "\u2020",
                TRUE ~ ""
            ),
            sig_dec   = case_when(
                !is.na(p_adj_dec) & p_adj_dec < 0.05 ~ "*",
                !is.na(p_adj_dec) & p_adj_dec < 0.10 ~ "\u2020",
                TRUE ~ ""
            )
        )
}

summary_A <- build_summary(PANEL_A_VARS_ALL, joined_A, PANEL_A_LABELS, LOW_COV_VARS_A)
summary_B <- build_summary(PANEL_B_VARS, joined_B, PANEL_B_LABELS, LOW_COV_VARS_B)

write_csv(summary_A, file.path(OUT_DIR, "attr_table_A.csv"))
write_csv(summary_B, file.path(OUT_DIR, "attr_table_B.csv"))
cat("saved: attr_table_A.csv, attr_table_B.csv\n")

# ============================================================
# THEME
# ============================================================
theme_pub <- function(base_size = 11) {
    theme_bw(base_size = base_size) +
        theme(
            panel.grid.major  = element_line(color = "grey93", linewidth = 0.3),
            panel.grid.minor  = element_blank(),
            axis.line         = element_blank(),
            axis.ticks        = element_line(color = "grey40", linewidth = 0.4),
            axis.title        = element_text(size = base_size - 1),
            axis.text         = element_text(size = base_size - 2, color = "grey20"),
            legend.title      = element_text(size = base_size - 1.5, face = "bold"),
            legend.text       = element_text(size = base_size - 1.5),
            plot.margin       = margin(6, 8, 6, 8)
        )
}

# ============================================================
# FOREST PLOT BUILDER
# ============================================================
build_forest <- function(summary_tbl, all_vars, all_labels, panel_title) {

    forest_long <- summary_tbl %>%
        filter(!is.na(effect_r_inc) | !is.na(effect_r_dec)) %>%
        select(variable, label, low_cov,
               effect_r_inc, effect_r_dec,
               p_adj_inc, p_adj_dec, sig_inc, sig_dec) %>%
        pivot_longer(
            cols      = c(effect_r_inc, effect_r_dec),
            names_to  = "comparison",
            values_to = "effect_r"
        ) %>%
        mutate(
            comparison = if_else(comparison == "effect_r_inc",
                                 "Sig. increase", "Sig. decrease"),
            p_adj    = if_else(comparison == "Sig. increase", p_adj_inc, p_adj_dec),
            sig_flag = if_else(comparison == "Sig. increase", sig_inc,   sig_dec),
            label    = factor(label, levels = rev(all_labels[all_vars])),
            is_sig   = !is.na(p_adj) & p_adj < 0.10,
            pt_shape = if_else(low_cov, 1L, 16L),
            y_offset = as.numeric(label) +
                if_else(comparison == "Sig. increase", 0.18, -0.18)
        ) %>%
        filter(!is.na(effect_r))

    ggplot(forest_long) +
        geom_vline(xintercept = 0, linewidth = 0.55, color = "grey40") +
        geom_vline(xintercept = c(-0.3, -0.1, 0.1, 0.3),
                   linetype = "dashed", color = "grey82", linewidth = 0.35) +
        geom_segment(aes(x = 0, xend = effect_r,
                         y = y_offset, yend = y_offset,
                         color = comparison, alpha = is_sig),
                     linewidth = 0.65) +
        geom_point(aes(x = effect_r, y = y_offset,
                       color = comparison, shape = pt_shape,
                       alpha = is_sig),
                   size = 2.3) +
        geom_text(aes(x = effect_r, y = y_offset,
                      label = sig_flag, color = comparison),
                  hjust = if_else(forest_long$effect_r >= 0, -0.5, 1.5),
                  size = 3.2, fontface = "bold", show.legend = FALSE) +
        scale_color_manual(
            values = c("Sig. increase" = "#D7191C", "Sig. decrease" = "#2C7BB6"),
            name   = "Site DOC trend (vs. non-sig. sites)"
        ) +
        scale_alpha_manual(values = c("TRUE" = 1.0, "FALSE" = 0.40), guide = "none") +
        scale_shape_identity() +
        scale_x_continuous(breaks = seq(-0.5, 0.5, 0.1),
                           labels = function(x) ifelse(x == 0, "0", x)) +
        scale_y_continuous(breaks = seq_along(levels(forest_long$label)),
                           labels = levels(forest_long$label)) +
        annotate("text", x = -0.50, y = length(all_vars) + 0.8,
                 label = "\u2190 lower than non-sig",
                 hjust = 0, size = 2.6, color = "grey50", fontface = "italic") +
        annotate("text", x =  0.50, y = length(all_vars) + 0.8,
                 label = "higher than non-sig \u2192",
                 hjust = 1, size = 2.6, color = "grey50", fontface = "italic") +
        labs(x = "Signed effect size (rank-biserial r)", y = NULL, title = panel_title) +
        coord_cartesian(xlim = c(-0.58, 0.58)) +
        theme_pub() +
        theme(
            legend.position = "none",
            axis.text.y     = element_text(size = 8),
            plot.title      = element_text(size = 10, face = "bold"),
            plot.margin     = margin(6, 8, 6, 20)
        )
}

# ============================================================
# KEY BOXPLOT BUILDER
# ============================================================
make_key_box <- function(var, ylabel, joined_df, exclude_sites = NULL) {

    df <- joined_df %>%
        select(site_code, trend_group, site_label, val = all_of(var)) %>%
        filter(!is.na(val)) %>%
        { if (!is.null(exclude_sites)) filter(., !site_code %in% exclude_sites) else . } %>%
        mutate(
            is_sig_site   = trend_group %in% c("Sig. increase", "Sig. decrease"),
            is_focal_site = site_code %in% focal_sites,
            trend_group   = factor(trend_group,
                                   levels = c("Sig. increase", "Sig. decrease",
                                              "Non-significant")),
            x_label = case_when(
                trend_group == "Sig. increase"   ~ "Incr.",
                trend_group == "Sig. decrease"   ~ "Decr.",
                trend_group == "Non-significant" ~ "Non-sig."
            ),
            x_label = factor(x_label, levels = c("Incr.", "Decr.", "Non-sig."))
        )

    n_df <- df %>%
        distinct(site_code, trend_group, x_label) %>%
        count(trend_group, x_label)

    ggplot(df, aes(x = x_label, y = val, color = trend_group)) +
        geom_jitter(data  = ~ filter(.x, !is_sig_site),
                    width = 0.07, alpha = 0.28, size = 1.0,
                    show.legend = FALSE) +
        geom_boxplot(outlier.alpha = 0, linewidth = 0.6,
                     width = 0.38, fill = "white") +
        geom_point(data = ~ filter(.x, is_sig_site),
                   size = 2.0, alpha = 1.0, show.legend = FALSE) +
        geom_text_repel(
            data            = ~ filter(.x, is_focal_site & !is.na(site_label)),
            aes(label       = site_label),
            size            = 2.1,
            box.padding     = 0.40,
            point.padding   = 0.2,
            segment.size    = 0.25,
            segment.color   = "grey60",
            max.overlaps    = 12,
            show.legend     = FALSE,
            seed            = 42,
            direction       = "y",
            nudge_x         = 0.22
        ) +
        geom_text(data        = n_df,
                  aes(x       = x_label, y = -Inf,
                      label   = paste0("n=", n), color = trend_group),
                  vjust       = 2.0, size = 2.2,
                  inherit.aes = FALSE, show.legend = FALSE) +
        scale_color_manual(values = group_colors) +
        labs(x = NULL, y = ylabel) +
        theme_pub(base_size = 10) +
        theme(
            axis.text.x     = element_text(size = 8),
            axis.text.y     = element_text(size = 7.5),
            axis.title.y    = element_text(size = 8, lineheight = 1.1),
            plot.margin     = margin(3, 10, 12, 3),
            legend.position = "none"
        )
}

# ============================================================
# SHARED LEGEND
# Forest plot lines show effect size of each sig-trend group
# relative to non-significant DOC sites (the reference group)
# ============================================================
p_legend <- ggplot(
    tibble(x = 1:2, y = 1,
           trend_group = factor(
               c("Sig. increase", "Sig. decrease"),
               levels = c("Sig. increase", "Sig. decrease")
           )),
    aes(x, y, color = trend_group)
) +
    geom_point(size = 3, shape = 15) +
    scale_color_manual(
        values = group_colors,
        name   = "Site DOC trend (vs. non-significant sites):",
        labels = c("Significant DOC increase", "Significant DOC decrease")
    ) +
    guides(color = guide_legend(nrow = 1, title.position = "left",
                                override.aes = list(size = 3.5, shape = 15))) +
    theme_void() +
    theme(legend.position  = "bottom",
          legend.title     = element_text(size = 9, face = "bold"),
          legend.text      = element_text(size = 9),
          legend.key.size  = unit(0.35, "cm"))

shared_legend <- cowplot::get_plot_component(p_legend, "guide-box-bottom", return_all = FALSE)

# ============================================================
# PANEL A — Static watershed attributes
# Key boxplots: MgO (geology), forest cover, SWE
# ============================================================
p_forest_A <- build_forest(summary_A, PANEL_A_VARS, PANEL_A_LABELS,
                           "A. Static watershed attributes")

p_boxA1 <- make_key_box("geo_MgO_mean", "Soil MgO (%)",     joined_A)
p_boxA2 <- make_key_box("forest_perc",  "Forest cover (%)", joined_A)
p_boxA3 <- make_key_box("swe_mean",     "SWE (mm)",         joined_A)

panel_A <- (p_forest_A | (p_boxA1 / p_boxA2 / p_boxA3)) +
    plot_layout(widths = c(1.4, 1))

# ============================================================
# PANEL B — Co-occurring trend slopes
# Key boxplots: atm SO4 slope, stream pH slope, spCond slope
# ============================================================
p_forest_B <- build_forest(summary_B, PANEL_B_VARS, PANEL_B_LABELS,
                           "B. Co-occurring environmental trends")

p_boxB1 <- make_key_box("atm_dep_SO4_slope_sen",
                        "Atm. SO\u2084 slope\n(kg ha\u207b\u00b9 yr\u207b\u00b9)",
                        joined_B)
p_boxB2 <- make_key_box("pH_slope_sen",
                        "Stream pH slope\n(pH units yr\u207b\u00b9)",
                        joined_B)
p_boxB3 <- make_key_box("spCond_slope_sen",
                        "Sp. cond. slope\n(\u03bcS cm\u207b\u00b9 yr\u207b\u00b9)",
                        joined_B, exclude_sites = plum_sites)

panel_B <- (p_forest_B | (p_boxB1 / p_boxB2 / p_boxB3)) +
    plot_layout(widths = c(1.4, 1))

# ============================================================
# SAVE — Panel A = Figure 3, Panel B = Figure 4
# ============================================================
save_panel <- function(panel, legend, filename, h = 7.0) {
    out <- cowplot::plot_grid(panel, legend, ncol = 1, rel_heights = c(1, 0.07))
    ggsave(file.path(OUT_DIR, filename), out,
           width = 12, height = h, dpi = 300, bg = "white")
    cat("saved:", filename, "\n")
}

save_panel(panel_A, shared_legend, "fig3_static_attributes.png",  h = 8.0)
save_panel(panel_B, shared_legend, "fig4_cooccurring_trends.png",  h = 9.0)

cat(sprintf(
    "\nn(Sig. increase) = %d | n(Sig. decrease) = %d | n(Non-significant) = %d\n",
    n_inc, n_dec, n_non))
cat("\nDone.\n")

# ============================================================
# CLEAN BOXPLOT BUILDER — Nature-quality, white background
# Order: Incr. | Decr. | Non-sig.
# ============================================================
make_clean_box <- function(var, ylabel, joined_df, exclude_sites = NULL) {

    df <- joined_df %>%
        select(site_code, trend_group, site_label, val = all_of(var)) %>%
        filter(!is.na(val)) %>%
        { if (!is.null(exclude_sites)) filter(., !site_code %in% exclude_sites) else . } %>%
        mutate(
            is_sig_site   = trend_group %in% c("Sig. increase", "Sig. decrease"),
            is_focal_site = site_code %in% focal_sites,
            x_label = factor(
                case_when(
                    trend_group == "Sig. increase"   ~ "Incr.",
                    trend_group == "Sig. decrease"   ~ "Decr.",
                    trend_group == "Non-significant" ~ "Non-sig."
                ),
                levels = c("Incr.", "Decr.", "Non-sig.")
            )
        )

    # n per group (all sites, not just focal)
    n_df <- df %>%
        distinct(site_code, x_label) %>%
        count(x_label)

    # y position for n= labels: just below the minimum observed value
    y_min <- min(df$val, na.rm = TRUE)
    y_max <- max(df$val, na.rm = TRUE)
    y_range <- y_max - y_min
    n_y <- y_min - y_range * 0.08

    ggplot(df, aes(x = x_label, y = val, color = x_label)) +
        # non-sig background jitter in grey
        geom_jitter(data        = ~ filter(.x, !is_sig_site),
                    width       = 0.06, alpha = 0.22, size = 0.8,
                    color       = "grey65", show.legend = FALSE) +
        # boxplot — color inherited from aes so sig groups are colored
        geom_boxplot(outlier.alpha = 0, linewidth = 0.45,
                     width = 0.32, fill = "white") +
        # colored points for sig sites on top
        geom_point(data        = ~ filter(.x, is_sig_site),
                   size        = 1.8, show.legend = FALSE) +
        geom_text_repel(
            data          = ~ filter(.x, is_focal_site & !is.na(site_label)),
            aes(label     = site_label),
            size          = 2.0,
            box.padding   = 0.35,
            point.padding = 0.15,
            segment.size  = 0.2,
            segment.color = "grey70",
            max.overlaps  = 15,
            show.legend   = FALSE,
            seed          = 42,
            direction     = "y",
            nudge_x       = 0.22
        ) +
        geom_text(data        = n_df,
                  aes(x       = x_label, y = n_y,
                      label   = paste0("n=", n)),
                  size        = 2.0, color = "grey55",
                  inherit.aes = FALSE) +
        scale_color_manual(
            values = c("Incr."    = "#D7191C",
                       "Decr."    = "#2C7BB6",
                       "Non-sig." = "grey45"),
            name   = "Site DOC trend:",
            labels = c("Incr."    = "Significant increase",
                       "Decr."    = "Significant decrease",
                       "Non-sig." = "Non-significant")
        ) +
        scale_x_discrete(limits = c("Incr.", "Decr.", "Non-sig.")) +
        coord_cartesian(clip = "off") +
        labs(x = NULL, y = ylabel) +
        theme_bw(base_size = 10) +
        theme(
            panel.grid.major.x = element_blank(),
            panel.grid.major.y = element_line(color = "grey93", linewidth = 0.3),
            panel.grid.minor   = element_blank(),
            panel.border       = element_rect(color = "grey70", linewidth = 0.4),
            axis.ticks         = element_line(color = "grey60", linewidth = 0.3),
            axis.text.x        = element_text(size = 8, color = "grey20"),
            axis.text.y        = element_text(size = 7.5, color = "grey20"),
            axis.title.y       = element_text(size = 8, lineheight = 1.15,
                                              color = "grey10"),
            plot.margin        = margin(4, 16, 16, 4),
            legend.position    = "none"
        )
}

# ============================================================
# FIGURE 5 — 2×3 CLEAN BOXPLOT FIGURE
# Left column:  Static watershed attributes
# Right column: Co-occurring environmental trends
# Columns separated by thin cowplot divider line
# ============================================================

# --- Left column (static attributes) ---
cA1 <- make_clean_box("geo_MgO_mean", "Soil MgO (%)",     joined_A)
cA2 <- make_clean_box("forest_perc",  "Forest cover (%)", joined_A)
cA3 <- make_clean_box("swe_mean",     "SWE (mm)",         joined_A)

# --- Right column (co-occurring trends) ---
cB1 <- make_clean_box("atm_dep_SO4_slope_sen",
                      "Atm. SO\u2084 dep. slope\n(kg ha\u207b\u00b9 yr\u207b\u00b9)",
                      joined_B)
cB2 <- make_clean_box("pH_slope_sen",
                      "Stream pH slope\n(pH units yr\u207b\u00b9)",
                      joined_B)
cB3 <- make_clean_box("spCond_slope_sen",
                      "Sp. cond. slope\n(\u03bcS cm\u207b\u00b9 yr\u207b\u00b9)",
                      joined_B, exclude_sites = plum_sites)

# --- Stack each column ---
col_A <- cowplot::plot_grid(cA1, cA2, cA3, ncol = 1, align = "v", axis = "lr")
col_B <- cowplot::plot_grid(cB1, cB2, cB3, ncol = 1, align = "v", axis = "lr")

# --- Column headers (bold, centered) ---
hdr_A <- cowplot::ggdraw() +
    cowplot::draw_label("Static watershed attributes",
                        fontface = "bold", size = 10.5, hjust = 0.5, vjust = 0.5)
hdr_B <- cowplot::ggdraw() +
    cowplot::draw_label("Co-occurring environmental trends",
                        fontface = "bold", size = 10.5, hjust = 0.5, vjust = 0.5)

# rel_heights: header gets ~5% of total column height
col_A_titled <- cowplot::plot_grid(hdr_A, col_A, ncol = 1, rel_heights = c(0.05, 1))
col_B_titled <- cowplot::plot_grid(hdr_B, col_B, ncol = 1, rel_heights = c(0.05, 1))

# --- Thin vertical divider between columns ---
divider <- cowplot::ggdraw() +
    cowplot::draw_line(x = c(0.5, 0.5), y = c(0.01, 0.99),
                       color = "grey75", linewidth = 0.4)

# --- Assemble body with divider ---
fig5_body <- cowplot::plot_grid(
    col_A_titled, divider, col_B_titled,
    ncol       = 3,
    rel_widths = c(1, 0.025, 1)
)

# --- Shared legend (increase + decrease only, no non-sig) ---
fig5_legend <- cowplot::get_plot_component(
    ggplot(
        data.frame(
            x_label = factor(c("Incr.", "Decr."),
                             levels = c("Incr.", "Decr."))
        ),
        aes(x = 1, y = 1, color = x_label)
    ) +
        geom_point() +
        scale_color_manual(
            values = c("Incr." = "#D7191C", "Decr." = "#2C7BB6"),
            name   = "Site DOC trend:",
            labels = c("Incr." = "Significant increase",
                       "Decr." = "Significant decrease")
        ) +
        guides(color = guide_legend(
            nrow = 1, title.position = "left",
            override.aes = list(size = 3.5, shape = 15)
        )) +
        theme_void() +
        theme(
            legend.position = "bottom",
            legend.title    = element_text(size = 9, face = "bold"),
            legend.text     = element_text(size = 9)
        ),
    "guide-box-bottom", return_all = FALSE
)

# --- Final assembly ---
fig5_final <- cowplot::plot_grid(
    fig5_body, fig5_legend,
    ncol        = 1,
    rel_heights = c(1, 0.04)
)

ggsave(file.path(OUT_DIR, "fig5_combined_boxplots.png"),
       fig5_final, width = 13, height = 9, dpi = 300, bg = "white")
cat("saved: fig5_combined_boxplots.png\n")

# ============================================================
# SUPPLEMENTARY TABLE — all tested variables, both panels
# ============================================================
supp_table <- bind_rows(
    summary_A %>% mutate(panel = "A: Static watershed attributes"),
    summary_B %>% mutate(panel = "B: Co-occurring environmental trends")
) %>%
    select(
        panel, variable, label,
        median_inc, median_dec, median_non,
        n_inc, n_dec, n_non,
        wilcox_p_inc, wilcox_p_dec,
        p_adj_inc, p_adj_dec,
        effect_r_inc, effect_r_dec,
        sig_inc, sig_dec,
        low_cov
    ) %>%
    mutate(across(where(is.numeric), ~ round(.x, 4)))

write_csv(supp_table, file.path(OUT_DIR, "supplementary_table_attribute_comparison.csv"))
cat("saved: supplementary_table_attribute_comparison.csv\n")

# ============================================================
# EXPLORATORY — climate trend boxplots (temp, GPP, precip)
# ============================================================
exp_temp <- make_clean_box("temp_trend",
                           "Air temp. trend\n(\u00b0C yr\u207b\u00b9)",
                           joined_B)
exp_gpp  <- make_clean_box("productivity_trend",
                           "GPP trend\n(g C m\u207b\u00b2 yr\u207b\u00b9)",
                           joined_B)
exp_ppt  <- make_clean_box("precip_trend",
                           "Precip. trend\n(mm day\u207b\u00b9 yr\u207b\u00b9)",
                           joined_B)

exp_body <- cowplot::plot_grid(exp_temp, exp_gpp, exp_ppt,
                               ncol = 3, align = "h", axis = "tb")

exp_final <- cowplot::plot_grid(exp_body, fig5_legend,
                                ncol = 1, rel_heights = c(1, 0.08))

ggsave(file.path(OUT_DIR, "exploratory_climate_trends.png"),
       exp_final, width = 11, height = 5, dpi = 300, bg = "white")
cat("saved: exploratory_climate_trends.png\n")

# ============================================================
# EXPLORATORY — discharge trend boxplots
# ============================================================
exp_qmean <- make_clean_box("q_mean_slope_sen",
                            "Q mean slope\n(mm day\u207b\u00b9 yr\u207b\u00b9)",
                            joined_B)
exp_rr    <- make_clean_box("runoff_ratio_slope_sen",
                            "Runoff ratio slope\n(yr\u207b\u00b9)",
                            joined_B)
exp_rbi   <- make_clean_box("q_rbi_slope_sen",
                            "Flashiness slope\n(RBI yr\u207b\u00b9)",
                            joined_B)
exp_cv    <- make_clean_box("q_cv_slope_sen",
                            "Flow CV slope\n(yr\u207b\u00b9)",
                            joined_B)

exp_q_body <- cowplot::plot_grid(exp_qmean, exp_rr, exp_rbi, exp_cv,
                                 ncol = 4, align = "h", axis = "tb")

exp_q_final <- cowplot::plot_grid(exp_q_body, fig5_legend,
                                  ncol = 1, rel_heights = c(1, 0.08))

ggsave(file.path(OUT_DIR, "exploratory_discharge_trends.png"),
       exp_q_final, width = 14, height = 5, dpi = 300, bg = "white")
cat("saved: exploratory_discharge_trends.png\n")

# ============================================================
# NETWORK BOXPLOT — single box per variable, full network
# distribution shown in grey; sig-trend sites overlaid as
# colored points. Honest about small n, visually clean.
# ============================================================
make_network_box <- function(var, ylabel, joined_df, exclude_sites = NULL) {

    df <- joined_df %>%
        select(site_code, trend_group, site_label, val = all_of(var)) %>%
        filter(!is.na(val)) %>%
        { if (!is.null(exclude_sites)) filter(., !site_code %in% exclude_sites) else . } %>%
        mutate(
            is_sig_site   = trend_group %in% c("Sig. increase", "Sig. decrease"),
            is_focal_site = site_code %in% focal_sites,
            dot_color     = case_when(
                trend_group == "Sig. increase" ~ "Increasing",
                trend_group == "Sig. decrease" ~ "Decreasing",
                TRUE                           ~ "Non-significant"
            )
        )

    n_total <- n_distinct(df$site_code)

    ggplot(df, aes(x = 1, y = val)) +
        # full network box
        geom_boxplot(outlier.alpha = 0, linewidth = 0.4,
                     width = 0.35, fill = "white", color = "grey40") +
        # non-sig jitter behind
        geom_jitter(data        = ~ filter(.x, !is_sig_site),
                    width       = 0.08, alpha = 0.20, size = 0.9,
                    color       = "grey65", show.legend = FALSE) +
        # sig-trend points on top, colored
        geom_point(data         = ~ filter(.x, is_sig_site),
                   aes(color    = dot_color),
                   size         = 2.2, show.legend = FALSE) +
        # labels for focal sites
        geom_text_repel(
            data          = ~ filter(.x, is_focal_site & !is.na(site_label)),
            aes(label     = site_label, color = dot_color),
            size          = 2.0,
            box.padding   = 0.35,
            point.padding = 0.15,
            segment.size  = 0.2,
            segment.color = "grey70",
            max.overlaps  = 15,
            show.legend   = FALSE,
            seed          = 42,
            direction     = "y",
            nudge_x       = 0.22
        ) +
        # n= label
        annotate("text", x = 1, y = -Inf,
                 label = paste0("n=", n_total),
                 vjust = 2.2, size = 2.0, color = "grey55") +
        scale_color_manual(
            values = c("Increasing"      = "#D7191C",
                       "Decreasing"      = "#2C7BB6",
                       "Non-significant" = "grey65")
        ) +
        scale_x_continuous(limits = c(0.5, 1.8)) +
        labs(x = NULL, y = ylabel) +
        theme_bw(base_size = 10) +
        theme(
            panel.grid.major.x = element_blank(),
            panel.grid.major.y = element_line(color = "grey93", linewidth = 0.3),
            panel.grid.minor   = element_blank(),
            panel.border       = element_rect(color = "grey70", linewidth = 0.4),
            axis.ticks.x       = element_blank(),
            axis.text.x        = element_blank(),
            axis.ticks.y       = element_line(color = "grey60", linewidth = 0.3),
            axis.text.y        = element_text(size = 7.5, color = "grey20"),
            axis.title.y       = element_text(size = 8, lineheight = 1.15,
                                              color = "grey10"),
            plot.margin        = margin(4, 16, 10, 4),
            legend.position    = "none"
        ) +
        coord_cartesian(clip = "off")
}

# --- Build network boxplot grid: Panel A variables ---
nb_vars_A <- list(
    list(var = "geo_MgO_mean",  label = "Soil MgO (%)"),
    list(var = "forest_perc",   label = "Forest cover (%)"),
    list(var = "wetland_perc",  label = "Wetland cover (%)"),
    list(var = "swe_mean",      label = "SWE (mm)"),
    list(var = "temp_mean",     label = "Mean air temp (\u00b0C)"),
    list(var = "ppt_mean",      label = "Mean precip (mm day\u207b\u00b9)")
)

nb_plots_A <- map(nb_vars_A, ~ make_network_box(.x$var, .x$label, joined_A))

# --- Build network boxplot grid: Panel B variables ---
nb_vars_B <- list(
    list(var = "atm_dep_SO4_slope_sen", label = "Atm. SO\u2084 dep. slope\n(kg ha\u207b\u00b9 yr\u207b\u00b9)"),
    list(var = "pH_slope_sen",          label = "Stream pH slope\n(pH units yr\u207b\u00b9)"),
    list(var = "spCond_slope_sen",      label = "Sp. cond. slope\n(\u03bcS cm\u207b\u00b9 yr\u207b\u00b9)"),
    list(var = "q_mean_slope_sen",      label = "Q mean slope\n(mm day\u207b\u00b9 yr\u207b\u00b9)"),
    list(var = "temp_trend",            label = "Air temp. trend\n(\u00b0C yr\u207b\u00b9)"),
    list(var = "precip_trend",          label = "Precip. trend\n(mm day\u207b\u00b9 yr\u207b\u00b9)")
)

nb_plots_B <- map(nb_vars_B, ~ make_network_box(.x$var, .x$label, joined_B))

# --- Assemble: 2 rows × 6 cols, left=Panel A, right=Panel B ---
nb_row_A <- cowplot::plot_grid(plotlist = nb_plots_A, nrow = 1, align = "h", axis = "tb")
nb_row_B <- cowplot::plot_grid(plotlist = nb_plots_B, nrow = 1, align = "h", axis = "tb")

hdr_nb_A <- cowplot::ggdraw() +
    cowplot::draw_label("Static watershed attributes",
                        fontface = "bold", size = 10, hjust = 0.5)
hdr_nb_B <- cowplot::ggdraw() +
    cowplot::draw_label("Co-occurring environmental trends",
                        fontface = "bold", size = 10, hjust = 0.5)

nb_final <- cowplot::plot_grid(
    hdr_nb_A, nb_row_A,
    hdr_nb_B, nb_row_B,
    fig5_legend,
    ncol        = 1,
    rel_heights = c(0.04, 1, 0.04, 1, 0.07)
)

ggsave(file.path(OUT_DIR, "exploratory_network_boxplots.png"),
       nb_final, width = 15, height = 7, dpi = 300, bg = "white")
cat("saved: exploratory_network_boxplots.png\n")

# ============================================================
# HEATMAP — sites × variables, z-score colored
# Sites grouped by trend class, variables as columns
# ============================================================
library(pheatmap)

# Combine Panel A static + Panel B trend variables
hm_vars_A <- c("geo_MgO_mean", "forest_perc", "wetland_perc",
               "swe_mean", "temp_mean", "ppt_mean")
hm_vars_B <- c("atm_dep_SO4_slope_sen", "pH_slope_sen", "spCond_slope_sen",
               "q_mean_slope_sen", "temp_trend", "precip_trend")

hm_labels <- c(
    geo_MgO_mean          = "Soil MgO",
    forest_perc           = "Forest cover",
    wetland_perc          = "Wetland cover",
    swe_mean              = "SWE",
    temp_mean             = "Mean temp",
    ppt_mean              = "Mean precip",
    atm_dep_SO4_slope_sen = "Atm. SO\u2084 slope",
    pH_slope_sen          = "Stream pH slope",
    spCond_slope_sen      = "Sp. cond. slope",
    q_mean_slope_sen      = "Q mean slope",
    temp_trend            = "Temp. trend",
    precip_trend          = "Precip. trend"
)

# Build wide matrix: one row per site, one col per variable
hm_data <- joined_A %>%
    select(site_code, trend_group, site_label, all_of(hm_vars_A)) %>%
    left_join(
        joined_B %>% select(site_code, all_of(hm_vars_B)),
        by = "site_code"
    ) %>%
    filter(rowSums(!is.na(across(all_of(c(hm_vars_A, hm_vars_B))))) > 6)

# Z-score each variable across all sites
hm_mat <- hm_data %>%
    select(all_of(c(hm_vars_A, hm_vars_B))) %>%
    mutate(across(everything(), ~ as.numeric(scale(.)))) %>%
    as.matrix()

rownames(hm_mat) <- ifelse(
    !is.na(hm_data$site_label),
    hm_data$site_label,
    hm_data$site_code
)
colnames(hm_mat) <- hm_labels[colnames(hm_mat)]

# Annotation: trend group per site
ann_row <- data.frame(
    `DOC trend` = hm_data$trend_group,
    row.names   = rownames(hm_mat),
    check.names = FALSE
)

ann_colors <- list(
    `DOC trend` = c(
        "Sig. increase"   = "#D7191C",
        "Sig. decrease"   = "#2C7BB6",
        "Non-significant" = "grey80"
    )
)

# Sort rows: sig increase first, sig decrease, then non-sig
row_order <- order(factor(hm_data$trend_group,
                          levels = c("Sig. increase", "Sig. decrease",
                                     "Non-significant")))

png(file.path(OUT_DIR, "exploratory_heatmap.png"),
    width = 10, height = 10, units = "in", res = 300)
pheatmap(
    hm_mat[row_order, ],
    annotation_row  = ann_row,
    annotation_colors = ann_colors,
    cluster_rows    = FALSE,
    cluster_cols    = FALSE,
    color           = colorRampPalette(c("#2C7BB6", "white", "#D7191C"))(100),
    border_color    = "grey90",
    fontsize        = 8,
    fontsize_row    = 7,
    fontsize_col    = 8,
    na_col          = "grey95",
    angle_col       = 45
)
dev.off()
cat("saved: exploratory_heatmap.png\n")

# ============================================================
# PARALLEL COORDINATES — all CONUS sites
# Each line = one site, colored by trend group
#
# Scaling: plain percentile rank (0–1) for all variables
# No axis flipping, no sign transformation
# Methods note: "Variables scaled to percentile ranks (0–1)
#   to allow comparison across axes with different units."
#
# Two versions saved:
#   exploratory_parallel_coords_12var.png  — all 12 variables
#   exploratory_parallel_coords_8var.png   — 8 key variables
# ============================================================

# ------------------------------------------------------------
# Variable definitions — ordered to minimize crossing
# Static: SWE and forest first (strongest separators),
#         then temp, wetland, MgO, precip
# Trend:  spCond and SO4 first, then pH, Q mean, temp, precip
# ------------------------------------------------------------

pc_static_vars <- list(
    list(var = "swe_mean",     label = "SWE\n(mm)"),
    list(var = "forest_perc",  label = "Forest\ncover (%)"),
    list(var = "temp_mean",    label = "Mean\ntemp (°C)"),
    list(var = "wetland_perc", label = "Wetland\ncover (%)"),
    list(var = "geo_MgO_mean", label = "Soil MgO\n(%)"),
    list(var = "ppt_mean",     label = "Mean\nprecip\n(mm day⁻¹)")
)

pc_trend_vars <- list(
    list(var = "spCond_slope_sen",      label = "Sp. cond.\nslope\n(μS cm⁻¹ yr⁻¹)"),
    list(var = "atm_dep_SO4_slope_sen", label = "Atm. SO₄\nslope\n(kg ha⁻¹ yr⁻¹)"),
    list(var = "pH_slope_sen",          label = "Stream pH\nslope\n(pH yr⁻¹)"),
    list(var = "q_mean_slope_sen",      label = "Q mean\nslope\n(mm day⁻¹ yr⁻¹)"),
    list(var = "temp_trend",            label = "Air temp.\ntrend\n(°C yr⁻¹)"),
    list(var = "precip_trend",          label = "Precip.\ntrend\n(mm day⁻¹ yr⁻¹)")
)

# 8-var subsets
pc_static_8 <- pc_static_vars[c(1, 2, 3, 5)]  # SWE, forest, temp, MgO
pc_trend_8  <- pc_trend_vars[c(1, 2, 3, 4)]   # spCond, SO4, pH, Q mean

# ------------------------------------------------------------
# Build master wide table
# ------------------------------------------------------------
all_vars <- c(
    sapply(pc_static_vars, `[[`, "var"),
    sapply(pc_trend_vars,  `[[`, "var")
)

pc_wide <- joined_A %>%
    select(site_code, trend_group, site_label,
           all_of(intersect(all_vars, names(joined_A)))) %>%
    left_join(
        joined_B %>% select(site_code,
                            all_of(intersect(all_vars, names(joined_B)))),
        by = "site_code"
    ) %>%
    filter(rowSums(!is.na(across(all_of(all_vars)))) >= 8)

# ------------------------------------------------------------
# Build long table: plain percentile rank for all variables
# ------------------------------------------------------------
build_pc_long <- function(wide_tbl, static_spec, trend_spec) {

    static_vars <- sapply(static_spec, `[[`, "var")
    trend_vars  <- sapply(trend_spec,  `[[`, "var")
    use_vars    <- c(static_vars, trend_vars)

    all_spec  <- c(static_spec, trend_spec)
    label_map <- setNames(sapply(all_spec, `[[`, "label"),
                          sapply(all_spec, `[[`, "var"))

    scaled <- wide_tbl %>%
        mutate(across(all_of(use_vars),
                      ~ rank(., na.last = "keep", ties.method = "average") /
                          sum(!is.na(.)))) %>%
        mutate(
            group_clean = case_when(
                trend_group == "Sig. increase" ~ "Increasing",
                trend_group == "Sig. decrease" ~ "Decreasing",
                TRUE                           ~ "Non-significant"
            ),
            group_clean = factor(group_clean,
                                 levels = c("Non-significant",
                                            "Increasing", "Decreasing"))
        )

    long <- scaled %>%
        pivot_longer(cols      = all_of(use_vars),
                     names_to  = "variable",
                     values_to = "pct_rank") %>%
        mutate(
            variable = factor(variable, levels = use_vars),
            axis_x   = as.integer(variable)
        )

    list(long = long, scaled = scaled, label_map = label_map,
         n_static = length(static_vars), n_total = length(use_vars))
}

# ------------------------------------------------------------
# Plot function: takes output of build_pc_long, returns ggplot
# ------------------------------------------------------------
make_parcoord_plot <- function(pc_obj) {

    long      <- pc_obj$long
    scaled    <- pc_obj$scaled
    label_map <- pc_obj$label_map
    n_static  <- pc_obj$n_static
    n_total   <- pc_obj$n_total

    use_vars  <- levels(long$variable)

    pc_nonsig <- long %>% filter(group_clean == "Non-significant")
    pc_sig    <- long %>% filter(group_clean != "Non-significant")

    # Site labels at last axis
    last_var <- use_vars[n_total]
    labels_df <- scaled %>%
        filter(group_clean != "Non-significant") %>%
        mutate(
            pct_last = .data[[last_var]],
            axis_x   = n_total,
            label    = if_else(!is.na(site_label), site_label, site_code)
        )

    pc_colors <- c(
        "Non-significant" = "grey70",
        "Increasing"      = "#D7191C",
        "Decreasing"      = "#2C7BB6"
    )

    divider_x <- n_static + 0.5
    header_x_static <- n_static / 2 + 0.5
    header_x_trend  <- n_static + (n_total - n_static) / 2 + 0.5

    ggplot() +
        geom_vline(xintercept = seq_len(n_total),
                   color = "grey85", linewidth = 0.35) +
        geom_line(data = pc_nonsig,
                  aes(x = axis_x, y = pct_rank, group = site_code),
                  color = "grey75", alpha = 0.25, linewidth = 0.4) +
        geom_line(data = pc_sig,
                  aes(x = axis_x, y = pct_rank,
                      group = site_code, color = group_clean),
                  alpha = 0.90, linewidth = 1.1) +
        geom_point(data = pc_sig,
                   aes(x = axis_x, y = pct_rank, color = group_clean),
                   size = 1.8, alpha = 0.9) +
        geom_text_repel(
            data          = labels_df,
            aes(x         = axis_x, y = pct_last,
                label     = label, color = group_clean),
            size          = 2.2,
            nudge_x       = 0.35,
            direction     = "y",
            box.padding   = 0.25,
            segment.size  = 0.2,
            segment.color = "grey70",
            max.overlaps  = 15,
            show.legend   = FALSE,
            seed          = 42
        ) +
        geom_hline(yintercept = 0.5, color = "grey60",
                   linewidth = 0.3, linetype = "dashed") +
        geom_vline(xintercept = divider_x,
                   color = "grey50", linewidth = 0.5) +
        annotate("text", x = header_x_static, y = Inf,
                 label    = "Static watershed attributes",
                 fontface = "bold", size = 3.0, vjust = -0.6,
                 color    = "grey30") +
        annotate("text", x = header_x_trend, y = Inf,
                 label    = "Co-occurring environmental trends",
                 fontface = "bold", size = 3.0, vjust = -0.6,
                 color    = "grey30") +
        scale_color_manual(
            values = pc_colors,
            name   = "Site DOC trend:",
            labels = c("Increasing"      = "Significant increase",
                       "Decreasing"      = "Significant decrease",
                       "Non-significant" = "Non-significant")
        ) +
        scale_x_continuous(
            breaks = seq_len(n_total),
            labels = label_map[use_vars],
            expand = c(0.04, 0.04)
        ) +
        scale_y_continuous(
            breaks = c(0, 0.25, 0.5, 0.75, 1.0),
            labels = c("0", "25th", "50th", "75th", "100th")
        ) +
        labs(x = NULL, y = "Percentile rank") +
        coord_cartesian(clip = "off") +
        theme_bw(base_size = 10) +
        theme(
            panel.grid      = element_blank(),
            panel.border    = element_blank(),
            axis.line.y     = element_line(color = "grey70", linewidth = 0.3),
            axis.ticks.x    = element_blank(),
            axis.ticks.y    = element_line(color = "grey60", linewidth = 0.3),
            axis.text.x     = element_text(size = 7.5, color = "grey20",
                                           lineheight = 1.1),
            axis.text.y     = element_text(size = 8,   color = "grey30"),
            axis.title.y    = element_text(size = 9,   color = "grey20"),
            legend.position = "bottom",
            legend.title    = element_text(size = 9, face = "bold"),
            legend.text     = element_text(size = 9),
            plot.margin     = margin(24, 60, 8, 8)
        )
}

# ------------------------------------------------------------
# Build and save both versions
# ------------------------------------------------------------

# 12-variable version
pc_obj_12 <- build_pc_long(pc_wide, pc_static_vars, pc_trend_vars)
p_pc_12   <- make_parcoord_plot(pc_obj_12)

# For standalone saves, re-enable the legend by overriding guide suppression
p_pc_12_leg <- p_pc_12 +
    scale_color_manual(
        values = c("Non-significant" = "grey70",
                   "Increasing"      = "#D7191C",
                   "Decreasing"      = "#2C7BB6"),
        name   = "Site DOC trend:",
        labels = c("Increasing"      = "Significant increase",
                   "Decreasing"      = "Significant decrease",
                   "Non-significant" = "Non-significant")
    ) +
    theme(legend.position = "bottom",
          legend.title    = element_text(size = 9, face = "bold"),
          legend.text     = element_text(size = 9))

ggsave(file.path(OUT_DIR, "exploratory_parallel_coords_12var.png"),
       p_pc_12_leg, width = 14, height = 6.5, dpi = 300, bg = "white")
cat("saved: exploratory_parallel_coords_12var.png\n")

# 8-variable version
pc_obj_8 <- build_pc_long(pc_wide, pc_static_8, pc_trend_8)
p_pc_8   <- make_parcoord_plot(pc_obj_8)

p_pc_8_leg <- p_pc_8 +
    scale_color_manual(
        values = c("Non-significant" = "grey70",
                   "Increasing"      = "#D7191C",
                   "Decreasing"      = "#2C7BB6"),
        name   = "Site DOC trend:",
        labels = c("Increasing"      = "Significant increase",
                   "Decreasing"      = "Significant decrease",
                   "Non-significant" = "Non-significant")
    ) +
    theme(legend.position = "bottom",
          legend.title    = element_text(size = 9, face = "bold"),
          legend.text     = element_text(size = 9))

ggsave(file.path(OUT_DIR, "exploratory_parallel_coords_8var.png"),
       p_pc_8_leg, width = 11, height = 6.5, dpi = 300, bg = "white")
cat("saved: exploratory_parallel_coords_8var.png\n")

# ============================================================
# FIGURE 6 — COMBINED: parallel coordinates (top) +
#            3 key story boxplots (bottom)
#
# Top:    8-variable parallel coordinates (p_pc_8)
# Bottom: Atm. SO4 slope | Forest cover | SWE
#         — narrative arc: driver → landscape template → contrast
#
# Dependencies: p_pc_8 must be built above (pc_obj_8 section)
#               joined_A and joined_B must be in environment
# ============================================================

# --- 3 key boxplots in narrative order ---
cb_so4 <- make_clean_box(
    "atm_dep_SO4_slope_sen",
    "Atm. SO\u2084 dep. slope\n(kg ha\u207b\u00b9 yr\u207b\u00b9)",
    joined_B
)

cb_forest <- make_clean_box(
    "forest_perc",
    "Forest cover (%)",
    joined_A
)

cb_swe <- make_clean_box(
    "swe_mean",
    "SWE (mm)",
    joined_A
)

# --- Assemble bottom row: 3 boxplots side by side ---
# Strip legends explicitly before assembly — single legend added at bottom
bottom_row <- cowplot::plot_grid(
    cb_so4    + theme(legend.position = "none"),
    cb_forest + theme(legend.position = "none"),
    cb_swe    + theme(legend.position = "none"),
    nrow  = 1,
    align = "h",
    axis  = "tb",
    labels         = c("b", "c", "d"),
    label_size     = 10,
    label_fontface = "bold",
    label_x        = 0.02,
    label_y        = 0.98
)

# --- Label parallel coords panel — legend explicitly killed ---
top_panel <- cowplot::plot_grid(
    p_pc_8 + theme(legend.position = "none"),
    labels         = "a",
    label_size     = 10,
    label_fontface = "bold",
    label_x        = 0.01,
    label_y        = 0.98
)

# --- Shared legend (increase + decrease only) ---
fig6_legend <- cowplot::get_plot_component(
    ggplot(
        data.frame(
            grp = factor(c("Significant increase", "Significant decrease"),
                         levels = c("Significant increase", "Significant decrease"))
        ),
        aes(x = 1, y = 1, color = grp)
    ) +
        geom_point() +
        scale_color_manual(
            values = c("Significant increase" = "#D7191C",
                       "Significant decrease" = "#2C7BB6"),
            name   = "Site DOC trend:"
        ) +
        guides(color = guide_legend(
            nrow = 1, title.position = "left",
            override.aes = list(size = 3.5, shape = 15)
        )) +
        theme_void() +
        theme(
            legend.position = "bottom",
            legend.title    = element_text(size = 9, face = "bold"),
            legend.text     = element_text(size = 9)
        ),
    "guide-box-bottom", return_all = FALSE
)

# --- Stack top + bottom + legend ---
fig6_body <- cowplot::plot_grid(
    top_panel,
    bottom_row,
    ncol        = 1,
    rel_heights = c(1.3, 0.8)
)

fig6_final <- cowplot::plot_grid(
    fig6_body,
    fig6_legend,
    ncol        = 1,
    rel_heights = c(1, 0.04)
)

ggsave(file.path(OUT_DIR, "fig6_parcoord_boxplots.png"),
       fig6_final,
       width  = 13,
       height = 10,
       dpi    = 300,
       bg     = "white")
cat("saved: fig6_parcoord_boxplots.png\n")

