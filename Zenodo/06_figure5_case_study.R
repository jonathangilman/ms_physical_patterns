# ============================================================
# 06_figure5_case_study.R  (produces manuscript Figure 5)
#
# purpose
#   DOC-window matched time series for 6 focus sites
#   (3 DOC-increasing, 3 DOC-decreasing).
#
#   generates TWO versions:
#     version A (Ca + SO4): DOC | pH | SO4_S | Ca  (4 rows)
#     version B (spCond):   DOC | pH | spCond       (3 rows)
#
# design
#   - raw annual VWM points only (no connecting lines)
#   - theil-sen trend line: colored by direction (red/blue)
#   - significance encoded as linetype: solid = significant, dashed = NS
#     (print/grayscale safe; no alpha encoding)
#   - free y-axes per cell via patchwork
#   - spCond: log10 y-axis to resolve multi-site scale compression
#   - Ca: log10 y-axis for same reason
#   - site labels at RIGHT end of each trend line, all panels
#     (nudge_y table handles convergence per site x analyte)
#   - x range: data-driven per column group (honest about record length)
#   - panel labels (a, b, c...) bold top-left corner of each cell
#   - legend: manually constructed ggplot, placed below grid
#   - column headers colored by group (red = increasing, blue = decreasing)
#
# data sources (all from pipeline Scripts 1-4)
#   - raw time series: DOC_VWM_annual.rds, pH_VWM_annual.rds,
#     chem_VWM_annual.rds
#   - DOC window boundaries: data_working/trends/DOC_trends.rds
#     (window_start, window_end per site from reduce_to_best_range)
#   - trend slopes + significance: data_working/trends/*_trends.rds
#     one file per analyte; CI-based significance (CI excludes zero)
#     NOTE: ancillary analyte trends computed independently over each
#     analyte's own qualifying window; observations displayed over DOC
#     window for visual comparison only.
#
# outputs
#   figures/paper/figure2_6sites_DOC_pH_SO4_Ca.png   (version A)
#   figures/paper/figure2_6sites_DOC_pH_spCond.png   (version B)
#   data_working/audits/figure2_trend_audit_used.csv
# ============================================================

rm(list = ls())

suppressPackageStartupMessages({
    library(here)
    library(tidyverse)
    library(patchwork)
})

source(here("src", "setup.R"))

# ============================================================
# config
# ============================================================

sites_inc   <- c("w8", "w9", "W-9")
sites_dec   <- c("NAVAJO", "ALBION", "GREEN4")
sites_focus <- c(sites_inc, sites_dec)

site_label_map <- c(
    "w8"     = "HBEF W8",
    "w9"     = "HBEF W9",
    "W-9"    = "Sleepers R.",
    "NAVAJO" = "Navajo",
    "ALBION" = "Albion",
    "GREEN4" = "Green L."
)

# per-site, per-analyte y nudge for label at right end of trend line
# units are in the TRANSFORMED scale for log axes (i.e. log10 units)
# positive = up, negative = down; 0 = no nudge
label_nudge <- tribble(
    ~site_code, ~analyte,  ~nudge_y,
    # DOC panel
    "w8",       "DOC",      0.04,
    "W-9",      "DOC",     -0.04,
    "NAVAJO",   "DOC",      0.03,
    "GREEN4",   "DOC",     -0.03,
    # SO4 panel — W8/W9 converge at right end
    "w8",       "SO4_S",    0.03,
    "w9",       "SO4_S",   -0.03,
    # Ca panel — log scale, W8 near zero so no label needed (handled below)
    # spCond panel — W8/W9 converge
    "w8",       "spCond",   0.01,
    "w9",       "spCond",  -0.01
)

analytes_A <- c("DOC", "pH", "SO4_S", "Ca")
analytes_B <- c("DOC", "pH", "spCond")

# analytes that get log10 y-axis
log_analytes <- c("spCond")

# trend line colors by direction
color_dir <- c(
    increasing = "#D7191C",
    decreasing = "#2C7BB6",
    flat       = "grey50"
)

# linetype encodes significance — print and grayscale safe
ltype_sig <- c(
    significant     = "solid",
    non_significant = "dashed",
    insufficient    = "dotted"
)

# y-axis labels
ylab_map <- list(
    DOC    = "DOC (mg/L)",
    pH     = "pH",
    SO4_S  = expression(SO[4]~"(mg/L)"),
    Ca     = "Ca (mg/L)",
    spCond = "Sp. cond. (\u03bcS/cm)"
)

# column header colors
color_header_inc <- "#D7191C"
color_header_dec <- "#2C7BB6"

# panel label sequence — assigned left-to-right, top-to-bottom
panel_letters <- letters[1:10]

# ============================================================
# paths
# ============================================================
path_doc  <- here("data_working", "DOC_VWM_annual.rds")
path_ph   <- here("data_working", "pH_VWM_annual.rds")
path_chem <- here("data_working", "chem_VWM_annual.rds")

trends_dir <- here("data_working", "trends")

trend_paths <- list(
    DOC    = here(trends_dir, "DOC_trends.rds"),
    pH     = here(trends_dir, "pH_trends.rds"),
    SO4_S  = here(trends_dir, "SO4_S_trends.rds"),
    Ca     = here(trends_dir, "Ca_trends.rds"),
    spCond = here(trends_dir, "spCond_trends.rds")
)

out_fig_A <- here("figures", "paper", "figure2_6sites_DOC_pH_SO4_Ca.png")
out_fig_B <- here("figures", "paper", "figure2_6sites_DOC_pH_spCond.png")
out_audit <- here("data_working", "audits", "figure2_trend_audit_used.csv")

dir.create(here("figures", "paper"),       recursive = TRUE, showWarnings = FALSE)
dir.create(here("data_working", "audits"), recursive = TRUE, showWarnings = FALSE)

# ============================================================
# hard checks
# ============================================================
stopifnot(file.exists(path_doc))
stopifnot(file.exists(path_ph))
stopifnot(file.exists(path_chem))

missing_trend_files <- unique(unlist(trend_paths))[
    !file.exists(unique(unlist(trend_paths)))
]
if (length(missing_trend_files) > 0) {
    stop("missing trend files:\n",
         paste(missing_trend_files, collapse = "\n"), call. = FALSE)
}

# ============================================================
# helpers
# ============================================================
assert_has_cols <- function(df, cols, name) {
    miss <- setdiff(cols, names(df))
    if (length(miss) > 0) {
        stop(sprintf("[%s] missing columns: %s\nhas: %s",
                     name, paste(miss, collapse = ", "),
                     paste(names(df), collapse = ", ")), call. = FALSE)
    }
    invisible(TRUE)
}

# ============================================================
# load raw time series
# ============================================================
doc_dat  <- readRDS(path_doc)
ph_dat   <- readRDS(path_ph)
chem_dat <- readRDS(path_chem)

assert_has_cols(doc_dat,  c("site_code", "water_year", "annual_vwm_mgL"), "doc_dat")
assert_has_cols(ph_dat,   c("site_code", "water_year", "annual_vwm_mgL"), "ph_dat")
assert_has_cols(chem_dat, c("site_code", "water_year", "var", "annual_vwm"), "chem_dat")

# ============================================================
# load trend slopes
# ============================================================
all_analytes <- union(analytes_A, analytes_B)

trend_files_unique <- unique(unlist(trend_paths))

trends_raw <- purrr::map_dfr(trend_files_unique, readRDS) %>%
    transmute(
        site_code    = as.character(site_code),
        analyte      = as.character(analyte),
        window_start = as.integer(window_start),
        window_end   = as.integer(window_end),
        slope_sen    = as.double(slope_sen),
        ci_lower     = as.double(ci_lower),
        ci_upper     = as.double(ci_upper),
        trend_class  = as.character(trend_class),
        trend_reason = as.character(trend_reason)
    ) %>%
    filter(
        site_code %in% sites_focus,
        analyte   %in% all_analytes
    ) %>%
    distinct(site_code, analyte, .keep_all = TRUE)

assert_has_cols(
    trends_raw,
    c("site_code", "analyte", "window_start", "window_end",
      "slope_sen", "ci_lower", "ci_upper", "trend_class", "trend_reason"),
    "trends_raw"
)

write_csv(trends_raw, out_audit)
cat("\naudit written:", out_audit, "\n")

expected_trends <- expand_grid(site_code = sites_focus, analyte = all_analytes)
missing_trends  <- anti_join(expected_trends, trends_raw,
                             by = c("site_code", "analyte"))
if (nrow(missing_trends) > 0) {
    cat("WARNING: missing trend rows for:\n")
    print(missing_trends)
}

cat("\n--- trend summary (6 focus sites, pipeline slopes) ---\n")
print(
    trends_raw %>%
        count(analyte, trend_class, trend_reason, name = "n_sites") %>%
        arrange(analyte, trend_class)
)

# ============================================================
# DOC window boundaries
# ============================================================
doc_windows <- trends_raw %>%
    filter(analyte == "DOC", trend_reason == "ok") %>%
    select(site_code, window_start, window_end)

missing_windows <- setdiff(sites_focus, doc_windows$site_code)
if (length(missing_windows) > 0) {
    stop("DOC trend window missing for focus sites: ",
         paste(missing_windows, collapse = ", "),
         call. = FALSE)
}

cat("\n--- DOC windows for 6 focus sites ---\n")
print(doc_windows %>% arrange(site_code))

# ============================================================
# build DOC-window matched long table
# ============================================================
doc_long <- doc_dat %>%
    transmute(
        site_code  = as.character(site_code),
        water_year = as.integer(water_year),
        value      = as.double(annual_vwm_mgL),
        analyte    = "DOC"
    ) %>%
    filter(site_code %in% sites_focus, !is.na(value))

ph_long <- ph_dat %>%
    transmute(
        site_code  = as.character(site_code),
        water_year = as.integer(water_year),
        value      = as.double(annual_vwm_mgL),
        analyte    = "pH"
    ) %>%
    filter(site_code %in% sites_focus)

chem_long <- chem_dat %>%
    transmute(
        site_code  = as.character(site_code),
        water_year = as.integer(water_year),
        analyte    = as.character(var),
        value      = as.double(annual_vwm)
    ) %>%
    filter(
        site_code %in% sites_focus,
        analyte   %in% c("SO4_S", "Ca", "spCond")
    )

tw_all <- bind_rows(doc_long, ph_long, chem_long) %>%
    inner_join(doc_windows, by = "site_code") %>%
    filter(water_year >= window_start, water_year <= window_end) %>%
    select(-window_start, -window_end) %>%
    distinct(site_code, analyte, water_year, .keep_all = TRUE) %>%
    mutate(site_code = factor(site_code, levels = sites_focus)) %>%
    arrange(site_code, analyte, water_year)

cat("\n--- matched window coverage (non-NA rows by analyte) ---\n")
print(
    tw_all %>%
        filter(!is.na(value)) %>%
        count(analyte, name = "n_site_years") %>%
        arrange(analyte)
)

# ============================================================
# x ranges: data-driven per column, consistent within column
# ============================================================
xrange_inc <- tw_all %>%
    filter(site_code %in% sites_inc) %>%
    summarize(xmin = min(water_year), xmax = max(water_year))

xrange_dec <- tw_all %>%
    filter(site_code %in% sites_dec) %>%
    summarize(xmin = min(water_year), xmax = max(water_year))

# ============================================================
# build trend line endpoints
# intercept estimated in original (untransformed) space;
# log transformation applied only at the ggplot scale layer
# ============================================================
trend_lines <- tw_all %>%
    left_join(
        trends_raw %>%
            select(site_code, analyte, slope_sen, trend_class, trend_reason),
        by = c("site_code", "analyte"),
        relationship = "many-to-one"
    ) %>%
    filter(trend_reason == "ok", !is.na(value)) %>%
    group_by(site_code, analyte, slope_sen, trend_class) %>%
    summarize(
        intercept  = median(value - slope_sen * water_year, na.rm = TRUE),
        year_start = min(water_year, na.rm = TRUE),
        year_end   = max(water_year, na.rm = TRUE),
        .groups    = "drop"
    ) %>%
    pivot_longer(
        cols      = c(year_start, year_end),
        names_to  = NULL,
        values_to = "water_year"
    ) %>%
    mutate(
        value_fit  = intercept + slope_sen * water_year,
        direction  = case_when(
            slope_sen > 0 ~ "increasing",
            slope_sen < 0 ~ "decreasing",
            TRUE          ~ "flat"
        ),
        sig_type = case_when(
            trend_class %in% c("sig_positive", "sig_negative") ~ "significant",
            trend_class == "non_sig"                           ~ "non_significant",
            TRUE                                               ~ "insufficient"
        )
    ) %>%
    # drop nonsensical fitted values on log-scale analytes
    mutate(
        value_fit = if_else(
            analyte %in% log_analytes & value_fit <= 0,
            NA_real_, value_fit
        )
    ) %>%
    arrange(site_code, analyte, water_year)

# ============================================================
# site label positions: right end of trend line per site x analyte
# y_pos is in original (untransformed) space — log scale applied by ggplot
# nudge is applied in log10 space for log analytes
# ============================================================
label_positions <- trend_lines %>%
    group_by(site_code, analyte) %>%
    slice_max(water_year, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    transmute(
        site_code = site_code,
        analyte   = analyte,
        x_pos     = water_year,
        y_pos     = value_fit,   # untransformed; log applied at scale layer
        sig_type  = sig_type,
        label     = site_label_map[as.character(site_code)]
    ) %>%
    left_join(label_nudge, by = c("site_code", "analyte")) %>%
    mutate(
        nudge_y = replace_na(nudge_y, 0),
        # for log analytes: apply nudge in log10 space then back-transform
        y_pos = if_else(
            analyte %in% log_analytes & !is.na(y_pos) & y_pos > 0,
            10 ^ (log10(y_pos) + nudge_y),
            y_pos + nudge_y
        )
    ) %>%
    select(-nudge_y) %>%
    # drop labels where fitted value is NA or non-positive on log scale
    filter(!is.na(y_pos), !(analyte %in% log_analytes & y_pos <= 0))

# ============================================================
# legend ggplot
# solid/dashed line encodes significance; color encodes direction
# ============================================================
build_legend <- function() {
    swatches <- tibble(
        x        = c(1.8, 4.4,  1.8, 4.4),
        xend     = c(2.6, 5.2,  2.6, 5.2),
        y        = c(2,   2,    1,   1),
        color    = c("#D7191C", "#2C7BB6", "grey20", "grey20"),
        linetype = c("solid", "solid", "solid", "dashed"),
        lwd      = c(1.3,  1.3,  1.3,  1.3)
    )

    item_labels <- tibble(
        x     = c(2.75, 5.35,  2.75, 5.35),
        y     = c(2,    2,     1,    1),
        label = c("Increasing", "Decreasing", "Significant", "NS")
    )

    group_labels <- tibble(
        x     = c(0, 0),
        y     = c(2, 1),
        label = c("Trend direction", "Significance")
    )

    ggplot() +
        geom_segment(
            data = swatches,
            aes(x = x, xend = xend, y = y, yend = y,
                color    = I(color),
                linetype = I(linetype),
                linewidth = I(lwd))
        ) +
        geom_text(
            data  = item_labels,
            aes(x = x, y = y, label = label),
            hjust = 0, vjust = 0.5, size = 3.3, color = "grey10"
        ) +
        geom_text(
            data  = group_labels,
            aes(x = x, y = y, label = label),
            hjust = 0, vjust = 0.5, size = 3.3,
            fontface = "bold", color = "grey10"
        ) +
        scale_x_continuous(limits = c(-0.1, 7.5)) +
        scale_y_continuous(limits = c(0.5, 2.5)) +
        theme_void() +
        theme(plot.margin = margin(6, 4, 6, 4))
}

legend_plot <- build_legend()

# ============================================================
# cell builder
# ============================================================
make_cell <- function(analyte_name,
                      group_sites,
                      xrange,
                      panel_label  = NULL,   # e.g. "a", "b"
                      header_color = "black",
                      show_ylab    = FALSE,
                      show_xlab    = FALSE,
                      show_header  = FALSE,
                      header_text  = "") {

    use_log <- analyte_name %in% log_analytes

    pts <- tw_all %>%
        filter(
            analyte   == analyte_name,
            site_code %in% group_sites,
            !is.na(value),
            !(use_log & value <= 0)
        )

    tl <- trend_lines %>%
        filter(
            analyte   == analyte_name,
            site_code %in% group_sites,
            !is.na(value_fit)
        )

    sl <- label_positions %>%
        filter(analyte == analyte_name, site_code %in% group_sites)

    p <- ggplot(pts, aes(x = water_year, group = site_code)) +
        theme_classic(base_size = 11) +
        theme(
            panel.border  = element_rect(color = "grey60", fill = NA,
                                         linewidth = 0.5),
            axis.title.y  = element_text(size = 9.5),
            axis.text     = element_text(size = 8.5),
            plot.margin   = margin(3, 6, 3, 6),
            plot.title    = element_text(size = 11, face = "bold",
                                         hjust  = 0.5,
                                         color  = header_color,
                                         margin = margin(b = 4))
        ) +
        geom_point(
            aes(y = value),
            color = "grey20", size = 1.5, alpha = 0.70,
            na.rm = TRUE
        ) +
        geom_line(
            data      = tl %>%
                mutate(line_color = case_when(
                    sig_type == "non_significant" ~ "grey50",
                    direction == "increasing" ~ color_dir[["increasing"]],
                    direction == "decreasing" ~ color_dir[["decreasing"]],
                    TRUE ~ "grey50"
                )),
            aes(y        = value_fit,
                color    = I(line_color),
                linetype = sig_type,
                group    = site_code),
            linewidth = 1.1,
            na.rm     = TRUE
        ) +
        scale_linetype_manual(values = ltype_sig, guide = "none") +
        scale_x_continuous(
            limits = c(xrange$xmin, xrange$xmax + 3),
            breaks = scales::pretty_breaks(n = 4)
        ) +
        labs(
            x     = if (show_xlab) "Water year" else NULL,
            y     = if (show_ylab) ylab_map[[analyte_name]] else NULL,
            title = if (show_header) header_text else NULL
        )

    # log10 y-axis for selected analytes
    if (use_log) {
        p <- p + scale_y_log10(
            breaks = scales::log_breaks(n = 5),
            labels = scales::label_number(drop0trailing = TRUE)
        )
    }

    # site labels at right end of trend lines
    if (nrow(sl) > 0) {
        p <- p + geom_text(
            data        = sl,
            aes(x = x_pos + 0.5, y = y_pos, label = label),
            hjust       = 0,
            vjust       = 0.5,
            size        = 2.7,
            color       = "grey20",
            inherit.aes = FALSE
        )
    }

    p <- p + annotate(
        "text",
        x        = -Inf, y = Inf,
        label    = panel_label,
        hjust    = -0.5,    # was -0.4
        vjust    = 1.8,     # was 1.5
        size     = 4.2,     # was 3.8
        fontface = "bold",
        color    = "grey10"
    )

    p
}


# ============================================================
# figure assembler
# ============================================================
make_figure2 <- function(analyte_set, out_path, fig_width, fig_height) {

    n_rows <- length(analyte_set)
    cells  <- vector("list", n_rows * 2)

    for (i in seq_along(analyte_set)) {
        a         <- analyte_set[i]
        is_top    <- i == 1
        is_bottom <- i == n_rows

        # panel labels: left col = odd letters, right col = even
        label_left  <- panel_letters[(i - 1) * 2 + 1]
        label_right <- panel_letters[(i - 1) * 2 + 2]

        # left col: DOC-increasing
        cells[[(i - 1) * 2 + 1]] <- make_cell(
            analyte_name = a,
            group_sites  = sites_inc,
            xrange       = xrange_inc,
            panel_label  = label_left,
            header_color = color_header_inc,
            show_ylab    = TRUE,
            show_xlab    = is_bottom,
            show_header  = is_top,
            header_text  = "DOC-increasing sites"
        )

        # right col: DOC-decreasing
        cells[[(i - 1) * 2 + 2]] <- make_cell(
            analyte_name = a,
            group_sites  = sites_dec,
            xrange       = xrange_dec,
            panel_label  = label_right,
            header_color = color_header_dec,
            show_ylab    = FALSE,
            show_xlab    = is_bottom,
            show_header  = is_top,
            header_text  = "DOC-decreasing sites"
        )
    }

    pw <- wrap_plots(cells, ncol = 2, byrow = TRUE)

    final <- pw / legend_plot +
        plot_layout(heights = c(n_rows, 0.4))

    ggsave(out_path, final, width = fig_width, height = fig_height,
           dpi = 300, bg = "white")
    cat("saved:", out_path, "\n")

    invisible(final)
}

# ============================================================
# generate both versions
# ============================================================

# Version A (DOC | pH | SO4_S | Ca, 4 rows) is not built or saved here --
# only Version B (spCond) is the published Figure 5. `analytes_A`/`out_fig_A`
# remain defined above (used by `all_analytes <- union(analytes_A, analytes_B)`
# for data loading) but the figure itself is not generated.

# version B: DOC | pH | spCond  (3 rows, panels a-f)
p_B <- make_figure2(
    analyte_set = analytes_B,
    out_path    = out_fig_B,
    fig_width   = 10,
    fig_height  = 9
)

