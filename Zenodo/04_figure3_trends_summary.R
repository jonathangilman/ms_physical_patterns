# ============================================================
# 04_figure3_trends_summary.R  (produces manuscript Figure 3)
#
# purpose
#   figure 3: site-level theil-sen trend lines for atm SO4 deposition,
#   stream pH, stream specific conductance, and stream DOC.
#
#   - no raw annual points (trend lines only)
#   - lines colored by trend_class (sig_positive = red,
#     sig_negative = blue, non_sig = grey)
#   - clean 4-panel grid (A-D), NO separate summary panel. instead,
#     each panel carries its own skinny full-height stacked % bar glued
#     to the right edge of its x-axis (non-sig / sig-positive /
#     sig-negative, with n= for each).
#   - log y-axis for SO4 dep, DOC, and spCond panels; linear for pH
#
# layout (patchwork `area()`, 4 "super-columns": main+bar per analyte,
#         2 rows -- tags assigned manually via labs(tag=...), NOT via
#         plot_annotation(tag_levels=...), so the bar sub-panels don't
#         pick up their own letters)
#   col 1-2: SO4 dep [A] + its bar   | col 3-4: pH [B] + its bar
#   col 1-2: spCond  [C] + its bar   | col 3-4: DOC [D] + its bar
#
# inputs
#   data_working/annual/DOC_annual.rds
#   data_working/annual/pH_annual.rds
#   data_working/annual/atm_dep_SO4_flux_mean_annual.rds
#   data_working/annual/spCond_annual.rds
#   data_working/trends/DOC_trends.rds
#   data_working/trends/pH_trends.rds
#   data_working/trends/atm_dep_SO4_flux_mean_trends.rds
#   data_working/trends/spCond_trends.rds
#
# output
#   figures/paper/figure3_trends_summary.png
#
# notes
#   - reads pipeline artifacts only; does not recompute trends.
#   - trend line intercept per site: median(y - slope*x) within
#     the site's qualifying window (standard theil-sen construction).
#   - log y applied AFTER trend line endpoints are computed in
#     linear space.
#   - significance: CI-based (ci_lower > 0 -> sig_positive;
#     ci_upper < 0 -> sig_negative; else non_sig).
#   - bar column width (bar_width_ratio below) is tuned for spCond/DOC's
#     larger n's (n=90, n=166 for the total-n label); widen it if labels
#     clip on a different data set.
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
annual_dir <- here("data_working", "annual")
trends_dir <- here("data_working", "trends")
out_dir    <- here("figures", "paper")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# analyte keys -- order controls panel order (SO4, pH top row;
# spCond, DOC bottom row) and matches the order these are discussed
# in the Results paragraph
analytes <- c("atm_dep_SO4_flux_mean", "pH", "spCond", "DOC")

annual_paths <- c(
    atm_dep_SO4_flux_mean = file.path(annual_dir, "atm_dep_SO4_flux_mean_annual.rds"),
    pH                    = file.path(annual_dir, "pH_annual.rds"),
    spCond                = file.path(annual_dir, "spCond_annual.rds"),
    DOC                   = file.path(annual_dir, "DOC_annual.rds")
)

trend_paths <- c(
    atm_dep_SO4_flux_mean = file.path(trends_dir, "atm_dep_SO4_flux_mean_trends.rds"),
    pH                    = file.path(trends_dir, "pH_trends.rds"),
    spCond                = file.path(trends_dir, "spCond_trends.rds"),
    DOC                   = file.path(trends_dir, "DOC_trends.rds")
)

# colors: consistent with all other manuscript figures
color_map <- c(
    sig_negative = "#2C7BB6",
    non_sig      = "grey75",
    sig_positive = "#D7191C"
)

# y-axis labels

ylab_map <- c(
    atm_dep_SO4_flux_mean = "SO₄ deposition flux (kg S ha⁻¹ yr⁻¹)",
    pH                    = "pH",
    spCond                = "Specific conductance (μS cm⁻¹)",
    DOC                   = "DOC (mg C L⁻¹)"
)

title_map <- c(
    atm_dep_SO4_flux_mean = "Atmospheric SO₄ Deposition",
    pH                    = "Stream pH",
    spCond                = "Stream Specific-Conductance",
    DOC                   = "Stream DOC"
)

# optional per-panel x start (clip early years with no data)
xmin_map <- c(
    atm_dep_SO4_flux_mean = 1980,
    pH                    = NA,
    spCond                = NA,
    DOC                   = 1980
)

# analytes that get log y-axis (SO4 dep, DOC, spCond all span orders of
# magnitude across sites; pH stays linear)
log_analytes <- c("atm_dep_SO4_flux_mean", "DOC", "spCond")

# panel tags -- assigned manually (see note in header) so only the 4
# main timeseries panels get lettered, not their attached bars
tag_map <- c(
    atm_dep_SO4_flux_mean = "A",
    pH                    = "B",
    spCond                = "C",
    DOC                   = "D"
)

# relative width of each analyte's bar column vs. its main column
# (main width fixed at 4 below) -- widen if n= labels clip
bar_width_ratio <- 0.6

# ============================================================
# helpers
# ============================================================
assert_has_cols <- function(df, cols, name) {
    miss <- setdiff(cols, names(df))
    if (length(miss) > 0) {
        stop(
            sprintf("[%s] missing required columns: %s\nhas: %s",
                    name,
                    paste(miss, collapse = ", "),
                    paste(names(df), collapse = ", ")),
            call. = FALSE
        )
    }
    invisible(TRUE)
}

read_annual <- function(path, analyte_name) {
    if (!file.exists(path)) stop("missing annual file: ", path, call. = FALSE)
    x <- readRDS(path)
    assert_has_cols(x, c("site_code", "water_year", "value", "analyte"),
                    paste0("annual_", analyte_name))
    x %>%
        transmute(
            site_code  = as.character(site_code),
            water_year = as.integer(water_year),
            value      = as.double(value),
            analyte    = as.character(analyte)
        ) %>%
        filter(analyte == analyte_name) %>%
        distinct(site_code, water_year, .keep_all = TRUE) %>%
        arrange(analyte, site_code, water_year)
}

read_trends <- function(path, analyte_name) {
    if (!file.exists(path)) stop("missing trends file: ", path, call. = FALSE)
    tr <- readRDS(path)
    assert_has_cols(
        tr,
        c("site_code", "analyte", "window_start", "window_end",
          "slope_sen", "ci_lower", "ci_upper", "trend_class", "trend_reason"),
        paste0("trends_", analyte_name)
    )
    tr %>%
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
        filter(analyte == analyte_name)
}

# build per-site trend line (two endpoints) for plotting.
# only sites with trend_reason == "ok".
# intercept: median(value - slope * water_year) within the qualifying window.
make_line_endpoints <- function(annual_df, trends_df) {
    ok <- trends_df %>% filter(trend_reason == "ok")
    if (nrow(ok) == 0) return(tibble())

    joined <- annual_df %>%
        inner_join(ok, by = c("site_code", "analyte")) %>%
        filter(!is.na(value)) %>%
        filter(water_year >= window_start, water_year <= window_end)

    if (nrow(joined) == 0) return(tibble())

    coefs <- joined %>%
        group_by(analyte, site_code, window_start, window_end, slope_sen, trend_class) %>%
        summarize(
            intercept = median(value - slope_sen * water_year, na.rm = TRUE),
            .groups = "drop"
        )

    bind_rows(
        coefs %>% transmute(
            analyte, site_code, trend_class,
            water_year = window_start,
            value = intercept + slope_sen * window_start
        ),
        coefs %>% transmute(
            analyte, site_code, trend_class,
            water_year = window_end,
            value = intercept + slope_sen * window_end
        )
    ) %>%
        arrange(analyte, site_code, water_year)
}

# ============================================================
# load data
# ============================================================
annual_all <- purrr::map2_dfr(annual_paths, names(annual_paths), read_annual)
trends_all <- purrr::map2_dfr(trend_paths,  names(trend_paths),  read_trends)

# guard: keep only expected analytes
annual_all <- annual_all %>% filter(analyte %in% analytes)
trends_all <- trends_all %>% filter(analyte %in% analytes)

# set factor levels for consistent ordering everywhere
annual_all <- annual_all %>%
    mutate(analyte = factor(analyte, levels = analytes))
trends_all <- trends_all %>%
    mutate(analyte = factor(analyte, levels = analytes))

# global x range (used by all panels without an xmin override)
x_min <- min(annual_all$water_year, na.rm = TRUE)
x_max <- max(annual_all$water_year, na.rm = TRUE)

# audit: eligible site counts per analyte
cat("\n--- eligible site counts (trend_reason == ok) ---\n")
print(
    trends_all %>%
        filter(trend_reason == "ok") %>%
        count(analyte, trend_class, name = "n_sites") %>%
        arrange(analyte, trend_class)
)

# build line endpoints; draw ns first, then sig on top
lines_all <- make_line_endpoints(annual_all, trends_all) %>%
    filter(trend_class %in% names(color_map)) %>%
    mutate(
        analyte     = factor(analyte,     levels = analytes),
        trend_class = factor(trend_class, levels = c("sig_positive", "sig_negative", "non_sig"))
    )

cat("\n--- trend lines built (site x analyte) ---\n")
print(lines_all %>% count(analyte, trend_class, name = "n_lines"))

# ============================================================
# per-analyte trend-class counts (feeds the bars)
# ============================================================
class_levels <- c("non_sig", "sig_positive", "sig_negative")

trend_summary <- trends_all %>%
    filter(trend_reason == "ok") %>%
    count(analyte, trend_class, name = "n") %>%
    tidyr::complete(
        analyte     = analytes,
        trend_class = class_levels,
        fill        = list(n = 0)
    ) %>%
    mutate(
        analyte     = factor(analyte,     levels = analytes),
        trend_class = factor(trend_class, levels = class_levels)
    ) %>%
    group_by(analyte) %>%
    mutate(n_total = sum(n), pct = if_else(n_total > 0, 100 * n / n_total, 0)) %>%
    ungroup()

# ============================================================
# time series panel builder
# ============================================================
make_ts_panel <- function(analyte_name, show_xlab = FALSE) {

    xmin_override <- xmin_map[[analyte_name]]
    xlim_use <- if (is.na(xmin_override)) c(x_min, x_max) else c(xmin_override, x_max)

    # draw non-sig first so significant lines render on top
    p <- ggplot() +
        geom_line(
            data = lines_all %>% filter(analyte == analyte_name, trend_class == "non_sig"),
            aes(x = water_year, y = value, group = site_code),
            color = color_map[["non_sig"]],
            linewidth = 0.7,
            alpha = 0.85
        ) +
        geom_line(
            data = lines_all %>% filter(analyte == analyte_name, trend_class == "sig_negative"),
            aes(x = water_year, y = value, group = site_code),
            color = color_map[["sig_negative"]],
            linewidth = 0.8,
            alpha = 0.90
        ) +
        geom_line(
            data = lines_all %>% filter(analyte == analyte_name, trend_class == "sig_positive"),
            aes(x = water_year, y = value, group = site_code),
            color = color_map[["sig_positive"]],
            linewidth = 0.8,
            alpha = 0.90
        ) +
        scale_x_continuous(
            limits = xlim_use,
            expand = expansion(mult = c(0, 0.02))
        ) +
        labs(
            x     = if (show_xlab) "Water year" else NULL,
            y     = ylab_map[[analyte_name]],
            title = title_map[[analyte_name]],
            tag   = tag_map[[analyte_name]]
        ) +
        theme_classic() +
        theme(
            axis.line   = element_line(),
            axis.ticks  = element_line(),
            axis.title  = element_text(face = "bold"),
            axis.text   = element_text(size = 11),  # bumped from theme_classic's
            # default ~8.8pt -- covers both the y-axis numbers and the water-year
            # tick numbers on every one of the 4 timeseries panels
            plot.title  = element_text(face = "bold", hjust = 0.5),
            plot.tag    = element_text(face = "bold", size = 14),
            legend.position = "none",
            # small right margin so this panel's bar column (added at
            # assembly time) sits close instead of floating away from it;
            # left margin stays default-ish so the gap between THIS
            # analyte's pair and the previous one's bar stays visible
            plot.margin = margin(t = 5.5, r = 2, b = 5.5, l = 5.5)
        )

    if (analyte_name %in% log_analytes) {
        p <- p +
            scale_y_log10() +
            annotation_logticks(sides = "l")
    }

    p
}

# ============================================================
# skinny full-height % bar, one per analyte
# same visual stacking convention as the old shared bar panel:
# bottom -> top = non-significant | sig. positive | sig. negative
# ============================================================
make_pct_bar <- function(analyte_name) {

    d <- trend_summary %>%
        filter(analyte == analyte_name) %>%
        mutate(
            class_lab = factor(
                recode(as.character(trend_class),
                       non_sig = "non-significant",
                       sig_positive = "sig. positive",
                       sig_negative = "sig. negative"),
                levels = c("sig. negative", "sig. positive", "non-significant")
            )
        ) %>%
        arrange(factor(class_lab, levels = c("non-significant", "sig. positive", "sig. negative"))) %>%
        mutate(
            ymin = lag(cumsum(pct), default = 0),
            ymax = cumsum(pct),
            ymid = (ymin + ymax) / 2
        )

    n_total <- unique(d$n_total)

    bar_fill <- c(
        "non-significant" = "grey75",
        "sig. positive"   = "#D7191C",
        "sig. negative"   = "#2C7BB6"
    )

    # label color per segment: black reads fine on the light grey
    # non-sig segment, but black-on-#D7191C-red sits right at ~4:1
    # contrast (WCAG AA for bold text this size wants closer to 4.5:1),
    # so red/blue segments get white text instead -- clearly better on
    # red, roughly a wash on blue, and a safer margin for print/
    # colorblind readers either way. guide = "none" below keeps this
    # from adding a redundant second legend next to the fill legend.
    label_color <- c(
        "non-significant" = "black",
        "sig. positive"   = "white",
        "sig. negative"   = "white"
    )

    ggplot(d, aes(x = 1, y = pct, fill = class_lab)) +
        geom_col(width = 1, color = "white", linewidth = 0.4) +
        geom_text(
            data = d %>% filter(n > 0),
            aes(y = ymid, label = paste0("n=", n), color = class_lab),
            size = 3.0, fontface = "bold"
        ) +
        annotate("text", x = 1, y = 104, label = paste0("n=", n_total),
                 size = 3.1, fontface = "bold") +
        scale_fill_manual(values = bar_fill, breaks = names(bar_fill), name = NULL) +
        scale_color_manual(values = label_color, guide = "none") +
        scale_x_continuous(limits = c(0.4, 1.6)) +
        # expand = c(0,0) is the fix for the bar "floating" above the
        # baseline that showed up in the last render: ggplot adds ~5%
        # default padding around scale limits even when limits= is set
        # explicitly, so without this the panel's visible range started
        # a bit below 0, leaving a visible gap between the axis.line.x
        # baseline and the bottom of the actual bar. limits=c(0,108)
        # already reserves headroom for the total-n label above the
        # bar, so no expansion is needed on top either.
        scale_y_continuous(limits = c(0, 108), breaks = c(0, 50, 100),
                           labels = function(x) paste0(x, "%"),
                           expand = c(0, 0)) +
        labs(x = NULL, y = NULL) +
        theme_classic(base_size = 9) +
        theme(
            axis.text.x     = element_blank(),
            axis.ticks.x    = element_blank(),
            axis.title.x    = element_blank(),
            axis.text.y     = element_text(size = 8.5),
            # a real baseline at y=0 instead of element_blank() -- with
            # scale_y_continuous(limits=c(0,108)), the panel's bottom
            # border IS y=0, so this alone anchors the bar instead of
            # leaving it floating with no visible reference line
            axis.line.x     = element_line(color = "black", linewidth = 0.3),
            legend.position = "bottom",
            # tight left margin so this bar sits snug against its main
            # panel (which now has a matching small right margin); a
            # bit more room on the right so it doesn't crowd the NEXT
            # analyte pair's main panel
            plot.margin     = margin(t = 5.5, r = 4, b = 5.5, l = 0.5)
        )
}

# ============================================================
# build panels
# ============================================================
p_so4        <- make_ts_panel("atm_dep_SO4_flux_mean", show_xlab = FALSE)
p_ph         <- make_ts_panel("pH",                    show_xlab = FALSE)
p_spcond     <- make_ts_panel("spCond",                show_xlab = TRUE)
p_doc        <- make_ts_panel("DOC",                   show_xlab = TRUE)

p_so4_bar    <- make_pct_bar("atm_dep_SO4_flux_mean")
p_ph_bar     <- make_pct_bar("pH")
p_spcond_bar <- make_pct_bar("spCond")
p_doc_bar    <- make_pct_bar("DOC")

# ============================================================
# assemble + save
#
# 4 "super-columns" (main, bar) x 2 rows. widths repeat
# (4, bar_width_ratio) per analyte pair. tags come from labs(tag=...)
# set per-panel above -- NOT from plot_annotation(tag_levels=...) --
# so the bar sub-panels stay untagged. legend is collected once at the
# bottom instead of repeating 4x (all 4 bars share one scale_fill_manual
# spec, so patchwork can merge them).
#
# NB: deliberately NOT using `& theme(...)` here. On some
# patchwork/ggplot2 version combinations, `patchwork & theme(...)` throws
# "Can't find method for generic `&(e1, e2)`" -- a known version-mismatch
# issue between patchwork's Ops method and newer ggplot2 internals. Since
# plot.tag styling and legend.position are already set per-panel above
# (in make_ts_panel()'s and make_pct_bar()'s own theme() calls), the `&`
# broadcast isn't needed at all -- every panel already carries the theme
# settings it needs before it gets here. This is more robust across
# ggplot2/patchwork versions than the broadcast operator, not just a
# workaround for one machine.
# ============================================================
layout <- c(
    patchwork::area(t = 1, l = 1, b = 1, r = 1),  # SO4 main
    patchwork::area(t = 1, l = 2, b = 1, r = 2),  # SO4 bar
    patchwork::area(t = 1, l = 3, b = 1, r = 3),  # pH main
    patchwork::area(t = 1, l = 4, b = 1, r = 4),  # pH bar
    patchwork::area(t = 2, l = 1, b = 2, r = 1),  # spCond main
    patchwork::area(t = 2, l = 2, b = 2, r = 2),  # spCond bar
    patchwork::area(t = 2, l = 3, b = 2, r = 3),  # DOC main
    patchwork::area(t = 2, l = 4, b = 2, r = 4)   # DOC bar
)

final_plot <-
    (p_so4 + p_so4_bar + p_ph + p_ph_bar +
         p_spcond + p_spcond_bar + p_doc + p_doc_bar) +
    plot_layout(design = layout,
                widths = c(4, bar_width_ratio, 4, bar_width_ratio),
                guides = "collect")

final_plot
out_path <- file.path(out_dir, "figure3_trends_summary.png")
ggsave(out_path, final_plot, width = 13, height = 9, dpi = 300)
cat("saved:", out_path, "\n")
