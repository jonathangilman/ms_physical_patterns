# ============================================================
# 07_figure6_biplot.R  (produces manuscript Figure 6)
#
# PURPOSE
#   Assemble the three mechanistic biplots into a single
#   publication figure:
#
#   Left (full height):  pH × spCond  — the hero panel
#                        acid recovery signature shading +
#                        quadrant process labels
#
#   Right top:           temp × spCond  — hydroclimatic null
#   Right bottom:        Q × spCond     — hydrologic null
#
#   Together the right column argues: "neither warming nor
#   discharge decline predicts ionic strength direction —
#   but acid recovery does (left panel)."
#
# AXIS SCALING
#   Manual zoom at 85th percentile of absolute values (tighter
#   than the individual scripts' 97th pct) to spread the central
#   cluster. Points outside the display window are simply not
#   plotted (clamped/excluded from view) -- no border markers.
#
# LEGEND
#   Single shared legend below the full figure.
#
# OUTPUT
#   figures/paper/figure3_combined.png   (14 × 8 in, 300 dpi)
#
# INPUTS
#   data_working/plot_data/trajectory_biplot_table.rds
#   (same as figure3_biplots.R — no additional files needed)
# ============================================================

rm(list = ls())

suppressPackageStartupMessages({
    library(here)
    library(tidyverse)
    library(ggrepel)
    library(patchwork)
    library(macrosheds)
})

source(here("src", "setup.R"))

# ============================================================
# CONFIG
# ============================================================

PATH_MASTER <- here("data_working", "plot_data",
                    "trajectory_biplot_table.rds")
OUT_DIR     <- here("figures", "paper")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

site_label_map <- c(
    "w8"     = "HBEF W8",
    "w9"     = "HBEF W9",
    "W-9"    = "Sleepers R.",
    "NAVAJO" = "Navajo",
    "ALBION" = "Albion",
    "GREEN4" = "Green L.",
    "N01B"   = "Konza N01B",
    "WS77"   = "Santee WS77",
    "WS79"   = "Santee WS79",
    "CJ"     = "Bonanza Cr."
)

doc_levels <- c("Sig. increase", "Sig. decrease",
                "Non-significant", "Insufficient data")

doc_colors <- c(
    "Sig. increase"     = "#D7191C",
    "Sig. decrease"     = "#2C7BB6",
    "Non-significant"   = "grey55",
    "Insufficient data" = "grey72"
)

doc_shapes <- c(
    "Sig. increase"     = 16,
    "Sig. decrease"     = 16,
    "Non-significant"   = 16,
    "Insufficient data" = 4
)

doc_sizes <- c(
    "Sig. increase"     = 2.4,
    "Sig. decrease"     = 2.4,
    "Non-significant"   = 1.7,
    "Insufficient data" = 1.8
)

# Tighter zoom than the exploratory scripts — spreads central cluster
CLIP_PCT <- 0.85
CLIP_PAD <- 1.05

# ============================================================
# HELPERS
# ============================================================

clip_lim <- function(x, p = CLIP_PCT, pad = CLIP_PAD) {
    x <- x[is.finite(x)]
    quantile(abs(x), probs = p, na.rm = TRUE) * pad
}

make_doc_class <- function(cls, reason) {
    is_ok <- !is.na(reason) & reason == "ok"
    case_when(
        is_ok & cls == "sig_positive" ~ "Sig. increase",
        is_ok & cls == "sig_negative" ~ "Sig. decrease",
        is_ok & cls == "non_sig"      ~ "Non-significant",
        TRUE                          ~ "Insufficient data"
    )
}

theme_pub <- function(base_size = 11) {
    theme_classic(base_size = base_size) +
        theme(
            panel.border     = element_rect(color = "grey40", fill = NA,
                                            linewidth = 0.6),
            panel.grid.major = element_line(color = "grey93",
                                            linewidth = 0.3),
            axis.line        = element_blank(),
            axis.ticks       = element_line(color = "grey40",
                                            linewidth = 0.4),
            axis.title       = element_text(size = 10),
            axis.text        = element_text(size = 8.5, color = "grey20"),
            legend.position  = "none",
            plot.margin      = margin(6, 8, 6, 8)
        )
}

# ── clip_border_points ───────────────────────────────────────
# For points outside [-xlim, xlim] x [-ylim, ylim]:
#   - Clamp to the border edge
#   - Assign a triangle shape pointing inward toward the origin
#   - Return a data frame ready for geom_point()
#
# shape encoding:
#   24 = triangle pointing up    (point below bottom border)
#   25 = triangle pointing down  (point above top border)
#   > = triangle pointing right  (point left of left border)  → shape 23 rotated
#   < = triangle pointing left   (point right of right border)
# ggplot2 has shapes 24 (up) and 25 (down) natively.
# For left/right we use shape 23 (diamond) as a fallback — clean enough.
#
clip_border_points <- function(df, xlim, ylim) {

    outside <- df %>%
        filter(
            is.finite(x_val) & is.finite(y_val),
            abs(x_val) > xlim | abs(y_val) > ylim
        ) %>%
        mutate(
            # Clamp to border
            x_clamped = pmax(-xlim, pmin(xlim, x_val)),
            y_clamped = pmax(-ylim, pmin(ylim, y_val)),

            # Determine which border was hit and assign inward-pointing shape
            # Priority: corners → whichever axis is more exceeded
            x_exceeded = abs(x_val) > xlim,
            y_exceeded = abs(y_val) > ylim,
            x_excess   = abs(x_val) / xlim,
            y_excess   = abs(y_val) / ylim,

            border_shape = case_when(
                # Top border (y > ylim): triangle pointing down (25)
                y_exceeded & (!x_exceeded | y_excess >= x_excess) & y_val > 0 ~ 25,
                # Bottom border (y < -ylim): triangle pointing up (24)
                y_exceeded & (!x_exceeded | y_excess >= x_excess) & y_val < 0 ~ 24,
                # Right border (x > xlim): triangle pointing left (◁) → shape 23
                x_exceeded & x_val > 0  ~ 23,
                # Left border (x < -xlim): triangle pointing right (▷) → shape 23
                x_exceeded & x_val < 0  ~ 23,
                TRUE ~ 23
            ),

            # Nudge slightly inside border so triangle is fully visible
            x_plot = case_when(
                x_clamped ==  xlim ~ xlim  * 0.97,
                x_clamped == -xlim ~ -xlim * 0.97,
                TRUE               ~ x_clamped
            ),
            y_plot = case_when(
                y_clamped ==  ylim ~ ylim  * 0.97,
                y_clamped == -ylim ~ -ylim * 0.97,
                TRUE               ~ y_clamped
            )
        )

    outside
}

# ── Core biplot builder ──────────────────────────────────────
# d_main        : tibble with x_val, y_val, doc_class, is_labeled, site_label
# xlim / ylim   : symmetric half-widths (from clip_lim)
# shade_quadrant: optional list for shaded region + label + arrow
# show_legend   : if TRUE, draws a dummy legend (used for extraction only)
make_panel <- function(d_main, xlim, ylim,
                       xlab, ylab,
                       shade_quadrant  = NULL,
                       corner_labels   = NULL,
                       process_labels  = NULL,
                       show_legend     = FALSE,
                       base_size       = 11) {

    # Split into inside / outside
    d_inside  <- d_main %>%
        filter(is.finite(x_val), is.finite(y_val),
               abs(x_val) <= xlim, abs(y_val) <= ylim)

    d_outside <- clip_border_points(d_main, xlim, ylim)

    p <- ggplot()

    # Optional shaded quadrant
    if (!is.null(shade_quadrant)) {
        sq <- shade_quadrant
        p <- p + annotate("rect",
                          xmin = sq$xmin, xmax = sq$xmax,
                          ymin = sq$ymin, ymax = sq$ymax,
                          fill = "#FDDBC7", alpha = 0.35)
        if (!is.null(sq$label))
            p <- p + annotate("text",
                              x = sq$label_x, y = sq$label_y,
                              label = sq$label,
                              hjust = 1, vjust = 0.5,
                              size = 2.8, color = "#8B3A00",
                              fontface = "bold.italic",
                              lineheight = 0.9)
        if (!is.null(sq$arrow))
            p <- p + annotate("segment",
                              x    = sq$arrow$x,    xend = sq$arrow$xend,
                              y    = sq$arrow$y,    yend = sq$arrow$yend,
                              arrow = arrow(length = unit(0.18, "cm"),
                                            type = "closed"),
                              color = "#8B3A00",
                              linewidth = 0.6, alpha = 0.55)
    }

    p <- p +
        geom_hline(yintercept = 0, linewidth = 0.45, color = "grey50") +
        geom_vline(xintercept = 0, linewidth = 0.45, color = "grey50")

    # Inside points: NS first, then sig on top
    p <- p +
        geom_point(
            data  = d_inside %>% filter(!is_labeled),
            aes(x = x_val, y = y_val,
                color = doc_class, size = doc_class,
                shape = doc_class),
            alpha = 0.80
        ) +
        # Labeled sig-DOC: outer ring
        geom_point(
            data  = d_inside %>% filter(is_labeled),
            aes(x = x_val, y = y_val, color = doc_class),
            shape = 21, size = 4.5, stroke = 1.2, fill = NA
        ) +
        # Labeled sig-DOC: inner point
        geom_point(
            data  = d_inside %>% filter(is_labeled),
            aes(x = x_val, y = y_val,
                color = doc_class, size = doc_class),
            shape = 16, alpha = 1
        ) +
        geom_text_repel(
            data          = d_inside %>% filter(is_labeled),
            aes(x         = x_val, y = y_val,
                label     = site_label, color = doc_class),
            size          = 2.5,
            box.padding   = 0.40,
            point.padding = 0.25,
            segment.size  = 0.25,
            segment.color = "grey55",
            show.legend   = FALSE,
            max.overlaps  = 20,
            seed          = 42
        )

    # Points outside the display window are simply not plotted here.
    # d_outside is still computed above for the audit prints below.

    # Scales
    p <- p +
        scale_color_manual(values = doc_colors,
                           name = "DOC trend", drop = FALSE) +
        scale_shape_manual(values = doc_shapes,
                           name = "DOC trend", drop = FALSE) +
        scale_size_manual( values = doc_sizes,
                           name = "DOC trend", drop = FALSE) +
        coord_cartesian(xlim   = c(-xlim, xlim),
                        ylim   = c(-ylim, ylim),
                        expand = FALSE, clip = "off") +
        labs(x = xlab, y = ylab) +
        theme_pub(base_size)

    # Corner labels (directional)
    if (!is.null(corner_labels)) {
        cl <- corner_labels
        p <- p +
            annotate("text", x = -xlim*0.96, y =  ylim*0.96,
                     label = cl$tl, hjust = 0, vjust = 1,
                     size = 2.8, color = "grey40") +
            annotate("text", x =  xlim*0.96, y =  ylim*0.96,
                     label = cl$tr, hjust = 1, vjust = 1,
                     size = 2.8, color = "grey40") +
            annotate("text", x = -xlim*0.96, y = -ylim*0.96,
                     label = cl$bl, hjust = 0, vjust = 0,
                     size = 2.8, color = "grey40") +
            annotate("text", x =  xlim*0.96, y = -ylim*0.96,
                     label = cl$br, hjust = 1, vjust = 0,
                     size = 2.8, color = "grey40")
    }

    # Process labels (bold italic brown)
    if (!is.null(process_labels)) {
        for (pl in process_labels) {
            p <- p + annotate("text",
                              x = pl$x, y = pl$y,
                              label = pl$label,
                              hjust = pl$hjust, vjust = 0.5,
                              size = 2.8, color = "#8B3A00",
                              fontface = "bold.italic",
                              lineheight = 0.9)
        }
    }

    if (show_legend) {
        p <- p + theme(legend.position = "bottom",
                       legend.title    = element_text(size = 10,
                                                      face = "bold"),
                       legend.text     = element_text(size = 9))
    }

    p
}

# ============================================================
# LOAD + FILTER
# ============================================================

stopifnot(file.exists(PATH_MASTER))
raw <- readRDS(PATH_MASTER)

site_data <- ms_load_sites()

excluded_tz <- c("Antarctica/McMurdo", "Europe/Stockholm",
                 "America/Puerto_Rico")
# excluded_domain <- "plum"   # uncomment to exclude Plum Island

conus_sites <- site_data %>%
    filter(!timezone_olson %in% excluded_tz) %>%
    # filter(!domain %in% excluded_domain) %>%
    pull(site_code)

d0 <- raw %>%
    filter(site_code %in% conus_sites) %>%
    distinct(site_code, .keep_all = TRUE) %>%
    mutate(
        doc_class  = factor(
            make_doc_class(as.character(DOC_trend_class),
                           as.character(DOC_trend_reason)),
            levels = doc_levels
        ),
        is_sig_doc = doc_class %in% c("Sig. increase", "Sig. decrease"),
        is_labeled = site_code %in% names(site_label_map) & is_sig_doc,
        site_label = if_else(is_labeled,
                             site_label_map[site_code],
                             NA_character_)
    )

cat("\n--- DOC class counts ---\n")
print(d0 %>% count(doc_class))

# ============================================================
# PANEL 1: pH × spCond  (hero)
# ============================================================

d1 <- d0 %>%
    filter(pH_trend_reason     == "ok",
           spCond_trend_reason == "ok",
           !is.na(pH_slope_sen),
           !is.na(spCond_slope_sen)) %>%
    mutate(x_val = pH_slope_sen,
           y_val = spCond_slope_sen)

xlim1 <- clip_lim(d1$x_val)
ylim1 <- clip_lim(d1$y_val)

cat("\npH x spCond: n =", nrow(d1),
    "| outside display:", sum(abs(d1$x_val) > xlim1 |
                                  abs(d1$y_val) > ylim1, na.rm = TRUE), "\n")

shade1 <- list(
    xmin    =  0,       xmax    =  xlim1,
    ymin    = -ylim1,   ymax    =  0,
    label   = "Acid recovery\nsignature",
    label_x =  xlim1 * 0.97,
    label_y = -ylim1 * 0.70,
    arrow   = list(x    = xlim1 * 0.22, xend = xlim1 * 0.55,
                   y    = -ylim1 * 0.08, yend = -ylim1 * 0.44)
)

corners1 <- list(
    tl = "pH\u2193 spCond\u2191",
    tr = "pH\u2191 spCond\u2191",
    bl = "pH\u2193 spCond\u2193",
    br = "pH\u2191 spCond\u2193"
)

process1 <- list(
    list(x = -xlim1*0.97, y =  ylim1*0.68,
         label = "Acidification",       hjust = 0),
    list(x =  xlim1*0.97, y =  ylim1*0.68,
         label = "Enhanced\nweathering", hjust = 1)
)

p1 <- make_panel(d1, xlim1, ylim1,
                 xlab = expression("pH Sen slope (pH units yr"^{-1}*")"),
                 ylab = expression("Sp. cond. Sen slope ("*mu*"S cm"^{-1}~yr^{-1}*")"),
                 shade_quadrant = shade1,
                 corner_labels  = corners1,
                 process_labels = process1)

# ============================================================
# PANEL 2: temp × spCond
# ============================================================

d2 <- d0 %>%
    filter(spCond_trend_reason == "ok",
           !is.na(temp_trend),
           !is.na(spCond_slope_sen)) %>%
    mutate(x_val = temp_trend,
           y_val = spCond_slope_sen)

xlim2 <- clip_lim(d2$x_val)
ylim2 <- clip_lim(d2$y_val)

cat("\ntemp x spCond: n =", nrow(d2),
    "| outside display:", sum(abs(d2$x_val) > xlim2 |
                                  abs(d2$y_val) > ylim2, na.rm = TRUE), "\n")

corners2 <- list(
    tl = "Temp\u2193 spCond\u2191",
    tr = "Temp\u2191 spCond\u2191",
    bl = "Temp\u2193 spCond\u2193",
    br = "Temp\u2191 spCond\u2193"
)

p2 <- make_panel(d2, xlim2, ylim2,
                 xlab = expression("Air temp. slope (\u00b0C yr"^{-1}*")"),
                 ylab = expression("Sp. cond. slope ("*mu*"S cm"^{-1}~yr^{-1}*")"),
                 shade_quadrant = NULL,
                 corner_labels  = corners2)

# ============================================================
# PANEL 3: Q × spCond
# ============================================================

d3 <- d0 %>%
    filter(spCond_trend_reason == "ok",
           !is.na(spCond_slope_sen)) %>%
    mutate(
        has_q = !is.na(q_mean_trend_reason) &
            q_mean_trend_reason == "ok",
        x_val = if_else(has_q, q_mean_slope_sen, NA_real_),
        y_val = spCond_slope_sen
    ) %>%
    filter(!is.na(x_val))

# Sig-DOC sites with no Q — shown as X on y-axis at x = 0
d3_noq <- d0 %>%
    filter(spCond_trend_reason == "ok",
           !is.na(spCond_slope_sen),
           is_sig_doc,
           is.na(q_mean_trend_reason) |
               q_mean_trend_reason != "ok") %>%
    mutate(x_val = 0, y_val = spCond_slope_sen)

xlim3 <- clip_lim(d3$x_val)
ylim3 <- clip_lim(d3$y_val)

cat("\nQ x spCond: n =", nrow(d3),
    "| outside display:", sum(abs(d3$x_val) > xlim3 |
                                  abs(d3$y_val) > ylim3, na.rm = TRUE),
    "| no-Q sig sites:", nrow(d3_noq), "\n")

corners3 <- list(
    tl = "Q\u2193 spCond\u2191",
    tr = "Q\u2191 spCond\u2191",
    bl = "Q\u2193 spCond\u2193",
    br = "Q\u2191 spCond\u2193"
)

process3 <- list(
    list(x =  xlim3*0.97, y = -ylim3*0.68,
         label = "Dilution",             hjust = 1),
    list(x = -xlim3*0.97, y =  ylim3*0.68,
         label = "Concentration\neffect", hjust = 0)
)

p3 <- make_panel(d3, xlim3, ylim3,
                 xlab = expression("Mean Q slope (mm day"^{-1}~yr^{-1}*")"),
                 ylab = expression("Sp. cond. slope ("*mu*"S cm"^{-1}~yr^{-1}*")"),
                 shade_quadrant = NULL,
                 corner_labels  = corners3,
                 process_labels = process3)

# Add no-Q sig sites as X marks at x = 0
if (nrow(d3_noq) > 0) {
    p3 <- p3 +
        geom_point(
            data = d3_noq %>%
                filter(abs(y_val) <= ylim3),
            aes(x = x_val, y = y_val, color = doc_class),
            shape = 4, size = 1.8, stroke = 0.7,
            show.legend = FALSE
        )
}

# ============================================================
# LEGEND PANEL
# Extracted from a dummy plot with show_legend = TRUE
# ============================================================

p_legend_source <- make_panel(
    d1 %>% slice(1:5), xlim1, ylim1,
    xlab = "", ylab = "",
    show_legend = TRUE
) +
    guides(
        color = guide_legend(
            title    = "DOC trend",
            override.aes = list(
                shape  = c(16, 16, 16, 4),
                size   = c(3,  3,  2.5, 2.5),
                stroke = c(0,  0,  0,   0.8)
            )
        ),
        shape = "none",
        size  = "none"
    )

legend_grob <- cowplot::get_legend(p_legend_source)

# ============================================================
# ASSEMBLE
# Left:  p1 (full height)
# Right: p2 (top) / p3 (bottom)
# Bottom: legend
# ============================================================

right_col <- (p2 / p3) +
    plot_layout(ncol = 1, heights = c(1, 1))

main_grid <- (p1 | right_col) +
    plot_layout(ncol = 2, widths = c(2, 1.2))

final <- main_grid /
    cowplot::plot_grid(legend_grob) +
    plot_layout(heights = c(10, 0.8)) +
    plot_annotation(
        tag_levels = list(c("a", "b", "c")),
        theme = theme(
            plot.tag = element_text(size = 12, face = "bold",
                                    color = "grey20")
        )
    )

out_path <- file.path(OUT_DIR, "figure3_combined.png")
ggsave(out_path, final,
       width = 13, height = 7.5, dpi = 300, bg = "white")
cat("\nSaved:", out_path, "\n")
cat("\nNote: points outside the display window (85th pct clip) are not\n")
cat("plotted. All data retained in underlying table.\n")



# ============================================================
# FIGURE 4: Three-panel ionic strength causal chain
#
# Panel a: pH × spCond     — observe the IS bifurcation
# Panel b: SO4_S × spCond  — explain what drives IS
# Panel c: spCond × DOC    — test whether IS predicts DOC
# ============================================================

CLIP_PCT_F4 <- 0.95
CLIP_PAD_F4 <- 1.05

clip_lim_f4 <- function(x) {
    x <- x[is.finite(x)]
    quantile(abs(x), probs = CLIP_PCT_F4, na.rm = TRUE) * CLIP_PAD_F4
}

within_window <- function(df, xl, yl) {
    df %>% filter(
        is.finite(x_val), is.finite(y_val),
        abs(x_val) <= xl, abs(y_val) <= yl
    )
}

# ── Data ──────────────────────────────────────────────────────

# Panel a: pH × spCond
xlim_a <- clip_lim_f4(d1$x_val) * 1.22
ylim_a <- clip_lim_f4(d1$y_val)

# Panel b: SO4_S × spCond
db <- d0 %>%
    filter(
        SO4_S_trend_reason  == "ok",
        spCond_trend_reason == "ok",
        !is.na(SO4_S_slope_sen),
        !is.na(spCond_slope_sen)
    ) %>%
    mutate(x_val = SO4_S_slope_sen, y_val = spCond_slope_sen)

xlim_b <- clip_lim_f4(db$x_val) * 1.05
ylim_b <- clip_lim_f4(db$y_val)

# Panel c: spCond × DOC
# Bonanza Cr. clipped intentionally — noted in caption
dc <- d0 %>%
    filter(
        spCond_trend_reason == "ok",
        DOC_trend_reason    == "ok",
        !is.na(spCond_slope_sen),
        !is.na(DOC_slope_sen)
    ) %>%
    mutate(x_val = spCond_slope_sen, y_val = DOC_slope_sen)

xlim_c <- clip_lim_f4(dc$x_val)
ylim_c  <- max(abs(dc$y_val[is.finite(dc$y_val)]), na.rm = TRUE) * 0.55

# ── Audit ─────────────────────────────────────────────────────
cat("\nFig 4 site counts:\n")
cat("  a:", nrow(d1 %>% filter(is.finite(x_val), is.finite(y_val))), "\n")
cat("  b:", nrow(db), "\n")
cat("  c:", nrow(dc), "\n")

clipped_n <- function(df, xl, yl)
    sum(abs(df$x_val) > xl | abs(df$y_val) > yl, na.rm = TRUE)
cat("\nClipped:\n")
cat("  a:", clipped_n(d1, xlim_a, ylim_a), "\n")
cat("  b:", clipped_n(db, xlim_b, ylim_b), "\n")
cat("  c:", clipped_n(dc, xlim_c, ylim_c),
    " (Bonanza Cr. intentional — report in caption)\n")

# ── Helpers ───────────────────────────────────────────────────

# Panel c uses more aggressive repel to separate Niwot cluster
layer_points <- function(df_plot, repel_padding = 0.45) {
    list(
        geom_point(
            data  = df_plot %>% filter(doc_class == "Non-significant"),
            aes(x = x_val, y = y_val),
            color = "grey55", size = 1.8, alpha = 0.65
        ),
        geom_point(
            data  = df_plot %>% filter(doc_class == "Insufficient data"),
            aes(x = x_val, y = y_val),
            shape = 4, color = "grey72", size = 1.8, stroke = 0.6
        ),
        geom_point(
            data  = df_plot %>% filter(is_sig_doc),
            aes(x = x_val, y = y_val, color = doc_class),
            shape = 21, size = 4.0, stroke = 1.6,
            show.legend = FALSE
        ),
        ggrepel::geom_text_repel(
            data         = df_plot %>% filter(is_labeled),
            aes(x = x_val, y = y_val,
                label = site_label, color = doc_class),
            size         = 3.0, fontface = "bold",
            box.padding  = repel_padding,
            point.padding = 0.35,
            max.overlaps = 20, seed = 42,
            show.legend  = FALSE
        ),
        scale_color_manual(values = doc_colors, guide = "none")
    )
}

theme_fig4 <- function() {
    theme_classic(base_size = 11) +
        theme(
            panel.border     = element_rect(color = "grey40", fill = NA,
                                            linewidth = 0.6),
            panel.grid.major = element_line(color = "grey96",
                                            linewidth = 0.3),
            axis.line        = element_blank(),
            axis.ticks       = element_line(color = "grey40",
                                            linewidth = 0.4),
            axis.title       = element_text(size = 10.5),
            axis.text        = element_text(size = 9, color = "grey20"),
            legend.position  = "none",
            plot.margin      = margin(10, 14, 10, 10)
        )
}

base_layers <- function(xl, yl) {
    list(
        geom_hline(yintercept = 0, color = "grey45", linewidth = 0.45),
        geom_vline(xintercept = 0, color = "grey45", linewidth = 0.45),
        scale_x_continuous(limits = c(-xl, xl),
                           expand = expansion(mult = 0.01)),
        scale_y_continuous(limits = c(-yl, yl),
                           expand = expansion(mult = 0.01)),
        theme_fig4()
    )
}

shade_quad <- function(xmin, xmax, ymin, ymax) {
    annotate("rect", xmin = xmin, xmax = xmax,
             ymin = ymin, ymax = ymax,
             fill = "#FDDBC7", alpha = 0.35)
}

shade_grey <- function(xmin, xmax, ymin, ymax) {
    annotate("rect", xmin = xmin, xmax = xmax,
             ymin = ymin, ymax = ymax,
             fill = "grey88", alpha = 0.35)   # lighter than before
}

clabel <- function(x, y, label, hjust = 0) {
    annotate("text", x = x, y = y, label = label,
             hjust = hjust, vjust = 0.5,
             size = 2.8, color = "grey55")
}

plabel <- function(x, y, label, hjust = 0) {
    annotate("text", x = x, y = y, label = label,
             hjust = hjust, size = 3.2,
             color = "#8B3A00", fontface = "bold.italic",
             lineheight = 0.9)
}

glabel <- function(x, y, label, hjust = 0) {
    annotate("text", x = x, y = y, label = label,
             hjust = hjust, size = 3.2,
             color = "grey55", fontface = "bold.italic",
             lineheight = 0.9)
}

# ── PANEL A ───────────────────────────────────────────────────
da_plot <- within_window(d1, xlim_a, ylim_a)

pA <- ggplot() +
    shade_grey(-xlim_a, 0, -ylim_a, 0) +
    shade_quad(0, xlim_a, -ylim_a, 0) +
    base_layers(xlim_a, ylim_a) +
    layer_points(da_plot) +

    clabel(-xlim_a * 0.99,  ylim_a * 0.97, "pH\u2193 spCond\u2191", hjust = 0) +
    clabel( xlim_a * 0.99,  ylim_a * 0.97, "pH\u2191 spCond\u2191", hjust = 1) +
    clabel(-xlim_a * 0.99, -ylim_a * 0.97, "pH\u2193 spCond\u2193", hjust = 0) +
    clabel( xlim_a * 0.99, -ylim_a * 0.97, "pH\u2191 spCond\u2193", hjust = 1) +

    plabel(-xlim_a * 0.99,  ylim_a * 0.78, "Acidification",            hjust = 0) +
    plabel( xlim_a * 0.99,  ylim_a * 0.78, "Enhanced\nweathering",     hjust = 1) +
    plabel( xlim_a * 0.99, -ylim_a * 0.72, "Acid recovery\nsignature", hjust = 1) +
    glabel(-xlim_a * 0.99, -ylim_a * 0.72, "No known\nmechanism",      hjust = 0) +

    labs(
        x = expression("pH Sen slope (pH units yr"^{-1}*")"),
        y = expression("Sp. cond. Sen slope ("*mu*"S cm"^{-1}~"yr"^{-1}*")")
    )

# ── PANEL B ───────────────────────────────────────────────────
db_plot <- within_window(db, xlim_b, ylim_b)

pB <- ggplot() +
    shade_grey(0, xlim_b, -ylim_b, 0) +
    shade_quad(-xlim_b, 0, -ylim_b, 0) +
    base_layers(xlim_b, ylim_b) +
    layer_points(db_plot) +

    clabel(-xlim_b * 0.99,  ylim_b * 0.97, "SO\u2084\u2193 spCond\u2191", hjust = 0) +
    clabel( xlim_b * 0.99,  ylim_b * 0.97, "SO\u2084\u2191 spCond\u2191", hjust = 1) +
    clabel(-xlim_b * 0.99, -ylim_b * 0.97, "SO\u2084\u2193 spCond\u2193", hjust = 0) +
    clabel( xlim_b * 0.99, -ylim_b * 0.97, "SO\u2084\u2191 spCond\u2193", hjust = 1) +

    plabel( xlim_b * 0.99,  ylim_b * 0.78, "Enhanced\nweathering",        hjust = 1) +
    plabel(-xlim_b * 0.99, -ylim_b * 0.72, "Deposition\nrecovery",        hjust = 0) +
    plabel(-xlim_b * 0.99,  ylim_b * 0.78, "IS decoupled\nfrom SO\u2084", hjust = 0) +
    glabel( xlim_b * 0.99, -ylim_b * 0.72, "No known\nmechanism",         hjust = 1) +

    labs(
        x = expression("Stream SO"[4]^{"2\u2212"}~"Sen slope (mg L"^{-1}~"yr"^{-1}*")"),
        y = expression("Sp. cond. Sen slope ("*mu*"S cm"^{-1}~"yr"^{-1}*")")
    )

# ── PANEL C ───────────────────────────────────────────────────
dc_plot <- within_window(dc, xlim_c, ylim_c)

pC <- ggplot() +
    # Shade acid recovery outcome only (IS↓ DOC↑ = upper left)
    # Enhanced weathering / suppression quadrant left unshaded —
    # it's a real finding but not the central thesis
    shade_quad(-xlim_c, 0, 0, ylim_c) +
    base_layers(xlim_c, ylim_c) +

    # Use higher box.padding for panel c to separate Niwot cluster
    layer_points(dc_plot, repel_padding = 0.65) +

    clabel(-xlim_c * 0.99,  ylim_c * 0.97, "IS\u2193 DOC\u2191", hjust = 0) +
    clabel( xlim_c * 0.99,  ylim_c * 0.97, "IS\u2191 DOC\u2191", hjust = 1) +
    clabel(-xlim_c * 0.99, -ylim_c * 0.97, "IS\u2193 DOC\u2193", hjust = 0) +
    clabel( xlim_c * 0.99, -ylim_c * 0.97, "IS\u2191 DOC\u2193", hjust = 1) +

    plabel(-xlim_c * 0.99,  ylim_c * 0.78,
           "Consistent with\nIS-mediated DOC\nrelease",  hjust = 0) +
    plabel( xlim_c * 0.99, -ylim_c * 0.72,
            "IS-mediated\nDOC suppression",          hjust = 1) +
    glabel( xlim_c * 0.99,  ylim_c * 0.78,
            "IS and DOC\ndecoupled",                 hjust = 1) +
    glabel(-xlim_c * 0.99, -ylim_c * 0.72,
           "Contradicts IS\nmechanism",             hjust = 0) +

    labs(
        x = expression("Sp. cond. Sen slope ("*mu*"S cm"^{-1}~"yr"^{-1}*")"),
        y = expression("DOC Sen slope (mg L"^{-1}~"yr"^{-1}*")")
    )

# ── Legend — as a standalone patchwork panel ──────────────────
legend_df <- data.frame(
    label     = c("Significant increase", "Significant decrease",
                  "Non-significant", "Insufficient data"),
    x         = 1:4,
    y         = rep(1, 4),
    doc_class = factor(doc_levels, levels = doc_levels)
)

p_legend_standalone <- ggplot(legend_df,
                              aes(x = x, y = y, color = doc_class,
                                  shape = doc_class, size = doc_class)) +
    geom_point(stroke = 1.6) +
    geom_text(aes(label = label, y = 0.5),
              color = "grey20", size = 3.0,
              hjust = 0.5, vjust = 1) +
    scale_color_manual(values = doc_colors,   guide = "none") +
    scale_shape_manual(values = c(21, 21, 16, 4), guide = "none") +
    scale_size_manual( values = c(4,  4,  3,  3), guide = "none") +
    scale_x_continuous(limits = c(0.5, 4.5)) +
    scale_y_continuous(limits = c(0, 1.5)) +
    theme_void() +
    theme(plot.margin = margin(4, 0, 8, 0))

# ── Assemble ──────────────────────────────────────────────────
fig4_final <- (pA / pB / pC / p_legend_standalone) +
    plot_layout(ncol = 1, heights = c(1, 1, 1, 0.08)) +
    plot_annotation(
        tag_levels = list(c("a", "b", "c", "")),
        theme = theme(
            plot.tag = element_text(size = 13, face = "bold",
                                    color = "grey20")
        )
    )

out_fig4 <- file.path(OUT_DIR, "figure4_ionchem.png")
ggsave(out_fig4, fig4_final,
       width = 7, height = 19, dpi = 300, bg = "white")
cat("\nSaved:", out_fig4, "\n")
cat("Caption note: Bonanza Cr. (spCond slope = +0.66 µS cm-1 yr-1,",
    "DOC slope = -0.32 mg L-1 yr-1) falls outside the panel c display",
    "window. Its position (IS\u2191, DOC\u2193) is consistent with",
    "IS-mediated DOC suppression driven by permafrost thaw.\n")


# ── Panel a with legend — slide export ────────────────────────

layer_points <- function(df_plot, repel_padding = 0.45, show_legend = FALSE) {
    list(
        geom_point(
            data = df_plot %>% filter(doc_class == "Non-significant"),
            aes(x = x_val, y = y_val, color = doc_class, shape = doc_class),
            size = 2.8, alpha = 0.65, stroke = 0,
            show.legend = show_legend
        ),
        geom_point(
            data = df_plot %>% filter(doc_class == "Insufficient data"),
            aes(x = x_val, y = y_val, color = doc_class, shape = doc_class),
            size = 2.8, stroke = 0.6,
            show.legend = show_legend
        ),
        geom_point(
            data = df_plot %>% filter(is_sig_doc),
            aes(x = x_val, y = y_val, color = doc_class, shape = doc_class),
            size = 5.0, stroke = 1.6,
            show.legend = show_legend
        ),
        ggrepel::geom_text_repel(
            data          = df_plot %>% filter(is_labeled),
            aes(x = x_val, y = y_val,
                label = site_label, color = doc_class),
            size          = 3.0, fontface = "bold",
            box.padding   = repel_padding,
            point.padding = 2.35,
            max.overlaps  = 20, seed = 42,
            show.legend   = FALSE
        ),
        scale_color_manual(
            values = c(doc_colors,
                       "Non-significant"   = "grey55",
                       "Insufficient data" = "grey72"),
            name   = "DOC trend:",
            labels = c("Significant increase", "Significant decrease",
                       "Non-significant", "Insufficient data"),
            guide  = if (show_legend) "legend" else "none"
        ),
        scale_shape_manual(
            values = c("Sig. increase"     = 21,
                       "Sig. decrease"     = 21,
                       "Non-significant"   = 16,
                       "Insufficient data" = 4),
            name   = "DOC trend:",
            labels = c("Significant increase", "Significant decrease",
                       "Non-significant", "Insufficient data"),
            guide  = "none"
        )
    )
}

pA_legend <- ggplot() +
    shade_grey(-xlim_a, 0, -ylim_a, 0) +
    shade_quad(0, xlim_a, -ylim_a, 0) +
    base_layers(xlim_a, ylim_a) +
    layer_points(da_plot, show_legend = TRUE) +

    clabel(-xlim_a * 0.99,  ylim_a * 0.97, "pH\u2193 spCond\u2191", hjust = 0) +
    clabel( xlim_a * 0.99,  ylim_a * 0.97, "pH\u2191 spCond\u2191", hjust = 1) +
    clabel(-xlim_a * 0.99, -ylim_a * 0.97, "pH\u2193 spCond\u2193", hjust = 0) +
    clabel( xlim_a * 0.99, -ylim_a * 0.97, "pH\u2191 spCond\u2193", hjust = 1) +

    plabel(-xlim_a * 0.99,  ylim_a * 0.78, "Acidification",            hjust = 0) +
    plabel( xlim_a * 0.99,  ylim_a * 0.78, "Enhanced\nweathering",     hjust = 1) +
    plabel( xlim_a * 0.99, -ylim_a * 0.72, "Acid recovery\nsignature", hjust = 1) +
    glabel(-xlim_a * 0.99, -ylim_a * 0.72, "No known\nmechanism",      hjust = 0) +

    guides(
        color = guide_legend(
            nrow           = 1,
            title.position = "left",
            override.aes   = list(
                shape  = c(21,        21,        16,              4        ),
                size   = c(4.0,       4.0,       1.8,             1.8     ),
                stroke = c(1.6,       1.6,       0,               0.6     ),
                fill   = c("white",   "white",   "grey55",        NA      ),
                color  = c("#D7191C", "#2C7BB6", "grey55",        "grey72")
            )
        ),
        shape = "none"
    ) +
    theme(
        legend.position  = "bottom",
        legend.direction = "horizontal",
        legend.title     = element_text(size = 8.5, face = "bold",
                                        color = "grey20"),
        legend.text      = element_text(size = 8.5, color = "grey20"),
        legend.key.size  = unit(0.35, "cm"),
        legend.key       = element_blank(),
        legend.margin    = margin(6, 0, 2, 0),
        legend.spacing.x = unit(0.2, "cm")
    ) +
    labs(
        x = expression("pH Sen slope (pH units yr"^{-1}*")"),
        y = expression("Sp. cond. Sen slope ("*mu*"S cm"^{-1}~"yr"^{-1}*")")
    )

ggsave(file.path(OUT_DIR, "figure4a_slide.png"), pA_legend,
       width = 7, height = 7.5, dpi = 300, bg = "white")
ggsave(file.path(OUT_DIR, "figure4a_slide2.png"), pA_legend,
       width = 6.5, height = 6.6, dpi = 300, bg = "white")
cat("Saved: figure4a_slide.png\n")

# ============================================================
# STANDALONE: Q x spCond ("dilution" check)
#
# Whether a changing discharge (dilution vs. concentration effect)
# explains the spCond trend, rather than acid-recovery/weathering.
# Panel p3 (built above) has this exact biplot -- q_mean_slope_sen vs
# spCond_slope_sen, quadrants labeled Dilution / Concentration effect
# -- saved here standalone, with its own legend, rather than only as
# part of the 3-panel composite.
#
# NOTE: d3 (built above at the Panel 3 section) already requires BOTH
# q_mean_trend_reason == "ok" AND spCond_trend_reason == "ok" -- this
# is very likely a small sample. Audit below prints exactly how small,
# and whether the sig-DOC case-study sites (the ones a reader will
# actually look at) even have a plotted Q value at all, since d3_noq
# (built in the Panel 3 section) tracks sig-DOC sites that got dropped
# for lacking a usable Q trend.
# ============================================================

cat("\n================ Q x spCond STANDALONE AUDIT ================\n")
cat("Sites plotted (q_mean AND spCond both trend-eligible):", nrow(d3), "\n")
cat("Sig-DOC sites dropped for lacking a usable Q trend (shown as X at x=0 in\n")
cat("the composite panel, EXCLUDED here since a standalone dilution check needs\n")
cat("a real Q value, not a placeholder):", nrow(d3_noq), "\n")

cat("\nOf the", nrow(d3), "plotted sites, how many are sig-DOC (the ones that\n")
cat("actually matter for interpreting this check)?\n")
print(d3 %>% count(doc_class))

cat("\nSig-DOC sites plotted, with quadrant assignment (does Q direction match\n")
cat("spCond direction the way a pure dilution/concentration story predicts?):\n")
d3_sigdoc_quad <- d3 %>%
    filter(is_sig_doc) %>%
    mutate(
        quadrant = case_when(
            x_val > 0 & y_val > 0 ~ "Q up, spCond up (concentration effect)",
            x_val > 0 & y_val < 0 ~ "Q up, spCond down (dilution)",
            x_val < 0 & y_val > 0 ~ "Q down, spCond up (opposite of dilution)",
            x_val < 0 & y_val < 0 ~ "Q down, spCond down (opposite of concentration)",
            TRUE ~ "on axis"
        )
    ) %>%
    select(site_code, site_label, doc_class, x_val, y_val, quadrant)
print(d3_sigdoc_quad, n = Inf)
cat("----------------------------------------------------------------\n")

p3_standalone <- p3 + theme(legend.position = "none")

standalone_final <- (p3_standalone / cowplot::plot_grid(legend_grob)) +
    plot_layout(heights = c(10, 0.8))

out_q_spcond <- file.path(OUT_DIR, "figure_Q_vs_spCond_standalone.png")
ggsave(out_q_spcond, standalone_final,
       width = 7, height = 6.5, dpi = 300, bg = "white")
cat("\nSaved:", out_q_spcond, "\n")
cat("Look at the audit above BEFORE looking at the plot: if n is very small\n")
cat("or most sig-DOC sites got dropped for lacking a Q trend, that's the real\n")
cat("finding here, more than whatever the plot shows visually.\n")




library(tidyverse)
library(here)

plot_table <- readRDS(here("data_working", "plot_data", "trajectory_biplot_table.rds"))

plot_table %>%
    filter(DOC_trend_reason == "ok") %>%
    summarise(
        n_sites    = n(),
        max_years  = max(DOC_n_obs_years, na.rm = TRUE),
        median_years = median(DOC_n_obs_years, na.rm = TRUE),
        min_years  = min(DOC_n_obs_years, na.rm = TRUE)
    )
library(macrosheds)

site_data <- ms_load_sites()

site_data %>%
    summarise(
        median_area_km2 = median(ws_area_ha / 100, na.rm = TRUE),
        max_area_km2    = max(ws_area_ha / 100, na.rm = TRUE),
        min_area_km2    = min(ws_area_ha / 100, na.rm = TRUE)
    )
library(macrosheds)

site_data <- ms_load_sites()

your_sites <- plot_table %>%
    filter(DOC_trend_reason == "ok") %>%
    pull(site_code)

site_data %>%
    filter(site_code %in% your_sites) %>%
    summarise(
        n = n(),
        median_area_km2 = median(ws_area_ha / 100, na.rm = TRUE),
        max_area_km2    = max(ws_area_ha / 100, na.rm = TRUE),
        min_area_km2    = min(ws_area_ha / 100, na.rm = TRUE)
    )

# how many CONUS sites with enough DOC data
plot_table %>%
    filter(DOC_trend_reason == "ok") %>%
    left_join(site_data %>% select(site_code, latitude, longitude), by = "site_code") %>%
    summarise(
        n_total = n(),
        n_conus = sum(latitude < 50 & latitude > 24 & longitude > -125 & longitude < -66, na.rm = TRUE)
    )

ms_load_sites() %>% nrow()

