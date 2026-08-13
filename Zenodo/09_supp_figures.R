# ============================================================
# 09_supp_figures.R
#
# Four supplementary figures, each answering a different follow-up
# question about the main-text results:
#   A) Fig. S1 -- has each site's DOC concentration-discharge (C-Q)
#      relationship itself shifted, at the 8 sites with paired data
#      among those with a significant discharge trend?
#   B) Fig. S2 -- DOC trend slope vs. median stream pH, the pH-alone
#      view Fig. 6 argues against as sufficient on its own
#   C) Fig. S3 -- DOC export as a fraction of GPP, and whether
#      discharge or productivity better explains that fraction
#   D) Fig. S4 -- percentile rank of every significant-trend site
#      across seven watershed attributes
#
# These were four separate scripts. Combined here since each one is
# short on its own and none depends on another's output -- they just
# all read from the same handful of upstream tables
# (01_build_analysis_tables.R, 02_compute_trends_and_master_table.R).
# ============================================================

rm(list = ls())

suppressPackageStartupMessages({
    library(here)
    library(tidyverse)
    library(macrosheds)
    library(zyp)
    library(patchwork)
})

source(here("src", "setup.R"))

# setup.R loads a package that shadows purrr::map() with maps::map() --
# same issue documented in 11_build_supp_tables.R. Pin these explicitly
# rather than debugging it fresh in every script that hits it.
map    <- purrr::map
filter <- dplyr::filter
select <- dplyr::select
mutate <- dplyr::mutate

OUT_DIR    <- here("figures", "paper")
DIR_TABLES <- here("data_working", "tables")
dir.create(OUT_DIR,    recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_TABLES, recursive = TRUE, showWarnings = FALSE)

assert_file <- function(path) {
    if (!file.exists(path)) stop("Missing required file: ", path, call. = FALSE)
    invisible(TRUE)
}

assert_has_cols <- function(df, cols, name) {
    miss <- setdiff(cols, names(df))
    if (length(miss) > 0)
        stop(sprintf("[%s] missing columns: %s\nHas: %s",
                     name, paste(miss, collapse = ", "),
                     paste(names(df), collapse = ", ")), call. = FALSE)
    invisible(TRUE)
}

wy_from_date <- function(date) {
    yr <- lubridate::year(date)
    mo <- lubridate::month(date)
    dplyr::if_else(mo %in% c(10L, 11L, 12L), yr + 1L, yr)
}

site_data   <- ms_load_sites()
excluded_tz <- c("Antarctica/McMurdo", "Europe/Stockholm", "America/Puerto_Rico")
conus_sites <- site_data %>%
    filter(!timezone_olson %in% excluded_tz) %>%
    pull(site_code)

# ############################################################
# A) FIG. S1 -- concentration-discharge shift at the sig-Q sites
# ############################################################
# Rather than checking whether an annual DOC trend correlates with an
# annual Q trend (already covered by Table S5), look directly at
# whether a site's DOC-discharge relationship itself has
# shifted, independent of what the annual trend tests say. A flat
# annual DOC trend can hide two things moving and canceling out --
# Q's own behavior changing while the C-Q relationship also changes --
# so this checks at the sample-pair level instead of the annual-
# aggregate level everything else in this pipeline uses.
#
# For each of the sites with a significant mean-discharge trend, split
# that site's paired DOC-discharge record into its first and last
# quarter (by year) and plot DOC vs. discharge for each quarter on the
# same panel. Overlapping quarters mean stable C-Q behavior, so a flat
# DOC trend means what it looks like; a shift (different slope,
# intercept, or Q range) means the site's DOC-generating behavior
# changed even though the annual trend result doesn't show it.
#
# This uses real daily-resolution sample pairs, not annual VWM values --
# an annual-only version would give too few points per quarter per site
# to see a C-Q relationship's shape at all. It's also the one place in
# this file that drops to finer-than-annual resolution on purpose.
#
# This is a first-look diagnostic (visual + simple linear fits), not a
# formal test of whether the two quarters' slopes differ. If it turns
# up something real, an interaction-term regression (DOC ~ Q * period)
# would be the next step -- not built here until the first look says
# it's worth it.

cat("\n############################################################\n")
cat("FIG. S1 -- DOC concentration-discharge shift\n")
cat("############################################################\n")

q_trend_path <- here("data_working", "trends", "q_mean_trends.rds")
assert_file(q_trend_path)

q_trends <- readRDS(q_trend_path) %>%
    mutate(site_code = as.character(site_code))

sigq_sites <- q_trends %>%
    filter(trend_reason == "ok", trend_class %in% c("sig_positive", "sig_negative")) %>%
    select(site_code, q_trend_class = trend_class, q_slope = slope_sen)

cat("Sites with a significant q_mean trend:", nrow(sigq_sites), "\n")
cat("(Expect 22, per Table S1's mean-discharge row: 11 sig_positive +\n")
cat(" 11 sig_negative + 67 non-sig. If this isn't 22, check before\n")
cat(" trusting the rest of this section -- it assumes that count.)\n")
print(sigq_sites %>% count(q_trend_class))

if (nrow(sigq_sites) != 22) {
    cat("\n*** WARNING: expected 22 sig-Q sites, got", nrow(sigq_sites), "***\n")
    cat("*** Proceeding anyway, but this discrepancy should get checked. ***\n\n")
}

message("Loading raw DOC stream chemistry and discharge...")

chem_raw <- ms_load_product(
    macrosheds_root = here(my_ms_dir),
    prodname        = "stream_chemistry",
    warn            = FALSE
) %>%
    filter(site_code %in% sigq_sites$site_code, ms_interp == 0, var == "DOC") %>%
    tidyr::drop_na(val) %>%
    # strictly positive, not >= 0: the log-log C-Q fit below can't take
    # a zero DOC value, and a true zero reading is a detection-limit
    # artifact here, not a real observation
    filter(val > 0) %>%
    mutate(date = as.Date(date)) %>%
    group_by(site_code, date) %>%
    summarize(doc_conc = mean(val, na.rm = TRUE), .groups = "drop")

q_raw <- ms_load_product(
    macrosheds_root = here(my_ms_dir),
    prodname        = "discharge",
    warn            = FALSE
) %>%
    filter(site_code %in% sigq_sites$site_code, ms_interp == 0) %>%
    distinct(site_code, date, .keep_all = TRUE) %>%
    mutate(date = as.Date(date)) %>%
    select(site_code, date, val_q = val)

chem_q <- chem_raw %>%
    inner_join(q_raw, by = c("site_code", "date")) %>%
    filter(!is.na(val_q), val_q > 0) %>%
    mutate(water_year = wy_from_date(date))

cat("\nPaired DOC-Q sample-days:", nrow(chem_q), "\n")
cat("Sites with at least one paired sample:", n_distinct(chem_q$site_code),
    "of", nrow(sigq_sites), "\n")

sites_with_no_pairs <- setdiff(sigq_sites$site_code, unique(chem_q$site_code))
if (length(sites_with_no_pairs) > 0) {
    cat("Sites with zero paired DOC-Q samples (won't appear in the figure --\n")
    cat("either the Q trend window and DOC record don't overlap in time,\n")
    cat("or DOC/discharge were never measured on the same days):\n")
    print(sites_with_no_pairs)
}

# Split each site's paired record (not its DOC or Q trend window
# separately -- has to be paired to plot DOC vs. Q at all) into its
# first and last quarter, by year count.
site_year_range <- chem_q %>%
    group_by(site_code) %>%
    summarize(wy_min = min(water_year), wy_max = max(water_year),
              n_years = n_distinct(water_year), .groups = "drop")

cat("\nYears of paired record per site:\n")
print(site_year_range, n = Inf)
cat("\nSites with fewer than 8 years (quarter-split gets thin -- 1-2 years\n")
cat("per quarter -- treat those panels as illustrative, not evidence):\n")
print(site_year_range %>% filter(n_years < 8))

chem_q_period <- chem_q %>%
    left_join(site_year_range, by = "site_code") %>%
    group_by(site_code) %>%
    mutate(
        quartile_cut = ceiling(n_distinct(water_year) / 4),
        year_rank    = dense_rank(water_year) - 1
    ) %>%
    ungroup() %>%
    mutate(
        period = case_when(
            year_rank <  quartile_cut             ~ "First quarter of record",
            year_rank >= (n_years - quartile_cut)  ~ "Last quarter of record",
            TRUE                                   ~ NA_character_
        )
    ) %>%
    filter(!is.na(period)) %>%
    mutate(period = factor(period, levels = c("First quarter of record",
                                               "Last quarter of record")))

cat("\nSample-days retained after keeping only first/last quarter years:",
    nrow(chem_q_period), "of", nrow(chem_q), "\n")

# Per-site, per-period C-Q slope, fit in log-log space (the standard
# hydrologic form C = a*Q^b, where the fitted slope is the exponent b
# directly: b > 0 is flushing, b < 0 is dilution, b near 0 is
# chemostatic).
fit_slope <- function(d) {
    d <- d %>% filter(doc_conc > 0, val_q > 0)
    if (nrow(d) < 5 || length(unique(d$val_q)) < 2)
        return(c(cq_exponent_b = NA_real_, intercept_log = NA_real_))
    m <- tryCatch(lm(log10(doc_conc) ~ log10(val_q), data = d), error = function(e) NULL)
    if (is.null(m)) return(c(cq_exponent_b = NA_real_, intercept_log = NA_real_))
    co <- coef(m)
    c(cq_exponent_b = unname(co[["log10(val_q)"]]), intercept_log = unname(co[["(Intercept)"]]))
}

audit_s1 <- chem_q_period %>%
    group_by(site_code, period) %>%
    summarize(n_obs = n(), mean_q = mean(val_q, na.rm = TRUE),
              mean_doc = mean(doc_conc, na.rm = TRUE), .groups = "drop")

slopes_s1 <- chem_q_period %>%
    group_by(site_code, period) %>%
    group_modify(~ as_tibble(t(fit_slope(.x)))) %>%
    ungroup()

audit_s1_full <- audit_s1 %>%
    left_join(slopes_s1, by = c("site_code", "period")) %>%
    left_join(sigq_sites, by = "site_code") %>%
    arrange(site_code, period)

cat("\nPer-site, per-period summary (n, mean Q, mean DOC, log-log exponent b):\n")
print(audit_s1_full, n = Inf)

write_csv(audit_s1_full, file.path(DIR_TABLES, "docQ_cq_shift_audit.csv"))
cat("Saved audit table:", file.path(DIR_TABLES, "docQ_cq_shift_audit.csv"), "\n")

# Flag sites where the exponent's sign flips between quarters -- the
# clearest, easiest-to-defend version of "the C-Q relationship changed"
# (flushing -> dilution or vice versa).
slope_wide <- slopes_s1 %>%
    select(site_code, period, cq_exponent_b) %>%
    tidyr::pivot_wider(names_from = period, values_from = cq_exponent_b)
names(slope_wide) <- make.names(names(slope_wide))

if (all(c("First.quarter.of.record", "Last.quarter.of.record") %in% names(slope_wide))) {
    slope_wide <- slope_wide %>%
        mutate(sign_flip = sign(First.quarter.of.record) != sign(Last.quarter.of.record) &
                   !is.na(First.quarter.of.record) & !is.na(Last.quarter.of.record))
    cat("\nSites where the C-Q exponent's sign flipped between quarters\n")
    cat("(the strongest single signal this check can flag; NA rows mean too\n")
    cat("few points to fit a slope in at least one quarter, not necessarily\n")
    cat("'no change'):\n")
    print(slope_wide %>% filter(sign_flip), n = Inf)
}

# Only 8 of the 22 sig-Q sites actually have paired data (see the audit
# above), so the grid below is 2x4, and facet strips show
# "site_code (domain)" rather than the bare code.
site_domains_cq <- ms_load_sites() %>%
    select(site_code, domain) %>%
    mutate(site_code = as.character(site_code))

chem_q_period <- chem_q_period %>%
    left_join(site_domains_cq, by = "site_code") %>%
    left_join(sigq_sites %>% select(site_code, q_trend_class), by = "site_code") %>%
    mutate(
        facet_label = paste0(site_code, " (", domain, ")"),
        facet_label = fct_reorder(facet_label, paste(domain, site_code))
    )

theme_pub <- function(base_size = 10) {
    theme_classic(base_size = base_size) +
        theme(
            panel.border     = element_rect(color = "grey35", fill = NA, linewidth = 0.5),
            panel.grid.major = element_line(color = "grey94", linewidth = 0.25),
            panel.spacing    = unit(1.1, "lines"),
            axis.line        = element_blank(),
            axis.ticks       = element_line(color = "grey35", linewidth = 0.3),
            axis.text        = element_text(size = 8, color = "grey20"),
            strip.background = element_rect(fill = "grey93", color = "grey35"),
            strip.text       = element_text(size = 9, face = "bold", color = "grey15"),
            plot.title       = element_text(size = 13, face = "bold"),
            plot.subtitle    = element_text(size = 10, color = "grey30"),
            legend.position  = "bottom",
            legend.text      = element_text(size = 9)
        )
}

period_colors <- c("First quarter of record" = "#E08214", "Last quarter of record" = "#2166AC")
# Strip color = site's overall Q trend direction (green = increasing,
# red = decreasing), separate from the point/line color above.
q_strip_colors <- c("sig_positive" = "darkolivegreen4", "sig_negative" = "firebrick")

site_order_s1 <- chem_q_period %>%
    distinct(site_code, facet_label, q_trend_class) %>%
    arrange(facet_label)

cat("\nStrip colors assigned (green = Q increasing, red = Q decreasing):\n")
print(site_order_s1)

# A single facet_wrap() can't color individual strips differently in
# base ggplot2, so each site is its own single-panel plot (still using
# facet_wrap so the strip renders the same way) and the 8 are assembled
# with patchwork.
build_site_panel <- function(sc, lbl, qclass) {
    d <- chem_q_period %>% filter(site_code == sc)
    strip_fill <- q_strip_colors[[qclass]]

    ggplot(d, aes(x = val_q, y = doc_conc, color = period)) +
        geom_point(alpha = 0.5, size = 1.3, stroke = 0) +
        geom_smooth(method = "lm", se = FALSE, linewidth = 1.0) +
        facet_wrap(~ facet_label) +
        scale_color_manual(values = period_colors, name = NULL, drop = FALSE) +
        scale_x_log10(labels = scales::label_number(accuracy = 0.1)) +
        scale_y_log10(labels = scales::label_number(accuracy = 0.1)) +
        labs(x = "Discharge (mm/day, log scale)",
             y = expression("DOC (mg L"^{-1}*", log scale)")) +
        theme_pub() +
        theme(
            strip.background = element_rect(fill = strip_fill, color = "grey20"),
            strip.text        = element_text(color = "white", face = "bold"),
            legend.position    = "none"
        )
}

site_panels_s1 <- purrr::pmap(
    list(site_order_s1$site_code, site_order_s1$facet_label, site_order_s1$q_trend_class),
    build_site_panel
)

# Shared legend covers both color codes in this figure (line color =
# quarter of record, strip color = Q trend direction). Built as its own
# small ggplot rather than via cowplot::get_legend(), which silently
# returns a blank grob on newer ggplot2 versions.
legend_df_s1 <- tibble(
    x = 1:4, y = 1,
    label = c("First quarter of record", "Last quarter of record",
              "Site's Q trend: increasing", "Site's Q trend: decreasing"),
    col = c(period_colors[["First quarter of record"]],
            period_colors[["Last quarter of record"]],
            q_strip_colors[["sig_positive"]],
            q_strip_colors[["sig_negative"]])
)

p_legend_s1 <- ggplot(legend_df_s1, aes(x = x, y = y)) +
    geom_point(aes(color = I(col)), size = 4.5, shape = 16) +
    geom_text(aes(label = label, y = y - 0.4), size = 3.1,
              hjust = 0.5, vjust = 1, color = "grey20") +
    scale_x_continuous(limits = c(0.3, 4.7)) +
    scale_y_continuous(limits = c(0.2, 1.4)) +
    theme_void() +
    theme(plot.margin = margin(6, 0, 4, 0))

grid_panels_s1 <- patchwork::wrap_plots(site_panels_s1, ncol = 4)

p_s1 <- (grid_panels_s1 / p_legend_s1) +
    patchwork::plot_layout(heights = c(10, 0.7)) +
    patchwork::plot_annotation(
        title    = "DOC concentration-discharge relationship, first vs. last quarter of record",
        subtitle = paste0(
            "Sites with a significant mean-discharge trend and paired DOC-Q data (8 of 22). ",
            "Strip color = direction of the site's overall Q trend."
        ),
        theme = theme(plot.title = element_text(size = 13, face = "bold"),
                      plot.subtitle = element_text(size = 10, color = "grey30"))
    )

out_s1 <- file.path(OUT_DIR, "docQ_cq_shift_22sites.png")
ggsave(out_s1, p_s1, width = 13, height = 8, dpi = 300, bg = "white")
cat("\nSaved:", out_s1, "\n")
cat("Read the audit table and sign-flip list above before trusting the figure --\n")
cat("a site with < 8 years of paired record, or < 5 obs in a quarter, will show\n")
cat("a fitted line that isn't actually trustworthy. Everything here is a\n")
cat("first-look diagnostic, not a formal test.\n")

# ############################################################
# B) FIG. S2 -- DOC trend slope vs. median stream pH
# ############################################################
# The pH-alone view: is DOC trend direction predictable from pH level
# by itself? Fig. 6's argument is that it isn't -- ionic strength
# matters too -- and this figure is the direct pH-only comparison that
# motivates needing something more than pH.
#
# Computes its own DOC trend per site here (compute_doc_trend below)
# rather than reading data_working/trends/DOC_trends.rds from
# 02_compute_trends_and_master_table.R. Same eligibility thresholds
# (10 years, 40% missing), but a simple whole-record missingness check
# instead of the main engine's reduce_to_best_range search -- so a
# site's classification here can in principle differ slightly from the
# canonical DOC_trends.rds. Left as-is rather than switched over,
# since this is the version that was actually checked against the
# published figure.

cat("\n############################################################\n")
cat("FIG. S2 -- DOC trend slope vs. median pH\n")
cat("############################################################\n")

doc_dat <- readRDS(here("data_working", "DOC_VWM_annual.rds"))
pH_dat  <- readRDS(here("data_working", "pH_VWM_annual.rds"))

# A handful of site-years have pH < 2, which is not a plausible stream
# reading -- treat as missing rather than let them distort the median.
pH_dat <- pH_dat %>%
    mutate(annual_vwm_mgL = ifelse(annual_vwm_mgL < 3, NA_real_, annual_vwm_mgL))

doc_trend_input <- doc_dat %>%
    rename(val = annual_vwm_mgL) %>%
    select(site_code, water_year, val) %>%
    filter(!is.na(val)) %>%
    arrange(site_code, water_year)

compute_doc_trend <- function(df_site, min_years = 10, max_missing_frac = 0.4) {
    yrs <- sort(unique(df_site$water_year))

    if (length(yrs) < min_years) {
        return(tibble(start = NA_integer_, end = NA_integer_, n = length(yrs),
                      trend = NA_real_, trend_lower = NA_real_, trend_upper = NA_real_))
    }

    full_yrs     <- seq(min(yrs), max(yrs))
    missing_frac <- 1 - length(yrs) / length(full_yrs)

    if (missing_frac > max_missing_frac) {
        return(tibble(start = min(yrs), end = max(yrs), n = length(yrs),
                      trend = NA_real_, trend_lower = NA_real_, trend_upper = NA_real_))
    }

    fit_dat <- df_site %>% arrange(water_year) %>% distinct(water_year, .keep_all = TRUE)
    fit <- zyp.sen(val ~ water_year, fit_dat)
    ci  <- confint.zyp(fit)

    tibble(start = min(yrs), end = max(yrs), n = length(yrs),
           trend = unname(fit$coefficients[2]), trend_lower = ci[2, 1], trend_upper = ci[2, 2])
}

doc_trends_s2 <- doc_trend_input %>%
    group_by(site_code) %>%
    group_modify(~ compute_doc_trend(.x)) %>%
    ungroup()

doc_trends_flags <- doc_trends_s2 %>%
    mutate(
        doc_flag = case_when(
            is.na(trend) ~ "insufficient",
            sign(trend_upper) != sign(trend_lower) ~ "non-sig",
            trend > 0 ~ "sig_inc",
            trend < 0 ~ "sig_dec",
            TRUE ~ "non-sig"
        )
    )

# pH context computed over the site's *observed DOC years* specifically,
# not its full pH record -- the two don't necessarily overlap.
doc_years <- doc_dat %>%
    transmute(site_code, water_year, doc = annual_vwm_mgL) %>%
    filter(!is.na(doc)) %>%
    distinct(site_code, water_year)

pH_on_DOCyears <- pH_dat %>%
    transmute(site_code, water_year, ph = annual_vwm_mgL) %>%
    inner_join(doc_years, by = c("site_code", "water_year"))

pH_site_summ <- pH_on_DOCyears %>%
    group_by(site_code) %>%
    summarise(pH_n = sum(!is.na(ph)), pH_med = median(ph, na.rm = TRUE),
              pH_q25 = quantile(ph, 0.25, na.rm = TRUE),
              pH_q75 = quantile(ph, 0.75, na.rm = TRUE), .groups = "drop") %>%
    left_join(doc_trends_flags %>% select(site_code, doc_flag, trend), by = "site_code")

plot_dat_s2 <- pH_site_summ %>%
    filter(pH_n > 0) %>%
    mutate(doc_flag = factor(doc_flag, levels = c("sig_inc", "sig_dec", "non-sig", "insufficient")))

x_min <- 3.7
x_max <- max(plot_dat_s2$pH_q75, na.rm = TRUE)

# Panel A: sites with a defined DOC slope (sig or non-sig).
panelA <- plot_dat_s2 %>%
    filter(doc_flag %in% c("sig_inc", "sig_dec", "non-sig")) %>%
    mutate(
        doc_legend = case_when(
            doc_flag == "sig_inc" ~ "DOC increasing (sig)",
            doc_flag == "sig_dec" ~ "DOC decreasing (sig)",
            doc_flag == "non-sig" ~ "DOC non-sig",
            TRUE ~ NA_character_
        ),
        doc_legend = factor(doc_legend, levels = c("DOC increasing (sig)",
                                                     "DOC decreasing (sig)",
                                                     "DOC non-sig"))
    )

# Panel B: sites with insufficient DOC data -- pH context only, no slope.
panelB <- plot_dat_s2 %>%
    filter(doc_flag == "insufficient") %>%
    arrange(pH_med) %>%
    mutate(site_rank = row_number())

pA <- ggplot(panelA, aes(x = pH_med, y = trend)) +
    # shaded transition zone drawn first so it sits behind the points
    annotate("rect", xmin = 4, xmax = 6, ymin = -Inf, ymax = Inf, alpha = 0.25) +
    geom_hline(yintercept = 0, colour = "grey40") +
    geom_point(data = subset(panelA, doc_flag == "non-sig"),
               aes(colour = "DOC non-sig"), shape = 16, size = 2, alpha = 0.65) +
    geom_segment(data = subset(panelA, doc_flag == "non-sig"),
                 aes(x = pH_q25, xend = pH_q75, y = trend, yend = trend),
                 colour = "grey75", linewidth = 0.45, alpha = 0.75) +
    geom_point(data = subset(panelA, doc_flag %in% c("sig_inc", "sig_dec")),
               aes(colour = doc_legend), shape = 16, size = 3.2) +
    geom_segment(data = subset(panelA, doc_flag %in% c("sig_inc", "sig_dec")),
                 aes(x = pH_q25, xend = pH_q75, y = trend, yend = trend, colour = doc_legend),
                 linewidth = 1.1) +
    scale_colour_manual(
        name   = "DOC trend direction",
        labels = c("DOC increasing (sig)" = "Increasing DOC",
                   "DOC decreasing (sig)" = "Decreasing DOC",
                   "DOC non-sig"          = "No significant DOC trend"),
        values = c("DOC increasing (sig)" = "firebrick",
                   "DOC decreasing (sig)" = "blue3",
                   "DOC non-sig"          = "grey60")
    ) +
    coord_cartesian(xlim = c(x_min, x_max)) +
    labs(
        title = "DOC trend slope vs pH",
        subtitle = "Shaded band = hypothesized carboxyl transition zone (pH 4–6)",
        x = "pH (median with IQR) over observed DOC years",
        y = expression("DOC Sen slope (mg L"^{-1}*" per year)")
    ) +
    theme_classic()

pB <- ggplot(panelB, aes(y = site_rank)) +
    annotate("rect", xmin = 4, xmax = 6, ymin = -Inf, ymax = Inf, alpha = 0.25) +
    geom_segment(aes(x = pH_q25, xend = pH_q75, yend = site_rank), linewidth = 0.7, colour = "grey70") +
    geom_point(aes(x = pH_med), size = 1.6, colour = "grey50") +
    scale_y_continuous(NULL, breaks = NULL) +
    labs(x = "pH (median with IQR) over observed DOC years",
         title = "Sites with insufficient DOC data for trend analysis") +
    theme_classic() +
    theme(axis.line = element_line(colour = "black"), axis.ticks = element_line(colour = "black")) +
    coord_cartesian(xlim = c(x_min, x_max))

p_s2 <- pA / pB + plot_layout(heights = c(3, 1))

out_s2 <- here("figures", "analysis_figs", "DOCtrend_vs_pH_twopanel.png")
dir.create(dirname(out_s2), recursive = TRUE, showWarnings = FALSE)
ggsave(out_s2, p_s2, width = 7.5, height = 7, dpi = 300)
cat("Saved:", out_s2, "\n")

cat("\n--- AUDIT: Fig. S2 ---\n")
print(plot_dat_s2 %>% count(doc_flag))
print(panelA %>% count(doc_flag))
cat("Panel B (insufficient-DOC) sites:", nrow(panelB), "\n")

sig_doc_sites <- doc_trends_flags %>%
    filter(doc_flag %in% c("sig_inc", "sig_dec")) %>%
    distinct(site_code, doc_flag)
sig_doc_sites_in_plot <- plot_dat_s2 %>%
    filter(doc_flag %in% c("sig_inc", "sig_dec")) %>%
    distinct(site_code, doc_flag)
missing_sig <- anti_join(sig_doc_sites, sig_doc_sites_in_plot, by = "site_code")

cat("Sig-DOC sites with no pH data on their DOC years (excluded from Panel A):",
    nrow(missing_sig), "of", nrow(sig_doc_sites), "\n")
if (nrow(missing_sig) > 0) print(missing_sig)

cat("\nSummary table, sig-DOC sites, pH context:\n")
sig_doc_table <- doc_trends_flags %>%
    filter(doc_flag %in% c("sig_inc", "sig_dec")) %>%
    select(site_code, doc_flag, trend) %>%
    rename(DOC_sen_slope = trend) %>%
    left_join(pH_site_summ %>% select(site_code, pH_med), by = "site_code") %>%
    arrange(doc_flag, desc(abs(DOC_sen_slope)))
print(sig_doc_table, n = 50)

# ############################################################
# C) FIG. S3 -- DOC export as a fraction of GPP
# ############################################################
# Motivating framing: DOC export is a small piece of terrestrial carbon
# cycling, and rising productivity doesn't necessarily mean rising DOC
# export if respiration keeps pace. This checks whether the DOC/GPP
# ratio is better explained by discharge or by GPP itself -- if Q
# explains the variance and GPP doesn't, that's evidence DOC export
# tracks hydrology more than terrestrial productivity.

cat("\n############################################################\n")
cat("FIG. S3 -- DOC flux as a fraction of GPP\n")
cat("############################################################\n")

focal_sites <- c("w8", "w9", "W-9", "NAVAJO", "ALBION", "GREEN4",
                 "WS77", "WS79", "CJ", "N01B")

col_increase <- "#D7191C"
col_decrease <- "#2C7BB6"
col_nonsig   <- "grey55"
col_siteyr   <- "grey72"
col_sitemean <- "grey20"

doc_annual_s3 <- readRDS(here("data_working", "annual", "DOC_annual.rds")) %>%
    filter(site_code %in% conus_sites) %>%
    transmute(site_code = as.character(site_code), water_year = as.integer(water_year),
              doc_vwm_mgL = as.double(value)) %>%
    filter(!is.na(doc_vwm_mgL))

siteyear_s3 <- readRDS(here("data_working", "discharge_metrics_siteyear.rds")) %>%
    filter(site_code %in% conus_sites, agg_code == "annual", !is.na(q_mean)) %>%
    transmute(
        site_code    = as.character(site_code),
        water_year   = as.integer(water_year),
        q_mean_mmday = as.double(q_mean),
        q_total_mmyr = q_mean_mmday * 365,
        temp_mean    = as.double(temp_mean),
        gpp_gCm2yr   = as.double(gpp_CONUS_30m_median) * 1000  # kg -> g C m-2 yr-1
    )

trends_s3 <- readRDS(here("data_working", "plot_data", "trajectory_biplot_table.rds")) %>%
    filter(site_code %in% conus_sites) %>%
    distinct(site_code, .keep_all = TRUE) %>%
    mutate(
        trend_group = case_when(
            DOC_trend_reason == "ok" & DOC_trend_class == "sig_positive" ~ "Sig. increase",
            DOC_trend_reason == "ok" & DOC_trend_class == "sig_negative" ~ "Sig. decrease",
            DOC_trend_reason == "ok" & DOC_trend_class == "non_sig"      ~ "Non-significant",
            TRUE ~ NA_character_
        )
    ) %>%
    filter(!is.na(trend_group)) %>%
    select(site_code, trend_group)

# DOC flux (kg C ha-1 yr-1) = VWM DOC (mg/L) x annual Q (mm/yr) x 0.01
# (mg/L x mm/yr = mg/m2/yr; x1e-6 kg/mg x 1e4 m2/ha = 0.01 kg/ha/yr).
joined_s3 <- doc_annual_s3 %>%
    inner_join(siteyear_s3, by = c("site_code", "water_year")) %>%
    left_join(trends_s3,    by = "site_code") %>%
    mutate(
        trend_group    = replace_na(trend_group, "Non-significant"),
        doc_flux_kgCha = doc_vwm_mgL * q_total_mmyr * 0.01,
        doc_flux_gCm2  = doc_flux_kgCha * 0.1,
        doc_pct_gpp    = if_else(!is.na(gpp_gCm2yr) & gpp_gCm2yr > 0,
                                  100 * doc_flux_gCm2 / gpp_gCm2yr, NA_real_),
        is_focal       = site_code %in% focal_sites
    ) %>%
    filter(doc_flux_kgCha > 0, q_total_mmyr > 0)

cat("Joined rows:", nrow(joined_s3), "| sites:", n_distinct(joined_s3$site_code), "\n")

site_means_s3 <- joined_s3 %>%
    group_by(site_code, trend_group, is_focal) %>%
    summarize(q_total_mmyr = mean(q_total_mmyr, na.rm = TRUE),
              temp_mean = mean(temp_mean, na.rm = TRUE),
              gpp_gCm2yr = mean(gpp_gCm2yr, na.rm = TRUE),
              doc_flux_kgCha = mean(doc_flux_kgCha, na.rm = TRUE),
              doc_flux_gCm2 = mean(doc_flux_gCm2, na.rm = TRUE),
              doc_pct_gpp = mean(doc_pct_gpp, na.rm = TRUE),
              n_years = n(), .groups = "drop")

focal_data_s3 <- joined_s3 %>%
    filter(is_focal) %>%
    left_join(trends_s3 %>% rename(focal_trend = trend_group), by = "site_code") %>%
    mutate(focal_color = case_when(
        focal_trend == "Sig. increase" ~ col_increase,
        focal_trend == "Sig. decrease" ~ col_decrease,
        TRUE ~ col_nonsig
    ))

theme_explore <- function() {
    theme_classic(base_size = 11) +
        theme(axis.line = element_line(color = "grey30", linewidth = 0.4),
              axis.ticks = element_line(color = "grey30", linewidth = 0.4),
              axis.text = element_text(size = 8.5, color = "grey20"),
              axis.title = element_text(size = 9.5),
              plot.margin = margin(8, 12, 8, 8))
}

# Panel A -- annual Q vs. DOC flux, all site-years in grey, focal
# sig-trend sites colored with their own per-site trendline.
p_A_s3 <- ggplot() +
    geom_point(data = joined_s3 %>% filter(!is_focal),
               aes(x = q_total_mmyr, y = doc_flux_kgCha),
               color = col_siteyr, alpha = 0.35, size = 1.2) +
    geom_point(data = focal_data_s3,
               aes(x = q_total_mmyr, y = doc_flux_kgCha, color = focal_trend),
               alpha = 0.75, size = 1.8) +
    geom_smooth(data = focal_data_s3,
                aes(x = q_total_mmyr, y = doc_flux_kgCha, color = focal_trend, group = site_code),
                method = "lm", se = FALSE, linewidth = 0.7, alpha = 0.85) +
    scale_color_manual(
        values = c("Sig. increase" = col_increase, "Sig. decrease" = col_decrease,
                   "Non-significant" = col_nonsig),
        name = "DOC trend"
    ) +
    scale_x_continuous(labels = scales::comma, expand = expansion(mult = c(0.02, 0.04))) +
    scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0.02, 0.04))) +
    labs(x = "Annual Q (mm yr⁻¹)", y = "DOC flux (kg C ha⁻¹ yr⁻¹)") +
    guides(color = guide_legend(override.aes = list(size = 3, alpha = 1, linetype = 0))) +
    theme_explore() +
    theme(legend.position = "top", legend.title = element_text(size = 9, face = "bold"),
          legend.text = element_text(size = 8.5))

ggsave(file.path(OUT_DIR, "doc_flux_A_Q.png"), p_A_s3, width = 6, height = 5, dpi = 300, bg = "white")
cat("Saved: doc_flux_A_Q.png\n")

# Panel B1 -- distribution of DOC/GPP % across all site-years.
gpp_data <- joined_s3 %>% filter(!is.na(doc_pct_gpp), doc_pct_gpp > 0)
med_pct  <- median(gpp_data$doc_pct_gpp, na.rm = TRUE)
mean_pct <- mean(gpp_data$doc_pct_gpp,   na.rm = TRUE)

p_B1 <- ggplot(gpp_data, aes(x = doc_pct_gpp)) +
    geom_histogram(binwidth = 0.5, fill = "grey55", color = "white", linewidth = 0.2, alpha = 0.85) +
    geom_vline(xintercept = med_pct, color = col_decrease, linewidth = 0.8, linetype = "solid") +
    geom_vline(xintercept = mean_pct, color = col_increase, linewidth = 0.8, linetype = "dashed") +
    annotate("text", x = med_pct + 0.3, y = Inf, label = sprintf("median = %.1f%%", med_pct),
             hjust = 0, vjust = 1.5, size = 3.2, color = col_decrease) +
    annotate("text", x = mean_pct + 0.3, y = Inf, label = sprintf("mean = %.1f%%", mean_pct),
             hjust = 0, vjust = 3.2, size = 3.2, color = col_increase) +
    scale_x_continuous(expand = expansion(mult = c(0.01, 0.02)), labels = function(x) paste0(x, "%")) +
    labs(x = "DOC flux as % of GPP", y = "Site-years (n)") +
    theme_explore()

ggsave(file.path(OUT_DIR, "doc_flux_B1_distribution.png"), p_B1, width = 7, height = 4, dpi = 300, bg = "white")
cat("Saved: doc_flux_B1_distribution.png\n")

# Panel B2-B4 -- DOC/GPP % vs. temp/Q/GPP, two versions (site-years and
# site-level means), since the site-year cloud and the site-mean cloud
# tell somewhat different stories about where the relationship holds.
make_scatter_siteyr <- function(xvar, xlabel, log_x = FALSE) {
    sy_data <- gpp_data %>% filter(!is.na(.data[[xvar]]), .data[[xvar]] > 0)
    p <- ggplot() +
        geom_point(data = sy_data, aes(x = .data[[xvar]], y = doc_pct_gpp),
                   color = col_siteyr, alpha = 0.45, size = 1.4) +
        geom_smooth(data = sy_data, aes(x = .data[[xvar]], y = doc_pct_gpp),
                    method = "loess", se = TRUE, color = col_decrease, fill = col_decrease,
                    linewidth = 0.7, alpha = 0.15, span = 0.9) +
        scale_y_continuous(labels = function(x) paste0(round(x, 1), "%"),
                            expand = expansion(mult = c(0.02, 0.04))) +
        labs(x = xlabel, y = "DOC flux as % of GPP") +
        theme_explore()
    if (log_x) p + scale_x_log10(labels = scales::comma, expand = expansion(mult = c(0.02, 0.04)))
    else p + scale_x_continuous(labels = scales::comma, expand = expansion(mult = c(0.02, 0.04)))
}

make_scatter_sitemean <- function(xvar, xlabel, log_x = FALSE) {
    sm_data <- site_means_s3 %>%
        filter(!is.na(.data[[xvar]]), !is.na(doc_pct_gpp), .data[[xvar]] > 0, doc_pct_gpp > 0)
    p <- ggplot() +
        geom_point(data = sm_data, aes(x = .data[[xvar]], y = doc_pct_gpp),
                   color = col_sitemean, alpha = 0.80, size = 2.5) +
        geom_smooth(data = sm_data, aes(x = .data[[xvar]], y = doc_pct_gpp),
                    method = "loess", se = TRUE, color = col_decrease, fill = col_decrease,
                    linewidth = 0.7, alpha = 0.15, span = 0.9) +
        scale_y_continuous(labels = function(x) paste0(round(x, 1), "%"),
                            expand = expansion(mult = c(0.02, 0.04))) +
        labs(x = xlabel, y = "DOC flux as % of GPP") +
        theme_explore()
    if (log_x) p + scale_x_log10(labels = scales::comma, expand = expansion(mult = c(0.02, 0.04)))
    else p + scale_x_continuous(labels = scales::comma, expand = expansion(mult = c(0.02, 0.04)))
}

p_siteyr <- (make_scatter_siteyr("temp_mean", "Mean annual temp. (°C)") |
             make_scatter_siteyr("q_total_mmyr", "Annual Q (mm yr⁻¹)", log_x = TRUE) |
             make_scatter_siteyr("gpp_gCm2yr", "GPP (g C m⁻² yr⁻¹)")) +
    plot_annotation(title = "DOC flux as % of GPP — site-years",
                     theme = theme(plot.title = element_text(size = 11, face = "bold",
                                                              hjust = 0, color = "grey15")))

ggsave(file.path(OUT_DIR, "doc_flux_B2_siteyears.png"), p_siteyr, width = 12, height = 4.5, dpi = 300, bg = "white")
cat("Saved: doc_flux_B2_siteyears.png\n")

p_sitemean <- (make_scatter_sitemean("temp_mean", "Mean annual temp. (°C)") |
               make_scatter_sitemean("q_total_mmyr", "Annual Q (mm yr⁻¹)", log_x = TRUE) |
               make_scatter_sitemean("gpp_gCm2yr", "GPP (g C m⁻² yr⁻¹)")) +
    plot_annotation(title = "DOC flux as % of GPP — site-level means",
                     theme = theme(plot.title = element_text(size = 11, face = "bold",
                                                              hjust = 0, color = "grey15")))

ggsave(file.path(OUT_DIR, "doc_flux_B3_sitemeans.png"), p_sitemean, width = 12, height = 4.5, dpi = 300, bg = "white")
cat("Saved: doc_flux_B3_sitemeans.png\n")

# Panel C -- the actual decoupling test: does GPP or Q better explain
# DOC/GPP %, at the site-mean level? Compares R2 of each as a single
# predictor.
sm_reg <- site_means_s3 %>%
    filter(!is.na(doc_pct_gpp), doc_pct_gpp > 0, !is.na(gpp_gCm2yr), gpp_gCm2yr > 0,
           !is.na(q_total_mmyr), q_total_mmyr > 0)

fit_gpp <- lm(doc_pct_gpp ~ gpp_gCm2yr,   data = sm_reg)
fit_q   <- lm(doc_pct_gpp ~ q_total_mmyr, data = sm_reg)
r2_gpp  <- summary(fit_gpp)$r.squared
r2_q    <- summary(fit_q)$r.squared
p_gpp   <- summary(fit_gpp)$coefficients["gpp_gCm2yr",   "Pr(>|t|)"]
p_q     <- summary(fit_q)$coefficients["q_total_mmyr", "Pr(>|t|)"]

cat("\n--- AUDIT: GPP decoupling regressions (site-level means) ---\n")
cat(sprintf("  DOC/GPP %% ~ GPP : R2 = %.3f, p = %.4f\n", r2_gpp, p_gpp))
cat(sprintf("  DOC/GPP %% ~ Q   : R2 = %.3f, p = %.4f\n", r2_q,   p_q))

label_outliers <- function(df) {
    pct90 <- quantile(df$doc_pct_gpp, 0.90, na.rm = TRUE)
    df %>% mutate(label = if_else(doc_pct_gpp >= pct90, site_code, NA_character_))
}
sm_gpp <- label_outliers(sm_reg)
sm_q   <- label_outliers(sm_reg)

theme_decoupling <- function() {
    theme_classic(base_size = 11) +
        theme(axis.line = element_line(color = "grey30", linewidth = 0.4),
              axis.ticks = element_line(color = "grey30", linewidth = 0.4),
              axis.text = element_text(size = 8.5, color = "grey20"),
              axis.title = element_text(size = 9.5),
              plot.title = element_text(size = 10, face = "bold", color = "grey15", hjust = 0),
              plot.margin = margin(8, 12, 8, 8))
}

p_C_gpp <- ggplot(sm_gpp, aes(x = gpp_gCm2yr, y = doc_pct_gpp)) +
    geom_point(color = col_sitemean, alpha = 0.80, size = 2.2) +
    geom_smooth(method = "lm", se = TRUE, color = col_decrease, fill = col_decrease,
                linewidth = 0.7, alpha = 0.15) +
    ggrepel::geom_text_repel(aes(label = label), size = 2.8, color = "grey30",
                              max.overlaps = 10, seed = 42) +
    annotate("text", x = Inf, y = Inf, label = sprintf("R² = %.3f\np = %.3f", r2_gpp, p_gpp),
             hjust = 1.1, vjust = 1.5, size = 3.2, color = "grey20") +
    scale_x_continuous(labels = scales::comma, expand = expansion(mult = c(0.02, 0.04))) +
    scale_y_continuous(labels = function(x) paste0(round(x * 100, 2), "%"),
                        expand = expansion(mult = c(0.02, 0.04))) +
    labs(title = "DOC export vs. terrestrial productivity",
         x = "Mean annual GPP (g C m⁻² yr⁻¹)", y = "DOC flux as % of GPP") +
    theme_decoupling()

p_C_q <- ggplot(sm_q, aes(x = q_total_mmyr, y = doc_pct_gpp)) +
    geom_point(color = col_sitemean, alpha = 0.80, size = 2.2) +
    geom_smooth(method = "lm", se = TRUE, color = col_decrease, fill = col_decrease,
                linewidth = 0.7, alpha = 0.15) +
    ggrepel::geom_text_repel(aes(label = label), size = 2.8, color = "grey30",
                              max.overlaps = 10, seed = 42) +
    annotate("text", x = Inf, y = Inf, label = sprintf("R² = %.3f\np = %.3f", r2_q, p_q),
             hjust = 1.1, vjust = 1.5, size = 3.2, color = "grey20") +
    scale_x_continuous(labels = scales::comma, expand = expansion(mult = c(0.02, 0.04))) +
    scale_y_continuous(labels = function(x) paste0(round(x * 100, 2), "%"),
                        expand = expansion(mult = c(0.02, 0.04))) +
    labs(title = "DOC export vs. annual runoff",
         x = "Mean annual Q (mm yr⁻¹)", y = "DOC flux as % of GPP") +
    theme_decoupling()

p_C <- p_C_gpp | p_C_q
ggsave(file.path(OUT_DIR, "doc_flux_C_decoupling.png"), p_C, width = 11, height = 5, dpi = 300, bg = "white")
cat("Saved: doc_flux_C_decoupling.png\n")

cat("\n--- AUDIT: Fig. S3 ---\n")
cat("Panel A -- all site-years:", nrow(joined_s3), "| focal site-years:", nrow(focal_data_s3),
    "| focal sites:", n_distinct(focal_data_s3$site_code), "\n")
cat("Panel B -- site-years with GPP:", nrow(gpp_data), "| sites:", n_distinct(gpp_data$site_code), "\n")
cat(sprintf("  median DOC/GPP: %.2f%% | mean: %.2f%% | IQR: %.2f%%-%.2f%%\n",
            med_pct, mean_pct,
            quantile(gpp_data$doc_pct_gpp, 0.25, na.rm = TRUE),
            quantile(gpp_data$doc_pct_gpp, 0.75, na.rm = TRUE)))

# ############################################################
# D) FIG. S4 -- percentile rank across seven watershed attributes
# ############################################################
# Every significant-trend site's percentile rank (0-100) across seven
# static and climate/deposition attributes, so a reader can see at a
# glance whether the significant-trend sites cluster at the extremes of
# any one attribute or are scattered across the full range.

cat("\n############################################################\n")
cat("FIG. S4 -- percentile rank across watershed attributes\n")
cat("############################################################\n")

WINDOW_START <- 2000
WINDOW_END   <- 2020

group_colors <- c("Sig. increase" = "#D7191C", "Sig. decrease" = "#2C7BB6", "Non-significant" = "grey60")

SITE_GROUP_SHAPES <- c(
    "Non-significant" = 16, "HBEF" = 17, "Sleepers R." = 15, "Niwot" = 18,
    "Santee" = 8, "Bonanza Cr." = 3, "Konza Prairie" = 7
)

SITE_GROUP_MAP <- c(
    "w8" = "HBEF", "w9" = "HBEF", "W-9" = "Sleepers R.",
    "NAVAJO" = "Niwot", "ALBION" = "Niwot", "GREEN4" = "Niwot",
    "WS77" = "Santee", "WS79" = "Santee", "CJ" = "Bonanza Cr.", "N01B" = "Konza Prairie"
)

SHAPE_LEGEND_BREAKS <- c("HBEF", "Sleepers R.", "Niwot", "Santee", "Bonanza Cr.", "Konza Prairie")

VAR_ORDER <- c("temp_mean_2000_2020", "precip_mean_2000_2020", "q_median_2000_2020",
               "so4_dep_mean_2000_2020", "forest_perc", "elev_mean", "geo_MgO_mean")

VAR_LABELS <- c(
    temp_mean_2000_2020    = "Mean air temp. (°C)",
    precip_mean_2000_2020  = "Mean precip. (mm day⁻¹)",
    q_median_2000_2020     = "Median annual Q (mm day⁻¹)",
    so4_dep_mean_2000_2020 = "Mean atm. SO₄ dep. (kg ha⁻¹ yr⁻¹)",
    forest_perc            = "Forest cover (%)",
    elev_mean               = "Elevation (m)",
    geo_MgO_mean            = "Soil MgO (%)"
)

# Percentile rank, 0-100, ties get the average rank.
pct_rank <- function(x) {
    r <- rank(x, ties.method = "average", na.last = "keep")
    100 * (r - 1) / (sum(!is.na(x)) - 1)
}

trends_raw_s4 <- readRDS(here("data_working", "plot_data", "trajectory_biplot_table.rds")) %>%
    filter(site_code %in% conus_sites) %>%
    distinct(site_code, .keep_all = TRUE)

assert_has_cols(trends_raw_s4, c("site_code", "DOC_trend_class", "DOC_trend_reason"),
                "trajectory_biplot_table")

trends_s4 <- trends_raw_s4 %>%
    mutate(
        trend_group = case_when(
            DOC_trend_reason == "ok" & DOC_trend_class == "sig_positive" ~ "Sig. increase",
            DOC_trend_reason == "ok" & DOC_trend_class == "sig_negative" ~ "Sig. decrease",
            DOC_trend_reason == "ok" & DOC_trend_class == "non_sig"      ~ "Non-significant",
            TRUE ~ NA_character_
        )
    ) %>%
    filter(!is.na(trend_group)) %>%
    select(site_code, trend_group)

cat("Site counts by DOC trend group:\n")
print(trends_s4 %>% count(trend_group))

attrs_s4 <- readRDS(here("data_working", "site_attributes_full.rds")) %>%
    filter(site_code %in% conus_sites) %>%
    select(site_code, forest_perc, elev_mean, geo_MgO_mean)

siteyear_s4 <- readRDS(here("data_working", "discharge_metrics_siteyear.rds")) %>%
    filter(site_code %in% conus_sites, agg_code == "annual",
           water_year >= WINDOW_START, water_year <= WINDOW_END)

clim_q_means <- siteyear_s4 %>%
    group_by(site_code) %>%
    summarize(temp_mean_2000_2020 = mean(temp_mean, na.rm = TRUE),
              precip_mean_2000_2020 = mean(precip_mean, na.rm = TRUE),
              q_median_2000_2020 = median(q_mean, na.rm = TRUE),
              n_clim_years = sum(!is.na(temp_mean)), n_q_years = sum(!is.na(q_mean)),
              .groups = "drop")

so4_dep_s4 <- readRDS(here("data_working", "annual", "atm_dep_SO4_flux_mean_annual.rds")) %>%
    filter(site_code %in% conus_sites, water_year >= WINDOW_START, water_year <= WINDOW_END)

so4_dep_means <- so4_dep_s4 %>%
    group_by(site_code) %>%
    summarize(so4_dep_mean_2000_2020 = mean(value, na.rm = TRUE),
              n_so4_years = sum(!is.na(value)), .groups = "drop")

joined_s4 <- trends_s4 %>%
    left_join(attrs_s4,        by = "site_code") %>%
    left_join(clim_q_means,    by = "site_code") %>%
    left_join(so4_dep_means,   by = "site_code") %>%
    mutate(
        site_group = if_else(site_code %in% names(SITE_GROUP_MAP),
                              SITE_GROUP_MAP[site_code], "Non-significant"),
        site_group = factor(site_group, levels = names(SITE_GROUP_SHAPES))
    ) %>%
    select(site_code, trend_group, site_group, all_of(VAR_ORDER))

cat("\nSite group assignments for sig-trend sites:\n")
joined_s4 %>% filter(trend_group != "Non-significant") %>%
    select(site_code, trend_group, site_group) %>% print()

ranked <- joined_s4 %>%
    mutate(across(all_of(VAR_ORDER), pct_rank, .names = "rank_{.col}"))

plot_long <- ranked %>%
    select(site_code, trend_group, site_group, starts_with("rank_")) %>%
    pivot_longer(cols = starts_with("rank_"), names_to = "variable", values_to = "pct_rank") %>%
    mutate(
        variable  = str_remove(variable, "^rank_"),
        variable  = factor(variable, levels = rev(VAR_ORDER)),
        var_label = factor(VAR_LABELS[as.character(variable)], levels = rev(VAR_LABELS[VAR_ORDER])),
        trend_group = factor(trend_group, levels = c("Non-significant", "Sig. decrease", "Sig. increase"))
    ) %>%
    filter(!is.na(pct_rank)) %>%
    # non-sig rows first in the data frame -> drawn beneath colored points
    arrange(trend_group)

cat("\nPlot rows by trend group:\n")
print(plot_long %>% count(trend_group))

n_vars    <- length(VAR_ORDER)
odd_rows  <- seq(1, n_vars, by = 2)
row_bands <- tibble(ymin = odd_rows - 0.5, ymax = odd_rows + 0.5)

size_map  <- c("Non-significant" = 1.8, "Sig. decrease" = 3.2, "Sig. increase" = 3.2)
alpha_map <- c("Non-significant" = 0.50, "Sig. decrease" = 0.90, "Sig. increase" = 0.90)

# Two aesthetics, two legends: color = trend_group, shape = site_group.
# Size/alpha are also keyed to trend_group but with guide = "none" so
# they don't add a third legend.
p_s4 <- ggplot(plot_long, aes(x = pct_rank, y = var_label, color = trend_group,
                               shape = site_group, size = trend_group, alpha = trend_group)) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = row_bands$ymin, ymax = row_bands$ymax,
             fill = "grey50", alpha = 0.06) +
    geom_vline(xintercept = 50, color = "grey40", linewidth = 0.65, linetype = "solid") +
    geom_point() +
    scale_color_manual(values = group_colors,
                        breaks = c("Sig. increase", "Sig. decrease", "Non-significant"),
                        labels = c("Sig. DOC increase", "Sig. DOC decrease", "Non-significant"),
                        name = "DOC trend") +
    scale_shape_manual(values = SITE_GROUP_SHAPES, breaks = SHAPE_LEGEND_BREAKS, name = "Site group") +
    scale_size_manual(values = size_map, guide = "none") +
    scale_alpha_manual(values = alpha_map, guide = "none") +
    scale_x_continuous(limits = c(0, 100), breaks = c(0, 50, 100), labels = c("0", "50", "100"),
                        expand = expansion(mult = c(0.02, 0.06))) +
    labs(x = "Percentile rank", y = NULL) +
    guides(
        color = guide_legend(order = 1, nrow = 1, override.aes = list(size = 3.5, alpha = 1, shape = 16)),
        shape = guide_legend(order = 2, ncol = 2, override.aes = list(
            size = 3.5, alpha = 1,
            # colored by each named group's own DOC trend direction
            color = c("#D7191C", "#D7191C", "#2C7BB6", "#2C7BB6", "#2C7BB6", "#2C7BB6")
        ))
    ) +
    theme_classic(base_size = 12) +
    theme(
        axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        axis.text.y = element_text(size = 10, color = "grey15", hjust = 1, margin = margin(r = 8)),
        axis.text.x = element_text(size = 9, color = "grey25"),
        axis.title.x = element_text(size = 10, margin = margin(t = 6)),
        panel.grid.major.x = element_line(color = "grey88", linewidth = 0.35),
        panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        legend.position = "bottom", legend.justification = "left", legend.box = "vertical",
        legend.title = element_text(size = 9, face = "bold", color = "grey20"),
        legend.text = element_text(size = 9), legend.key.size = unit(0.45, "cm"),
        legend.spacing.y = unit(0.1, "cm"), legend.box.spacing = unit(0.1, "cm"),
        plot.margin = margin(6, 6, 10, 10)
    )

out_s4 <- file.path(OUT_DIR, "figure5_parallel_coords.png")
ggsave(out_s4, p_s4, width = 9, height = 7, dpi = 300, bg = "white")
cat("Saved:", out_s4, "\n")

cat("\n--- AUDIT: Fig. S4, points per variable and trend group ---\n")
plot_long %>%
    mutate(var_name = VAR_LABELS[as.character(variable)]) %>%
    group_by(var_name, trend_group) %>%
    summarize(n = n(), .groups = "drop") %>%
    pivot_wider(names_from = trend_group, values_from = n, values_fill = 0L) %>%
    mutate(total = rowSums(across(where(is.integer)))) %>%
    arrange(desc(total)) %>%
    print(n = Inf)

cat("\nSig-trend site shape audit:\n")
plot_long %>%
    filter(trend_group != "Non-significant") %>%
    distinct(site_code, trend_group, site_group) %>%
    arrange(trend_group, site_group, site_code) %>%
    print()

message("\n===== 09_supp_figures.R complete =====\n")
