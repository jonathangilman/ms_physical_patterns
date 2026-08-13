# ============================================================
# 10_manuscript_statistics.R
#
# Every number quoted in the Results and Discussion text that isn't
# read directly off a figure or a supplementary table -- site counts,
# slope summaries, magnitude-of-change checks, the case-study domain
# breakdown, and a handful of Discussion-section mechanism checks
# (substrate availability at HBEF, the temperature control, geology
# context at Sleepers, baseline ionic strength as a stability
# predictor, the W1 wollastonite-addition confound).
#
# Two halves, same split the manuscript itself uses:
#   A) RESULTS   -- what happened (magnitudes, counts, directions)
#   B) DISCUSSION -- why (mechanism checks, confound checks)
#
# Each half ends by saving a named list (results_stats.rds /
# discussion_stats.rds) so the values can be pulled back up without
# re-running everything. Nothing here builds a figure; 03-09 do that.
# ============================================================

rm(list = ls())

suppressPackageStartupMessages({
    library(tidyverse)
    library(here)
})

source(here("src", "setup.R"))

assert_file <- function(path) {
    if (!file.exists(path)) stop("Missing required file: ", path, call. = FALSE)
    invisible(TRUE)
}

DIR_TRENDS <- here("data_working", "trends")
DIR_ANNUAL <- here("data_working", "annual")
DIR_TABLES <- here("data_working", "tables")
dir.create(DIR_TABLES, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------
# Load everything once up front. Both halves of this script pull from
# the same handful of trend/annual tables, so there's no reason to
# reload them twice the way the two source scripts each did.
# ------------------------------------------------------------------

site_data <- ms_load_sites()

DOC_trends    <- readRDS(file.path(DIR_TRENDS, "DOC_trends.rds"))
pH_trends     <- readRDS(file.path(DIR_TRENDS, "pH_trends.rds"))
spCond_trends <- readRDS(file.path(DIR_TRENDS, "spCond_trends.rds"))
dep_trends    <- readRDS(file.path(DIR_TRENDS, "atm_dep_SO4_flux_mean_trends.rds"))
q_mean_trends <- readRDS(file.path(DIR_TRENDS, "q_mean_trends.rds"))
q_rbi_trends  <- readRDS(file.path(DIR_TRENDS, "q_rbi_trends.rds"))
q_cv_trends   <- readRDS(file.path(DIR_TRENDS, "q_cv_trends.rds"))
runoff_trends <- readRDS(file.path(DIR_TRENDS, "runoff_ratio_trends.rds"))

spCond_annual <- readRDS(file.path(DIR_ANNUAL, "spCond_annual.rds"))
DOC_annual    <- readRDS(file.path(DIR_ANNUAL, "DOC_annual.rds"))
dep_annual    <- readRDS(file.path(DIR_ANNUAL, "atm_dep_SO4_flux_mean_annual.rds"))

# Site-level master table, every analyte's trend pre-joined
master <- readRDS(here("data_working", "plot_data", "trajectory_biplot_table.rds"))

# Fig. 2 domain-summary object, used down in A8 to describe that
# figure's data in the text (lowest/highest domain, fold-ranges, etc.)
fig2 <- readRDS(here("data_working", "fig2_domain_summary.rds"))
list2env(fig2, envir = environment())

# ------------------------------------------------------------------
# Site groupings used throughout both halves
# ------------------------------------------------------------------

excluded_tz <- c("Antarctica/McMurdo", "Europe/Stockholm", "America/Puerto_Rico")

conus_sites <- site_data %>%
    filter(!timezone_olson %in% excluded_tz) %>%
    pull(site_code)

# Plum Island isn't excluded here. Its spCond runs very high from
# saltwater intrusion, and an earlier version of this script dropped it
# on those grounds -- but that was an informal, working-analysis call,
# not something written into the manuscript's stated site-selection
# criteria, and 07_figure6_biplot.R (the actual Fig. 6 script) and
# 11_build_supp_tables.R (Table S3) never excluded it either. Kept in
# here for consistency with both of those. If Plum Island's spCond
# trend turns out to be distorting a reported count, exclude it the
# same way in all three places at once, not just here.

# Table S1 / Abstract / opening Results paragraph deliberately include
# every MacroSheds site -- Krycklan (Sweden) and McMurdo (Antarctica)
# included. The point of that population is to test all sites
# regardless of whether browning would be expected there: Krycklan
# feeds the geographic-bias argument (it's from the Nordic
# browning-literature heartland), McMurdo is there on the same
# test-everything principle. us_sites is an unrestricted pass-through
# so the eligibility/slope-summary helpers below don't silently drop
# anyone -- if a genuinely restricted population is ever needed,
# filter at the call site instead of changing this.
us_sites <- site_data %>% pull(site_code)

hbef_sites     <- c("w1", "w2", "w3", "w4", "w5", "w6", "w7", "w8", "w9")
sleepers_sites <- c("W-9", "W-3", "W-5")
niwot_sites    <- c("ALBION", "GREEN4", "NAVAJO", "MARTINELLI", "GREEN5", "SADDLE", "como")
santee_sites   <- c("WS77", "WS78", "WS79", "WS80")
konza_sites    <- c("N01B", "N02B", "N04D", "N20B")

# ####################################################################
# A) RESULTS STATS
# ####################################################################

# --------------------------------------------------------------
# A1. Site-eligibility counts (Methods / Table S1)
# --------------------------------------------------------------

cat("\n=== A1. SITE-ELIGIBILITY COUNTS ===\n")

eligibility_counts <- function(trend_tbl, site_filter) {
    tbl <- trend_tbl %>% filter(site_code %in% site_filter)
    tibble(
        n_any_data     = tbl %>% filter(trend_reason != "all_missing") %>% distinct(site_code) %>% nrow(),
        n_eligible     = tbl %>% filter(trend_reason == "ok") %>% distinct(site_code) %>% nrow(),
        n_sig_increase = tbl %>% filter(trend_reason == "ok", trend_class == "sig_positive") %>% nrow(),
        n_sig_decrease = tbl %>% filter(trend_reason == "ok", trend_class == "sig_negative") %>% nrow(),
        n_non_sig      = tbl %>% filter(trend_reason == "ok", trend_class == "non_sig") %>% nrow()
    )
}

site_counts_full_network <- bind_rows(
    eligibility_counts(dep_trends,    us_sites) %>% mutate(analyte = "SO4_dep"),
    eligibility_counts(pH_trends,     us_sites) %>% mutate(analyte = "pH"),
    eligibility_counts(spCond_trends, us_sites) %>% mutate(analyte = "spCond"),
    eligibility_counts(DOC_trends,    us_sites) %>% mutate(analyte = "DOC")
) %>% relocate(analyte)

cat("\n--- Full network (Table S1 population, includes Krycklan/McMurdo) ---\n")
print(site_counts_full_network)

# Separate check against the Methods sentence ("Of these CONUS sites,
# 103 had DOC observations, 52 met trend eligibility criteria...") --
# intentionally the smaller CONUS-only population, not the one above.
site_counts_conus <- bind_rows(
    eligibility_counts(dep_trends,    conus_sites) %>% mutate(analyte = "SO4_dep"),
    eligibility_counts(pH_trends,     conus_sites) %>% mutate(analyte = "pH"),
    eligibility_counts(spCond_trends, conus_sites) %>% mutate(analyte = "spCond"),
    eligibility_counts(DOC_trends,    conus_sites) %>% mutate(analyte = "DOC")
) %>% relocate(analyte)

cat("\n--- CONUS only (Methods-sentence check) ---\n")
print(site_counts_conus)

sig_doc_sites <- DOC_trends %>%
    filter(site_code %in% conus_sites, trend_reason == "ok",
           trend_class %in% c("sig_positive", "sig_negative")) %>%
    pull(site_code)

sig_ph_sites <- pH_trends %>%
    filter(site_code %in% conus_sites, trend_reason == "ok",
           trend_class %in% c("sig_positive", "sig_negative")) %>%
    pull(site_code)

cat("\nCONUS sites with both a significant DOC and a significant pH trend:",
    length(intersect(sig_doc_sites, sig_ph_sites)), "\n")

# --------------------------------------------------------------
# A2. Slope summaries by analyte (mean/median/quartiles, plus the
#     min and max significant slope WITH site names, for citing
#     specific sites in the text)
# --------------------------------------------------------------

cat("\n=== A2. SLOPE SUMMARIES ===\n")

slope_summary <- function(trend_tbl, unit_label, site_filter = us_sites) {
    eligible <- trend_tbl %>% filter(trend_reason == "ok", site_code %in% site_filter)

    by_class <- eligible %>%
        group_by(trend_class) %>%
        summarize(
            n = n(), mean_slope = mean(slope_sen, na.rm = TRUE),
            median_slope = median(slope_sen, na.rm = TRUE),
            q25 = quantile(slope_sen, 0.25, na.rm = TRUE),
            q75 = quantile(slope_sen, 0.75, na.rm = TRUE),
            .groups = "drop"
        )

    extremes <- eligible %>%
        filter(trend_class %in% c("sig_positive", "sig_negative")) %>%
        arrange(slope_sen) %>%
        slice(c(1, n())) %>%
        select(site_code, slope_sen, trend_class)

    cat("\n---", unit_label, "---\n")
    print(by_class)
    cat("Min/max slope among significant sites:\n")
    print(extremes)

    list(by_class = by_class, extremes = extremes)
}

dep_slopes    <- slope_summary(dep_trends,    "SO4 deposition (kg S ha-1 yr-1)")
pH_slopes     <- slope_summary(pH_trends,     "Stream pH (units yr-1)")
spCond_slopes <- slope_summary(spCond_trends, "Specific conductance (uS cm-1 yr-1)")
DOC_slopes    <- slope_summary(DOC_trends,    "Stream DOC (mg C L-1 yr-1)")

# --------------------------------------------------------------
# A3. Magnitude checks: SO4 deposition and pH change over the record,
#     in units a reader can picture (a Theil-Sen slope in kg S ha-1
#     yr-1 or pH units yr-1 isn't intuitive on its own).
# --------------------------------------------------------------

cat("\n=== A3. MAGNITUDE OF CHANGE: SO4 DEPOSITION AND pH ===\n")

dep_eligible_sites <- dep_trends %>% filter(trend_reason == "ok") %>% pull(site_code)

dep_start_end <- dep_annual %>%
    filter(site_code %in% dep_eligible_sites) %>%
    group_by(site_code) %>%
    arrange(water_year) %>%
    summarize(
        record_start = min(water_year, na.rm = TRUE),
        record_end   = max(water_year, na.rm = TRUE),
        start_dep    = mean(value[1:5], na.rm = TRUE),
        end_dep      = mean(tail(value, 5), na.rm = TRUE),
        .groups = "drop"
    ) %>%
    mutate(abs_change = end_dep - start_dep, pct_change = 100 * abs_change / start_dep)

dep_start_end_summary <- dep_start_end %>%
    summarize(median_start = median(start_dep, na.rm = TRUE),
              median_end = median(end_dep, na.rm = TRUE),
              median_pct_change = median(pct_change, na.rm = TRUE))

cat("\n→ SO4 deposition magnitude, network-wide, n =", nrow(dep_start_end), ":\n")
print(dep_start_end_summary)

# Deposition monitoring started at different sites in different
# decades. Worth checking whether that alone explains some of the
# spread in percent decline -- a later start year landing after most
# of the post-Clean-Air-Act decline already happened would show up as
# a weaker apparent trend, which would be a monitoring artifact rather
# than a real difference between sites.
cat("\nCorrelation between record start year and magnitude of decline\n")
cat("(a negative correlation with pct_change would mean later-starting\n")
cat("sites show smaller declines -- i.e. some of the spread is a\n")
cat("monitoring-window artifact, not a real site difference):\n")
print(cor.test(dep_start_end$record_start, dep_start_end$pct_change, method = "spearman"))

dep_by_era <- dep_start_end %>%
    mutate(era = if_else(record_start < 2000, "started before 2000", "started 2000 or later")) %>%
    group_by(era) %>%
    summarize(n = n(), median_start_dep = median(start_dep, na.rm = TRUE),
              median_end_dep = median(end_dep, na.rm = TRUE),
              median_pct_change = median(pct_change, na.rm = TRUE), .groups = "drop")

cat("\nSplit by monitoring era:\n")
print(dep_by_era)

# Total pH change over the record at sig-increase sites (reported in
# the draft as 0.52, IQR 0.28-0.64). This pairs with the "48% of 77
# sites" line, which is a full-network count, not CONUS-restricted --
# so it's computed over the full master table here, not conus_sites.
pH_total_change <- master %>%
    filter(pH_trend_reason == "ok", pH_trend_class == "sig_positive") %>%
    mutate(total_change = pH_slope_sen * pH_n_window_years) %>%
    summarize(median_total_change = median(total_change, na.rm = TRUE),
              q25 = quantile(total_change, 0.25, na.rm = TRUE),
              q75 = quantile(total_change, 0.75, na.rm = TRUE))

cat("\nMedian total pH increase over record, sig-increase sites:\n")
print(pH_total_change)

# --------------------------------------------------------------
# A4. Qualifying trend-window lengths
# --------------------------------------------------------------

cat("\n=== A4. QUALIFYING WINDOW LENGTHS ===\n")

window_lengths <- master %>%
    filter(site_code %in% conus_sites, DOC_trend_reason == "ok") %>%
    summarize(median_DOC_window = median(DOC_n_window_years, na.rm = TRUE),
              median_pH_window = median(pH_n_window_years, na.rm = TRUE),
              median_spC_window = median(spCond_n_window_years, na.rm = TRUE),
              median_dep_window = median(atm_dep_SO4_n_window_years, na.rm = TRUE))

print(window_lengths)

# --------------------------------------------------------------
# A5. Biplot quadrant counts (Fig. 6)
# --------------------------------------------------------------

cat("\n=== A5. BIPLOT QUADRANT COUNTS ===\n")

biplot_sites <- master %>%
    filter(site_code %in% conus_sites, DOC_trend_reason == "ok",
           pH_trend_reason == "ok", spCond_trend_reason == "ok",
           !is.na(pH_slope_sen), !is.na(spCond_slope_sen)) %>%
    mutate(
        quadrant = case_when(
            pH_slope_sen > 0 & spCond_slope_sen < 0 ~ "acid recovery",
            pH_slope_sen > 0 & spCond_slope_sen > 0 ~ "enhanced weathering",
            pH_slope_sen < 0 & spCond_slope_sen > 0 ~ "acidification",
            pH_slope_sen < 0 & spCond_slope_sen < 0 ~ "no known mechanism",
            TRUE ~ "on axis"
        )
    )

cat("n =", nrow(biplot_sites), "sites with concurrent DOC/pH/spCond records\n\n")
print(biplot_sites %>% count(quadrant, DOC_trend_class) %>% arrange(quadrant, DOC_trend_class))

# Site-level detail for the two right-hand quadrants specifically
# (acid recovery and enhanced weathering -- pH increasing either way),
# since those are the two quadrants the DOC discussion actually leans
# on.
cat("\nSite-level detail, acid-recovery and enhanced-weathering quadrants:\n")
biplot_sites %>%
    filter(quadrant %in% c("acid recovery", "enhanced weathering")) %>%
    select(site_code, quadrant, pH_slope_sen, spCond_slope_sen, DOC_slope_sen, DOC_trend_class) %>%
    arrange(quadrant, desc(DOC_slope_sen)) %>%
    print(n = Inf)

# --------------------------------------------------------------
# A6. Case-study domain detail: HBEF / Sleepers / Niwot, every site
#     named once, feeds the case-study-site-detail paragraph and a
#     supplementary table.
# --------------------------------------------------------------

cat("\n=== A6. CASE-STUDY DOMAIN DETAIL ===\n")

domain_trend_detail <- function(site_codes) {
    pull_trend <- function(df, analyte_name) {
        df %>%
            filter(site_code %in% site_codes) %>%
            transmute(site_code,
                      !!paste0(analyte_name, "_slope")  := slope_sen,
                      !!paste0(analyte_name, "_ci_lo")  := ci_lower,
                      !!paste0(analyte_name, "_ci_hi")  := ci_upper,
                      !!paste0(analyte_name, "_class")  := trend_class,
                      !!paste0(analyte_name, "_reason") := trend_reason)
    }
    pull_trend(DOC_trends, "DOC") %>%
        full_join(pull_trend(pH_trends, "pH"), by = "site_code") %>%
        full_join(pull_trend(spCond_trends, "spCond"), by = "site_code") %>%
        arrange(site_code)
}

case_study_table <- bind_rows(
    domain_trend_detail(hbef_sites)     %>% mutate(domain = "HBEF"),
    domain_trend_detail(sleepers_sites) %>% mutate(domain = "Sleepers"),
    domain_trend_detail(niwot_sites)    %>% mutate(domain = "Niwot")
) %>% relocate(domain, .after = site_code)

print(case_study_table, n = Inf)

case_study_domain_counts <- case_study_table %>%
    group_by(domain) %>%
    summarize(n_total = n(),
              n_sig_doc = sum(DOC_class %in% c("sig_positive", "sig_negative"), na.rm = TRUE),
              n_insufficient = sum(is.na(DOC_reason) | DOC_reason != "ok", na.rm = TRUE),
              .groups = "drop")

cat("\n→ Case-study site detail paragraph:\n")
print(case_study_domain_counts)

# The Niwot and Sleepers sites without a significant DOC trend, plus
# Como (insufficient DOC data), are worth a closer look on their own --
# the Results paragraph cites them as a group, so it's worth confirming
# the pH/spCond pattern actually holds across all of them individually
# rather than just the domain as a whole.
cat("\nNiwot detail (Martinelli / Green Lake 5 / Saddle / Como):\n")
case_study_table %>%
    filter(domain == "Niwot", site_code %in% c("MARTINELLI", "GREEN5", "SADDLE", "como")) %>%
    print(n = Inf, width = Inf)

# HBEF spCond magnitude, start-of-record vs. end-of-record: verifies
# the "~65-75 -> ~50-60 uS/cm, roughly 20-25% decrease" claim in the
# HBEF discussion of recovery chemistry.
hbef_spcond_start_end <- spCond_annual %>%
    filter(site_code %in% hbef_sites) %>%
    group_by(site_code) %>%
    arrange(water_year) %>%
    summarize(start_spcond = mean(value[1:5], na.rm = TRUE),
              end_spcond = mean(tail(value, 5), na.rm = TRUE), .groups = "drop") %>%
    mutate(pct_change = 100 * (end_spcond - start_spcond) / start_spcond)

cat("\nHBEF spCond, start vs. end of record:\n")
print(hbef_spcond_start_end, n = Inf)
cat(sprintf("Start-of-record range: %.0f to %.0f uS/cm | End-of-record range: %.0f to %.0f uS/cm | Change: %.0f%% to %.0f%%\n",
            min(hbef_spcond_start_end$start_spcond), max(hbef_spcond_start_end$start_spcond),
            min(hbef_spcond_start_end$end_spcond), max(hbef_spcond_start_end$end_spcond),
            min(hbef_spcond_start_end$pct_change), max(hbef_spcond_start_end$pct_change)))

# --------------------------------------------------------------
# A7. Fig. 2 data-description stats: domain-level ranges and
#     fold-differences, cited when describing what Fig. 2 shows.
# --------------------------------------------------------------

cat("\n=== A7. FIGURE 2 DATA-DESCRIPTION STATS ===\n")

name_for <- function(rl) row_display_lookup$display_name[match(rl, row_display_lookup$row_label)]

describe_analyte_range <- function(analyte_name, unit) {
    d  <- row_analyte_summary %>% filter(analyte == analyte_name, row_label %in% domain_order)
    lo <- d %>% slice_min(med, n = 1, with_ties = FALSE)
    hi <- d %>% slice_max(med, n = 1, with_ties = FALSE)
    cat(sprintf("\n--- %s (%s) ---\n", analyte_name, unit))
    cat(sprintf("lowest:  %-25s %.3g\n", name_for(lo$row_label), lo$med))
    cat(sprintf("highest: %-25s %.3g\n", name_for(hi$row_label), hi$med))
    cat(sprintf("fold-range: %.1fx\n", hi$med / lo$med))
}

for (a in list(c("SO4", "kg S ha-1 yr-1"), c("DOC", "mg C L-1"),
               c("pH", "units"), c("spCond", "uS/cm"))) {
    describe_analyte_range(a[1], a[2])
}

cat("\n--- SO4 deposition by domain, descending, with region (regional-clustering check) ---\n")
row_analyte_summary %>%
    filter(analyte == "SO4", row_label %in% domain_order) %>%
    left_join(row_zone_lookup, by = "row_label") %>%
    left_join(row_display_lookup, by = "row_label") %>%
    arrange(desc(med)) %>%
    transmute(domain = display_name, zone, so4_median = round(med, 1)) %>%
    print(n = Inf)

cat("\n--- Within-domain DOC spread, multi-site domains only (n >= 3 sites) ---\n")
site_medians_long %>%
    filter(analyte == "DOC", row_label %in% domain_order) %>%
    group_by(row_label) %>%
    filter(n() >= 3) %>%
    summarize(n_sites = n(), lo = min(median_value), hi = max(median_value),
              fold = hi / lo, .groups = "drop") %>%
    left_join(row_display_lookup, by = "row_label") %>%
    arrange(desc(fold)) %>%
    select(domain = display_name, n_sites, lo, hi, fold) %>%
    print(n = Inf)

# --------------------------------------------------------------
# A8. Site names for the six most extreme analyte values (for citing
#     specific sites in the text alongside the fold-range numbers
#     above).
# --------------------------------------------------------------

cat("\n=== A8. GEOGRAPHIC INFO FOR EXTREME-VALUE SITES ===\n")

extreme_site_codes <- c("WS-10", "FK00", "BC_SW_4", "WS79", "Site5", "UpperJaramillo")

site_data %>%
    filter(site_code %in% extreme_site_codes) %>%
    select(site_code, site_fullname, domain, any_of(c("state", "state_province", "country",
                                                        "latitude", "longitude"))) %>%
    print(n = Inf)

# --------------------------------------------------------------
# A9. SAVE
# --------------------------------------------------------------

results_stats <- list(
    site_counts_full_network = site_counts_full_network,
    site_counts_conus        = site_counts_conus,
    dep_slopes               = dep_slopes,
    pH_slopes                = pH_slopes,
    spCond_slopes            = spCond_slopes,
    DOC_slopes                = DOC_slopes,
    dep_start_end_summary    = dep_start_end_summary,
    pH_total_change          = pH_total_change,
    window_lengths           = window_lengths,
    biplot_sites             = biplot_sites,
    case_study_table         = case_study_table,
    case_study_domain_counts = case_study_domain_counts,
    hbef_spcond_start_end    = hbef_spcond_start_end
)

saveRDS(results_stats, here("data_working", "results_stats.rds"))
write_csv(case_study_table, file.path(DIR_TABLES, "case_study_site_table.csv"))

cat("\nSaved data_working/results_stats.rds and data_working/tables/case_study_site_table.csv\n")

# ####################################################################
# B) DISCUSSION STATS
# ####################################################################
# Everything from here down supports a mechanistic ("why") claim
# rather than restating a magnitude or count. Section numbering
# restarts at B1 to match the Discussion's own structure rather than
# continuing straight on from A9.

# --------------------------------------------------------------
# B1. Why most sites show stability: non-significant slope
#     distribution, and whether those sites cluster at higher
#     baseline ionic strength (a weathering-buffered explanation).
# --------------------------------------------------------------

cat("\n\n=== B1. NON-SIGNIFICANT SITES: SLOPE DISTRIBUTION AND BASELINE spCOND ===\n")

non_sig <- DOC_trends %>% filter(trend_class == "non_sig", trend_reason == "ok")

non_sig_summary <- non_sig %>%
    summarize(n_sites = n(), median_slope = median(slope_sen, na.rm = TRUE),
              mean_slope = mean(slope_sen, na.rm = TRUE),
              q25 = quantile(slope_sen, 0.25, na.rm = TRUE),
              q75 = quantile(slope_sen, 0.75, na.rm = TRUE),
              pct_positive = 100 * mean(slope_sen > 0, na.rm = TRUE),
              pct_negative = 100 * mean(slope_sen < 0, na.rm = TRUE))

print(non_sig_summary)

# Baseline spCond = mean of a site's first 5 years of record, used
# throughout this section as a rough proxy for background ionic
# strength / weathering intensity.
baseline_spcond <- spCond_annual %>%
    group_by(site_code) %>%
    arrange(water_year) %>%
    slice_head(n = 5) %>%
    summarize(baseline_spcond = mean(value, na.rm = TRUE), n_years_used = n(), .groups = "drop") %>%
    filter(n_years_used >= 3)

non_sig_spcond_class <- non_sig %>%
    left_join(baseline_spcond, by = "site_code") %>%
    mutate(spcond_class = case_when(
        is.na(baseline_spcond) ~ "No data",
        baseline_spcond < 100 ~ "Low (<100)",
        baseline_spcond <= 200 ~ "Moderate (100-200)",
        TRUE ~ "High (>200)"
    )) %>%
    count(spcond_class) %>%
    mutate(pct = 100 * n / sum(n))

cat("\nBaseline spCond class among non-significant sites:\n")
print(non_sig_spcond_class)

# The classification above is a coarse 3-bin cut. A quick, model-free
# look at the same relationship using terciles of baseline spCond
# instead, checking whether the *rate* of significant DOC trends
# (not just where non-sig sites happen to sit) actually falls as
# baseline ionic strength rises:
doc_vs_baseline <- DOC_trends %>%
    filter(trend_reason == "ok") %>%
    left_join(baseline_spcond, by = "site_code") %>%
    filter(!is.na(baseline_spcond)) %>%
    mutate(doc_significant = trend_class %in% c("sig_positive", "sig_negative"),
           log_baseline = log10(baseline_spcond))

cat("\nRate of significant DOC trends by baseline-spCond tercile (n =",
    nrow(doc_vs_baseline), "):\n")
doc_vs_baseline %>%
    mutate(is_tercile = ntile(baseline_spcond, 3)) %>%
    group_by(is_tercile) %>%
    summarize(n = n(), pct_significant = round(100 * mean(doc_significant), 1),
              baseline_range = paste0(round(min(baseline_spcond)), "-", round(max(baseline_spcond))),
              .groups = "drop") %>%
    print()

# The tercile split assumes a monotonic relationship. A quadratic term
# checks whether the real shape is more of a threshold/plateau -- i.e.
# stability kicking in past some baseline IS rather than declining
# steadily across the whole range.
doc_vs_baseline_fit <- glm(doc_significant ~ log_baseline + I(log_baseline^2),
                            data = doc_vs_baseline, family = binomial)
cat("\nLogistic fit, significance ~ baseline spCond (log) + quadratic term:\n")
print(summary(doc_vs_baseline_fit))

# --------------------------------------------------------------
# B2. HBEF: baseline DOC as a soil-carbon-availability proxy
# --------------------------------------------------------------

cat("\n=== B2. HBEF BASELINE DOC (SUBSTRATE-AVAILABILITY ARGUMENT) ===\n")

hbef_doc_baseline <- DOC_annual %>%
    filter(site_code %in% hbef_sites) %>%
    group_by(site_code) %>%
    arrange(water_year) %>%
    slice_head(n = 5) %>%
    summarize(baseline_doc = mean(value, na.rm = TRUE), n_years = n(), .groups = "drop") %>%
    arrange(desc(baseline_doc))

print(hbef_doc_baseline, n = Inf)

w9_doc    <- hbef_doc_baseline %>% filter(site_code == "w9") %>% pull(baseline_doc)
w8_doc    <- hbef_doc_baseline %>% filter(site_code == "w8") %>% pull(baseline_doc)
other_doc <- hbef_doc_baseline %>% filter(!site_code %in% c("w8", "w9")) %>% pull(baseline_doc)

cat("\n→ HBEF substrate availability:\n")
if (length(w9_doc) > 0) cat(sprintf("W9 baseline DOC: %.1f mg C L-1\n", w9_doc))
if (length(w8_doc) > 0) cat(sprintf("W8 baseline DOC: %.1f mg C L-1\n", w8_doc))
if (length(other_doc) > 0)
    cat(sprintf("Other HBEF sites: %.1f to %.1f mg C L-1 (median %.1f)\n",
                min(other_doc), max(other_doc), median(other_doc)))

# Same baseline-vs-endpoint framing as the spCond check in A6, applied
# to DOC here: how much did DOC itself actually move at HBEF, and does
# baseline DOC track with disturbance history (W1/W2/W4/W5 were
# experimentally manipulated; W3/W6/W7/W8/W9 were not)?
cat("\nHBEF DOC, start vs. end of record (all 9 watersheds):\n")
DOC_annual %>%
    filter(site_code %in% hbef_sites) %>%
    group_by(site_code) %>%
    arrange(water_year) %>%
    summarize(record_start = min(water_year, na.rm = TRUE), record_end = max(water_year, na.rm = TRUE),
              n_years = n(), start_doc = mean(value[1:5], na.rm = TRUE),
              end_doc = mean(tail(value, 5), na.rm = TRUE),
              pct_change = 100 * (end_doc - start_doc) / start_doc, .groups = "drop") %>%
    arrange(record_start) %>%
    print(n = Inf)

hbef_disturbed   <- c("w1", "w2", "w4", "w5")
hbef_undisturbed <- c("w3", "w6", "w7", "w8", "w9")

cat("\nBaseline DOC, disturbed vs. non-experimental HBEF watersheds:\n")
DOC_annual %>%
    filter(site_code %in% c(hbef_disturbed, hbef_undisturbed)) %>%
    group_by(site_code) %>%
    arrange(water_year) %>%
    summarize(baseline_doc = mean(value[1:5], na.rm = TRUE), n_years_used = n(), .groups = "drop") %>%
    mutate(group = if_else(site_code %in% hbef_disturbed,
                            "Disturbed (W1,W2,W4,W5)", "Non-experimental (W3,W6,W7,W8,W9)")) %>%
    arrange(group, site_code) %>%
    print(n = Inf)

# --------------------------------------------------------------
# B3. HBEF: temperature check -- rules out warming as the factor
#     separating browning (W8, W9) from non-browning (W1-W7)
#     watersheds, given otherwise uniform pH/spCond recovery
#     chemistry across the domain.
# --------------------------------------------------------------

cat("\n=== B3. HBEF TEMPERATURE TRENDS ===\n")

# master$temp_trend traces back to full_prism_climate.csv (var ==
# "temp_mean") built in 01_build_analysis_tables.R -- confirmed by a
# direct site-by-site comparison against that file, so this is one
# value accessed through the master table, not two competing sources.
hbef_temp <- master %>%
    filter(site_code %in% hbef_sites, !is.na(temp_trend)) %>%
    mutate(doc_group = if_else(site_code %in% c("w8", "w9"), "Browning", "Non-browning"))

if (nrow(hbef_temp) > 0) {
    print(hbef_temp %>% summarize(n_sites = n(), mean_slope = mean(temp_trend, na.rm = TRUE),
                                   min_slope = min(temp_trend, na.rm = TRUE),
                                   max_slope = max(temp_trend, na.rm = TRUE)))

    hbef_temp_comparison <- hbef_temp %>%
        group_by(doc_group) %>%
        summarize(n = n(), mean_temp_slope = mean(temp_trend, na.rm = TRUE), .groups = "drop")

    cat("\n→ Temperature uniformity check (browning vs. non-browning HBEF sites):\n")
    print(hbef_temp_comparison)
} else {
    hbef_temp_comparison <- NULL
    cat("No HBEF sites found in master table with temperature data\n")
}

# --------------------------------------------------------------
# B4. Sleepers River: geology context (baseline spCond vs. HBEF)
# --------------------------------------------------------------

cat("\n=== B4. SLEEPERS RIVER BASELINE spCOND ===\n")

sleepers_spcond_baseline <- spCond_annual %>%
    filter(site_code %in% sleepers_sites) %>%
    group_by(site_code) %>%
    summarize(baseline_spcond = mean(value, na.rm = TRUE), min_spcond = min(value, na.rm = TRUE),
              max_spcond = max(value, na.rm = TRUE), .groups = "drop") %>%
    arrange(baseline_spcond)

print(sleepers_spcond_baseline)

# --------------------------------------------------------------
# B5. Niwot: within-domain consistency check (QA, not a manuscript
#     number on its own) -- confirms DOC and spCond trend directions
#     match the acid-recovery / enhanced-weathering framework at every
#     Niwot site before citing the domain as supporting evidence.
# --------------------------------------------------------------

cat("\n=== B5. NIWOT WITHIN-DOMAIN PATTERN CHECK ===\n")

niwot_pattern <- DOC_trends %>%
    filter(site_code %in% niwot_sites) %>%
    select(site_code, DOC_slope = slope_sen, DOC_class = trend_class) %>%
    left_join(spCond_trends %>% filter(site_code %in% niwot_sites) %>%
                  select(site_code, spCond_slope = slope_sen, spCond_class = trend_class),
              by = "site_code") %>%
    mutate(pattern_check = case_when(
        DOC_class == "sig_negative" & spCond_class == "sig_positive" ~ "Consistent",
        DOC_class == "non_sig" & spCond_class == "non_sig" ~ "Consistent",
        TRUE ~ "CHECK THIS"
    ))

print(niwot_pattern)

niwot_spcond_baseline <- spCond_annual %>%
    filter(site_code %in% niwot_sites) %>%
    group_by(site_code) %>%
    arrange(water_year) %>%
    slice_head(n = 5) %>%
    summarize(baseline_spcond = mean(value, na.rm = TRUE), n_years_used = n(), .groups = "drop") %>%
    arrange(baseline_spcond)

cat("\nNiwot baseline spCond:\n")
print(niwot_spcond_baseline)

# --------------------------------------------------------------
# B6. Santee / Konza: baseline ionic strength context -- high-IS
#     sites with no significant DOC trend, additional support for the
#     weathering-buffered stability mechanism.
# --------------------------------------------------------------

cat("\n=== B6. SANTEE / KONZA BASELINE spCOND ===\n")

high_is_baseline <- spCond_annual %>%
    filter(site_code %in% c(santee_sites, konza_sites)) %>%
    group_by(site_code) %>%
    summarize(baseline_spcond = mean(value, na.rm = TRUE), min_spcond = min(value, na.rm = TRUE),
              max_spcond = max(value, na.rm = TRUE), .groups = "drop") %>%
    mutate(domain = if_else(site_code %in% santee_sites, "Santee", "Konza"))

print(high_is_baseline)

# --------------------------------------------------------------
# B7. HBEF W1: check for wollastonite-addition contamination.
#     W1 received an experimental calcium-silicate mineral addition
#     starting in 1999 (Johnson et al. 2014; Marinos et al. 2018),
#     which could plausibly show up in its DOC record independent of
#     anything to do with acid recovery. If W1's DOC shifted around
#     1999 in a way W3 (a true untreated reference) didn't, that trend
#     shouldn't be read as a recovery signal.
# --------------------------------------------------------------

cat("\n=== B7. W1 WOLLASTONITE-ADDITION CHECK ===\n")

cat("\nW1 DOC trend (full record):\n")
print(DOC_trends %>% filter(site_code == "w1"))

w1_annual <- DOC_annual %>% filter(site_code == "w1") %>% arrange(water_year)
w3_annual <- DOC_annual %>% filter(site_code == "w3") %>% arrange(water_year)

cat("\nW1 (treated) pre- vs. post-1999 mean DOC:\n")
w1_annual %>%
    mutate(period = if_else(water_year < 1999, "pre-1999 (baseline)", "post-1999 (post-wollastonite)")) %>%
    group_by(period) %>%
    summarize(mean_doc = mean(value, na.rm = TRUE), n_years = n(), .groups = "drop") %>%
    print()

cat("\nW3 (untreated reference) pre- vs. post-1999 mean DOC, for comparison:\n")
w3_annual %>%
    mutate(period = if_else(water_year < 1999, "pre-1999", "post-1999")) %>%
    group_by(period) %>%
    summarize(mean_doc = mean(value, na.rm = TRUE), n_years = n(), .groups = "drop") %>%
    print()

# --------------------------------------------------------------
# B8. Watershed area range across trend-eligible sites -- comes up in
#     Discussion when addressing whether the site set skews toward
#     small headwater catchments.
# --------------------------------------------------------------

cat("\n=== B8. WATERSHED AREA, TREND-ELIGIBLE SITES ===\n")

doc_eligible_sites <- DOC_trends %>% filter(trend_reason == "ok") %>% pull(site_code) %>% unique()

site_data %>%
    filter(site_code %in% doc_eligible_sites) %>%
    summarize(n = n(), min_km2 = min(ws_area_ha, na.rm = TRUE) / 100,
              max_km2 = max(ws_area_ha, na.rm = TRUE) / 100,
              median_km2 = median(ws_area_ha, na.rm = TRUE) / 100) %>%
    print()

# --------------------------------------------------------------
# B9. Cross-checks against discharge behavior, one DOC-first and one
#     Q-first, as a discussion-side sanity check on the "hydrology,
#     not just weathering/acid-base chemistry, is part of the
#     stability story" argument. This corresponds to Table S5;
#     recomputed independently here as an audit rather than reused
#     directly from that table's build script.
# --------------------------------------------------------------

cat("\n=== B9. DISCHARGE BEHAVIOR AT CHEMISTRY-SIGNIFICANT SITES ===\n")

q_sig_sites <- q_mean_trends %>%
    filter(trend_reason == "ok", trend_class %in% c("sig_positive", "sig_negative")) %>%
    select(site_code, Q_class = trend_class, Q_slope = slope_sen)

chem_at_q_sig <- q_sig_sites %>%
    left_join(DOC_trends %>% select(site_code, DOC_class = trend_class), by = "site_code") %>%
    left_join(pH_trends %>% select(site_code, pH_class = trend_class), by = "site_code") %>%
    left_join(spCond_trends %>% select(site_code, spCond_class = trend_class), by = "site_code") %>%
    arrange(Q_class, site_code)

cat("\nChemistry trend status at the", nrow(q_sig_sites), "sites with a significant Q trend:\n")
print(chem_at_q_sig, n = Inf)

cat("\nOf those, sites where a chemistry trend is ALSO significant:\n")
chem_at_q_sig %>%
    filter(DOC_class %in% c("sig_positive", "sig_negative") |
               pH_class %in% c("sig_positive", "sig_negative") |
               spCond_class %in% c("sig_positive", "sig_negative")) %>%
    print(n = Inf)

doc_sig_sites <- DOC_trends %>%
    filter(trend_reason == "ok", trend_class %in% c("sig_positive", "sig_negative")) %>%
    select(site_code, DOC_class = trend_class)

cat("\nDischarge-behavior trends (flashiness, CV, runoff ratio) at the",
    nrow(doc_sig_sites), "DOC-significant sites:\n")
doc_sig_sites %>%
    left_join(q_rbi_trends  %>% select(site_code, rbi_class = trend_class), by = "site_code") %>%
    left_join(q_cv_trends   %>% select(site_code, cv_class = trend_class), by = "site_code") %>%
    left_join(runoff_trends %>% select(site_code, runoff_class = trend_class), by = "site_code") %>%
    print(n = Inf)

# --------------------------------------------------------------
# B10. SAVE
# --------------------------------------------------------------

discussion_stats <- list(
    non_sig_summary          = non_sig_summary,
    non_sig_spcond_class     = non_sig_spcond_class,
    hbef_doc_baseline        = hbef_doc_baseline,
    hbef_temp_comparison     = hbef_temp_comparison,
    sleepers_spcond_baseline = sleepers_spcond_baseline,
    niwot_pattern            = niwot_pattern,
    niwot_spcond_baseline    = niwot_spcond_baseline,
    high_is_baseline         = high_is_baseline,
    chem_at_q_sig            = chem_at_q_sig
)

saveRDS(discussion_stats, here("data_working", "discussion_stats.rds"))
cat("\nSaved data_working/discussion_stats.rds\n")

message("\n===== 10_manuscript_statistics.R complete =====\n")
