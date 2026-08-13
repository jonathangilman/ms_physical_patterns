# ============================================================
# 01_build_analysis_tables.R
#
# Builds every analysis-ready table the rest of the pipeline runs on,
# straight from raw MacroSheds data:
#   A) site-year discharge / climate / productivity metrics
#   B) volume-weighted mean (VWM) chemistry -- DOC, pH, spCond, Ca, SO4_S
#   C) canonical annual VWM tables per analyte (direct trend-engine inputs)
#   D) annual discharge-metric tables (q_mean, runoff ratio, RBI, CV)
#   E) static watershed attribute table (soil, land cover, terrain, GPP/NDVI)
#
# This used to be four separate scripts, plus a chemistry VWM step that
# had drifted out of sync with everything downstream of it (wrong output
# shape, wrong file names, one section that was a copy-paste of another
# and never actually got fixed). Consolidated into one script so the
# whole prep stage runs start to finish in a single pass, and so section B
# feeds section C directly instead of round-tripping through disk.
#
# OUTPUTS
#   data_working/clim_summaries.rds
#   data_working/productivity_summaries.rds
#   data_working/discharge_metrics_siteyear.rds
#   data_working/trends/full_prism_climate.csv
#   data_working/DOC_VWM_annual.rds
#   data_working/pH_VWM_annual.rds
#   data_working/chem_VWM_annual.rds
#   data_working/annual/DOC_annual.rds
#   data_working/annual/pH_annual.rds
#   data_working/annual/spCond_annual.rds
#   data_working/annual/Ca_annual.rds
#   data_working/annual/SO4_S_annual.rds
#   data_working/annual/atm_dep_SO4_flux_mean_annual.rds
#   data_working/annual/atm_dep_H_flux_mean_annual.rds
#   data_working/annual/q_mean_annual.rds
#   data_working/annual/runoff_ratio_annual.rds
#   data_working/annual/q_rbi_annual.rds
#   data_working/annual/q_cv_annual.rds
#   data_working/site_attributes_full.rds
#
# DESIGN RULES (do not violate)
#   - Water year = Oct 1-Sep 30, not calendar year, everywhere in this file
#   - Discharge: ms_interp == 0 only, no interpolated values
#   - VWM = sum(C*Q)/sum(Q) per site per water year, on daily paired
#     chemistry-discharge data (manuscript Methods, "Volume-Weighted Mean
#     Chemistry"). Same formula for every analyte, including pH -- the
#     manuscript doesn't use an H+ back-transform, so this doesn't either.
#   - Section B reuses q_data (already area-normalized, already ms_interp
#     filtered, built in section A) instead of reloading discharge. Using
#     mm/day instead of the L/s the manuscript formula is written in
#     doesn't change the VWM result -- Q's units are a per-site linear
#     rescaling and cancel out of the sum(C*Q)/sum(Q) ratio. Deliberately
#     NOT q_good, though -- q_good is discharge after the frequency_check
#     "good site-year" gate used for discharge-metric eligibility in
#     section A, and the manuscript's VWM method doesn't apply any such
#     gate to discharge before pairing it with chemistry (a water year
#     counts as observed with as little as one valid paired C-Q day, no
#     completeness floor on Q itself). Joining to q_good would silently
#     drop chemistry-VWM site-years wherever discharge alone failed that
#     unrelated eligibility check.
#   - Don't join annual/seasonal/monthly tables together -- stack with
#     bind_rows(). Joining across agg levels creates .x/.y columns and NA
#     bloat.
#   - scaleQ / scaleQds (section A) use GLOBAL mean/sd across all sites and
#     years, not per-site. Intentional, for consistency with the original
#     pipeline.
#   - Trend significance everywhere downstream: zyp.sen + confint.zyp, CI
#     excludes zero. Not a Mann-Kendall p-value. The climate trend CSV at
#     the end of section A uses the same method for consistency.
# ============================================================

rm(list = ls())

suppressPackageStartupMessages({
    library(here)
    library(tidyverse)
    library(lubridate)
    library(arrow)
    library(macrosheds)
    library(moments)   # skewness / kurtosis
    library(zyp)       # Sen slope + CI for climate trends
})

source(here("src", "setup.R"))

# ============================================================
# shared config
# ============================================================
DIR_WORK   <- here("data_working")
DIR_TRENDS <- here("data_working", "trends")
DIR_ANNUAL <- here("data_working", "annual")
dir.create(DIR_WORK,   recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_TRENDS, recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_ANNUAL, recursive = TRUE, showWarnings = FALSE)

MS_ROOT <- here(my_ms_dir)   # defined in setup.R
MS_VER  <- "v2"

PATH_CLIM_FEATHER <- here("data_raw", "ms", "v2", "v1", "spatial_timeseries_climate.feather")
PATH_VEG_FEATHER  <- here("data_raw", "ms", "v2", "v1", "spatial_timeseries_vegetation.feather")

# Precipitation event threshold (mm/day) for ppt_days and intensity ratio
PPT_DAY_THRESHOLD_MM <- 5

# Minimum number of years for a climate trend to be marked "good"
CLIM_TREND_MIN_YEARS <- 10

# Atmospheric deposition variable names (must match var column in clim feather)
ATM_DEP_VARS <- c("SO4_flux_mean", "H_flux_mean")

# Trend eligibility thresholds, used for the diagnostic audit in section C
# only -- the actual trend engine (02_compute_trends_and_master_table.R)
# uses reduce_to_best_range and may qualify more sites than this simple
# whole-record rule does. Don't confuse the two eligibility counts.
MIN_YEARS        <- 10
MAX_MISSING_FRAC <- 0.40

# Output paths, section A
OUT_CLIM       <- here("data_working", "clim_summaries.rds")
OUT_PROD       <- here("data_working", "productivity_summaries.rds")
OUT_SITEYEAR   <- here("data_working", "discharge_metrics_siteyear.rds")
OUT_CLIM_TREND <- here("data_working", "trends", "full_prism_climate.csv")

# ============================================================
# shared helpers
# ============================================================

# Hard stop if a required file is missing
assert_file <- function(path) {
    if (!file.exists(path)) stop("Missing required file: ", path, call. = FALSE)
    invisible(TRUE)
}

# Hard stop if a data frame is missing expected columns
assert_has_cols <- function(df, cols, name) {
    miss <- setdiff(cols, names(df))
    if (length(miss) > 0) {
        stop(
            sprintf(
                "[%s] missing required columns: %s\nHas: %s",
                name,
                paste(miss, collapse = ", "),
                paste(names(df), collapse = ", ")
            ),
            call. = FALSE
        )
    }
    invisible(TRUE)
}

# Water year: Oct-Dec belong to the NEXT calendar year
wy_from_date <- function(date) {
    yr <- lubridate::year(date)
    mo <- lubridate::month(date)
    if_else(mo %in% c(10L, 11L, 12L), yr + 1L, yr)
}

# Season labels (used for stacking, not joining)
season_from_month <- function(mo) {
    case_when(
        mo %in% c(6L, 7L, 8L)   ~ "Summer",
        mo %in% c(12L, 1L, 2L)  ~ "Winter",
        mo %in% c(3L, 4L, 5L)   ~ "Spring",
        mo %in% c(9L, 10L, 11L) ~ "Fall",
        TRUE                     ~ NA_character_
    )
}

# Richards-Baker flashiness index
rbi_print <- function(x) {
    if (length(x) < 2) return(NA_real_)
    d     <- diff(x)
    denom <- sum(x[2:length(x)])
    if (!is.finite(denom) || denom == 0) return(NA_real_)
    sum(abs(d)) / denom
}

# AR(1) autocorrelation coefficient
ar1_print <- function(x) {
    if (length(x) < 5) return(NA_real_)
    as.numeric(stats::ar(x, aic = FALSE, order.max = 1, na.action = na.pass)$ar)
}

# Diagnostic eligibility summary using a simple whole-record span rule.
# Section C prints this for awareness only -- it doesn't drive any
# filtering here. The real trend engine (script 02) searches for the
# longest qualifying sub-window instead, which may qualify more sites.
site_year_eligibility <- function(df_non_na) {
    df_non_na %>%
        distinct(site_code, water_year) %>%
        group_by(site_code) %>%
        summarize(
            n_obs_years  = n(),
            wy_min       = min(water_year, na.rm = TRUE),
            wy_max       = max(water_year, na.rm = TRUE),
            span_years   = wy_max - wy_min + 1L,
            missing_frac = 1 - (n_obs_years / span_years),
            .groups = "drop"
        ) %>%
        mutate(
            eligible_ge10             = n_obs_years >= MIN_YEARS,
            eligible_ge10_and_missing = (n_obs_years >= MIN_YEARS) & (missing_frac <= MAX_MISSING_FRAC)
        )
}

# Standard audit block for each annual table in section C
audit_annual <- function(df, analyte_name) {
    stopifnot(all(c("site_code", "water_year", "value", "analyte") %in% names(df)))

    df_nona <- df %>% filter(!is.na(value))
    n_sites <- n_distinct(df_nona$site_code)
    n_rows  <- nrow(df_nona)
    min_wy  <- suppressWarnings(min(df_nona$water_year, na.rm = TRUE))
    max_wy  <- suppressWarnings(max(df_nona$water_year, na.rm = TRUE))

    elig    <- site_year_eligibility(df_nona)
    n_ge10  <- sum(elig$eligible_ge10,             na.rm = TRUE)
    n_ge10m <- sum(elig$eligible_ge10_and_missing, na.rm = TRUE)

    cat("\n================ ANNUAL TABLE AUDIT ================\n")
    cat("analyte                                  :", analyte_name, "\n")
    cat("rows (non-NA value)                      :", n_rows, "\n")
    cat("sites (non-NA value)                     :", n_sites, "\n")
    cat("water_year range                         :", min_wy, "to", max_wy, "\n")
    cat("sites >= 10 observed years               :", n_ge10, "\n")
    cat("sites >= 10 yrs AND <= 40% missingness   :", n_ge10m,
        " [simple span rule -- script 02 may differ]\n")
    cat("=====================================================\n")
}

# ############################################################
# SECTION A -- site-year discharge / climate / productivity metrics
# ############################################################

# ---- A1) load sites + discharge ----
message("Loading MacroSheds sites and discharge...")

ms_site_data <- ms_load_sites() %>%
    select(site_code, domain, ws_area_ha)

site_data <- ms_load_sites()

q_data <- ms_load_product(
    macrosheds_root = MS_ROOT,
    prodname        = "discharge",
    version         = "latest",
    warn            = FALSE
)

assert_has_cols(ms_site_data, c("site_code", "ws_area_ha"), "ms_load_sites")
assert_has_cols(q_data, c("site_code", "date", "val", "ms_interp"), "discharge")

# Remove interpolated discharge and deduplicate
q_data <- q_data %>%
    distinct(site_code, date, .keep_all = TRUE) %>%
    filter(ms_interp == 0)

# Normalize discharge: L/s -> mm/day
# (L/s * 86400 s/d) / (ha * 10000 m2/ha) * 1000 mm/m / 1000 L/m3 = mm/day
q_data <- q_data %>%
    left_join(ms_site_data %>% select(site_code, ws_area_ha), by = "site_code") %>%
    mutate(
        val_mmd    = (val * 86400) / (ws_area_ha * 10000),
        water_year = wy_from_date(date),
        month      = lubridate::month(date)
    )

# ---- A2) filter to "good" site-years ----
message("Filtering discharge to qualifying site-years...")

if (exists("frequency_check", mode = "function")) {
    # Use MacroSheds frequency_check if available (preferred)
    freq_check <- frequency_check(q_data)
    assert_has_cols(freq_check, c("site_code", "water_year"), "frequency_check output")

    q_good <- q_data %>%
        right_join(
            freq_check %>% distinct(site_code, water_year),
            by = c("site_code", "water_year")
        )
} else {
    # Fallback: require >= 300 daily values per site-water-year
    warning("frequency_check() not found. Using fallback: >= 300 daily values per site-water-year.")

    q_good <- q_data %>%
        filter(!is.na(val_mmd)) %>%
        group_by(site_code, water_year) %>%
        mutate(n_daily = n()) %>%
        ungroup() %>%
        filter(n_daily >= 300) %>%
        select(-n_daily)
}

cat("\n--- AUDIT: discharge after quality filter ---\n")
cat("Distinct sites:", n_distinct(q_good$site_code), "\n")
cat("Distinct site-years:", n_distinct(paste(q_good$site_code, q_good$water_year)), "\n")

# ---- A3) discharge metrics (annual, monthly, seasonal) ----
message("Computing discharge metrics...")

# Long-term monthly means per site (for deseasonalization)
q_monthly_lt <- q_good %>%
    group_by(site_code, month) %>%
    summarize(lt_meanQ = mean(val_mmd, na.rm = TRUE), .groups = "drop")

q_good <- q_good %>%
    left_join(q_monthly_lt, by = c("site_code", "month")) %>%
    mutate(
        deseasonQ    = val_mmd - lt_meanQ,
        scaleQds     = (deseasonQ - mean(deseasonQ, na.rm = TRUE)) / sd(deseasonQ, na.rm = TRUE),
        scaleQ       = (val_mmd   - mean(val_mmd,   na.rm = TRUE)) / sd(val_mmd,   na.rm = TRUE),
        decimalY     = lubridate::decimal_date(date),
        sin_2pi_year = sin(2 * pi * decimalY),
        cos_2pi_year = cos(2 * pi * decimalY)
    )

# Drop site-years that would break the metrics below (no data, or zero mean Q)
q_wy_ok <- q_good %>%
    filter(!is.na(val_mmd)) %>%
    group_by(site_code, water_year) %>%
    summarize(n = n(), mean_q = mean(val_mmd, na.rm = TRUE), .groups = "drop") %>%
    filter(n > 3, mean_q > 0) %>%
    select(site_code, water_year)

q_good_ok <- q_good %>%
    inner_join(q_wy_ok, by = c("site_code", "water_year"))

q_metrics_siteyear <- q_good_ok %>%
    filter(!is.na(val_mmd)) %>%
    group_by(site_code, water_year) %>%
    summarize(
        q_mean = mean(val_mmd, na.rm = TRUE),
        q_q01  = quantile(val_mmd, probs = 0.01, na.rm = TRUE),
        q_q05  = quantile(val_mmd, probs = 0.05, na.rm = TRUE),
        q_q25  = quantile(val_mmd, probs = 0.25, na.rm = TRUE),
        q_q50  = quantile(val_mmd, probs = 0.50, na.rm = TRUE),
        q_q75  = quantile(val_mmd, probs = 0.75, na.rm = TRUE),
        q_q95  = quantile(val_mmd, probs = 0.95, na.rm = TRUE),
        q_q99  = quantile(val_mmd, probs = 0.99, na.rm = TRUE),
        q_cv   = sd(val_mmd, na.rm = TRUE) / mean(val_mmd, na.rm = TRUE),
        q_skew = moments::skewness(val_mmd, na.rm = TRUE),
        q_kurt = moments::kurtosis(val_mmd, na.rm = TRUE),
        q_ar1  = ar1_print(scaleQds),
        q_rbi  = rbi_print(val_mmd),
        a_flow_sig = lm(scaleQ ~ sin_2pi_year + cos_2pi_year,
                        na.action = na.omit)$coefficients[["sin_2pi_year"]],
        b_flow_sig = lm(scaleQ ~ sin_2pi_year + cos_2pi_year,
                        na.action = na.omit)$coefficients[["cos_2pi_year"]],
        .groups = "drop"
    ) %>%
    mutate(
        q_amp    = sqrt(a_flow_sig^2 + b_flow_sig^2),
        q_phi    = atan(-a_flow_sig / b_flow_sig),
        agg_code = "annual"
    )

# High flow days: days exceeding mean + 1 SD within site-year
q_mean_sd <- q_good_ok %>%
    group_by(site_code, water_year) %>%
    summarize(
        q_mean = mean(val_mmd, na.rm = TRUE),
        q_sd   = sd(val_mmd,   na.rm = TRUE),
        .groups = "drop"
    ) %>%
    mutate(q_mean_plus_sd = q_mean + q_sd) %>%
    select(site_code, water_year, q_mean_plus_sd)

q_high_flows <- q_good_ok %>%
    left_join(q_mean_sd, by = c("site_code", "water_year")) %>%
    filter(!is.na(val_mmd), val_mmd > q_mean_plus_sd) %>%
    count(site_code, water_year, name = "high_flow_days") %>%
    mutate(agg_code = "annual")

# Median cumulative Q day-of-water-year (Q50 timing)
q_doy <- q_good_ok %>%
    group_by(site_code, water_year) %>%
    arrange(date) %>%
    mutate(
        q50_sum    = 0.5 * sum(val_mmd, na.rm = TRUE),
        q_sum      = cumsum(val_mmd),
        q50_exceed = if_else(q_sum > q50_sum, 1L, 0L)
    ) %>%
    ungroup() %>%
    filter(q50_exceed == 1) %>%
    group_by(site_code, water_year) %>%
    slice_head(n = 1) %>%
    mutate(
        q50_dowy_exceed = as.numeric(difftime(
            date,
            as.Date(paste0(water_year - 1L, "-10-01")),
            units = "days"
        ))
    ) %>%
    ungroup() %>%
    select(site_code, water_year, q50_dowy_exceed) %>%
    mutate(agg_code = "annual")

q_month <- q_good_ok %>%
    group_by(site_code, month, water_year) %>%
    summarize(
        q_mean = mean(val_mmd, na.rm = TRUE),
        q_q01  = quantile(val_mmd, probs = 0.01, na.rm = TRUE),
        q_q05  = quantile(val_mmd, probs = 0.05, na.rm = TRUE),
        q_q25  = quantile(val_mmd, probs = 0.25, na.rm = TRUE),
        q_q50  = quantile(val_mmd, probs = 0.50, na.rm = TRUE),
        q_q75  = quantile(val_mmd, probs = 0.75, na.rm = TRUE),
        q_q95  = quantile(val_mmd, probs = 0.95, na.rm = TRUE),
        q_q99  = quantile(val_mmd, probs = 0.99, na.rm = TRUE),
        q_cv   = sd(val_mmd, na.rm = TRUE) / mean(val_mmd, na.rm = TRUE),
        q_skew = moments::skewness(val_mmd, na.rm = TRUE),
        q_kurt = moments::kurtosis(val_mmd, na.rm = TRUE),
        q_rbi  = rbi_print(val_mmd),
        .groups = "drop"
    ) %>%
    transmute(
        site_code, water_year,
        agg_code = as.character(month),
        q_mean, q_q01, q_q05, q_q25, q_q50, q_q75, q_q95, q_q99,
        q_cv, q_skew, q_kurt, q_rbi
    )

q_season <- q_good_ok %>%
    mutate(season = season_from_month(month)) %>%
    group_by(site_code, season, water_year) %>%
    summarize(
        q_mean = mean(val_mmd, na.rm = TRUE),
        q_q01  = quantile(val_mmd, probs = 0.01, na.rm = TRUE),
        q_q05  = quantile(val_mmd, probs = 0.05, na.rm = TRUE),
        q_q25  = quantile(val_mmd, probs = 0.25, na.rm = TRUE),
        q_q50  = quantile(val_mmd, probs = 0.50, na.rm = TRUE),
        q_q75  = quantile(val_mmd, probs = 0.75, na.rm = TRUE),
        q_q95  = quantile(val_mmd, probs = 0.95, na.rm = TRUE),
        q_q99  = quantile(val_mmd, probs = 0.99, na.rm = TRUE),
        q_cv   = sd(val_mmd, na.rm = TRUE) / mean(val_mmd, na.rm = TRUE),
        q_skew = moments::skewness(val_mmd, na.rm = TRUE),
        q_kurt = moments::kurtosis(val_mmd, na.rm = TRUE),
        q_rbi  = rbi_print(val_mmd),
        .groups = "drop"
    ) %>%
    transmute(
        site_code, water_year,
        agg_code = season,
        q_mean, q_q01, q_q05, q_q25, q_q50, q_q75, q_q95, q_q99,
        q_cv, q_skew, q_kurt, q_rbi
    )

# Stack annual + monthly + seasonal (do not join -- agg_code differs)
q_metrics_out <- q_metrics_siteyear %>%
    left_join(q_doy,        by = c("site_code", "water_year", "agg_code")) %>%
    left_join(q_high_flows, by = c("site_code", "water_year", "agg_code")) %>%
    bind_rows(q_month) %>%
    bind_rows(q_season) %>%
    distinct()

# ---- A4) climate summaries (annual, seasonal, monthly) ----
message("Computing climate summaries...")

assert_file(PATH_CLIM_FEATHER)

clim_long <- read_feather(PATH_CLIM_FEATHER) %>%
    select(site_code, date, var, val)

assert_has_cols(clim_long, c("site_code", "date", "var", "val"), "climate feather")

clim_long <- clim_long %>%
    filter(var %in% c("temp_median", "precip_median")) %>%
    mutate(
        water_year = wy_from_date(date),
        month      = lubridate::month(date),
        season     = season_from_month(month)
    )

clim_daily <- clim_long %>%
    pivot_wider(
        id_cols    = c(site_code, date, water_year, month, season),
        names_from  = var,
        values_from = val,
        values_fn   = mean
    )

clim_ann <- clim_daily %>%
    group_by(site_code, water_year) %>%
    summarize(
        precip_mean  = mean(precip_median, na.rm = TRUE),
        precip_total = sum(precip_median,  na.rm = TRUE),
        temp_mean    = mean(temp_median,   na.rm = TRUE),
        temp_q25     = quantile(temp_median, 0.25, na.rm = TRUE),
        temp_q75     = quantile(temp_median, 0.75, na.rm = TRUE),
        .groups = "drop"
    ) %>%
    mutate(
        agg_code            = "annual",
        p50_dowy_exceed     = NA_real_,
        ppt_days            = NA_integer_,
        ppt_intensity_ratio = NA_real_
    )

clim_50_doy <- clim_daily %>%
    group_by(site_code, water_year) %>%
    arrange(date) %>%
    mutate(
        p50_sum    = 0.5 * sum(precip_median, na.rm = TRUE),
        p_sum      = cumsum(precip_median),
        p50_exceed = if_else(p_sum > p50_sum, 1L, 0L)
    ) %>%
    ungroup() %>%
    filter(p50_exceed == 1) %>%
    group_by(site_code, water_year) %>%
    slice_head(n = 1) %>%
    mutate(
        p50_dowy_exceed = as.numeric(difftime(
            date,
            as.Date(paste0(water_year - 1L, "-10-01")),
            units = "days"
        ))
    ) %>%
    ungroup() %>%
    select(site_code, water_year, p50_dowy_exceed)

ppt_days_yr <- clim_daily %>%
    drop_na(precip_median) %>%
    filter(precip_median > PPT_DAY_THRESHOLD_MM) %>%
    count(site_code, water_year, name = "ppt_days")

clim_ann <- clim_ann %>%
    left_join(clim_50_doy, by = c("site_code", "water_year"), suffix = c("", "_join")) %>%
    mutate(p50_dowy_exceed = coalesce(p50_dowy_exceed_join, p50_dowy_exceed)) %>%
    select(-p50_dowy_exceed_join) %>%
    left_join(ppt_days_yr, by = c("site_code", "water_year"), suffix = c("", "_join")) %>%
    mutate(ppt_days = coalesce(ppt_days_join, ppt_days)) %>%
    select(-ppt_days_join) %>%
    mutate(
        ppt_intensity_ratio = if_else(
            !is.na(ppt_days) & ppt_days > 0,
            precip_total / ppt_days,
            NA_real_
        )
    )

clim_season <- clim_daily %>%
    group_by(site_code, water_year, season) %>%
    summarize(
        precip_mean  = mean(precip_median, na.rm = TRUE),
        precip_total = sum(precip_median,  na.rm = TRUE),
        temp_mean    = mean(temp_median,   na.rm = TRUE),
        temp_q25     = quantile(temp_median, 0.25, na.rm = TRUE),
        temp_q75     = quantile(temp_median, 0.75, na.rm = TRUE),
        .groups = "drop"
    ) %>%
    transmute(
        site_code, water_year,
        agg_code            = season,
        precip_mean, precip_total, temp_mean, temp_q25, temp_q75,
        p50_dowy_exceed     = NA_real_,
        ppt_days            = NA_integer_,
        ppt_intensity_ratio = NA_real_
    )

clim_month <- clim_daily %>%
    group_by(site_code, water_year, month) %>%
    summarize(
        precip_mean  = mean(precip_median, na.rm = TRUE),
        precip_total = sum(precip_median,  na.rm = TRUE),
        temp_mean    = mean(temp_median,   na.rm = TRUE),
        temp_q25     = quantile(temp_median, 0.25, na.rm = TRUE),
        temp_q75     = quantile(temp_median, 0.75, na.rm = TRUE),
        .groups = "drop"
    ) %>%
    transmute(
        site_code, water_year,
        agg_code            = as.character(month),
        precip_mean, precip_total, temp_mean, temp_q25, temp_q75,
        p50_dowy_exceed     = NA_real_,
        ppt_days            = NA_integer_,
        ppt_intensity_ratio = NA_real_
    )

clim_metrics_out <- bind_rows(clim_ann, clim_season, clim_month) %>%
    distinct()

saveRDS(clim_metrics_out, OUT_CLIM)
message("Saved: ", OUT_CLIM)

# ---- A5) productivity summaries (annual, seasonal, monthly) ----
message("Computing productivity summaries...")

assert_file(PATH_VEG_FEATHER)

p_long <- read_feather(PATH_VEG_FEATHER) %>%
    select(site_code, date, var, val)

assert_has_cols(p_long, c("site_code", "date", "var", "val"), "vegetation feather")

p_long <- p_long %>%
    mutate(
        water_year = wy_from_date(date),
        month      = lubridate::month(date),
        season     = season_from_month(month)
    )

p_ann <- p_long %>%
    group_by(site_code, water_year, var) %>%
    summarize(
        n_obs = sum(!is.na(val)),
        val   = if_else(n_obs >= 20, sum(val, na.rm = TRUE), NA_real_),
        .groups = "drop"
    ) %>%
    select(-n_obs) %>%
    pivot_wider(id_cols = c(site_code, water_year), names_from = var, values_from = val) %>%
    mutate(agg_code = "annual")

p_season <- p_long %>%
    group_by(site_code, water_year, season, var) %>%
    summarize(val = mean(val, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(id_cols = c(site_code, water_year, season), names_from = var, values_from = val) %>%
    transmute(site_code, water_year, agg_code = season, across(-season))

p_month <- p_long %>%
    group_by(site_code, water_year, month, var) %>%
    summarize(val = mean(val, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(id_cols = c(site_code, water_year, month), names_from = var, values_from = val) %>%
    transmute(site_code, water_year, agg_code = as.character(month), across(-month))

p_out <- bind_rows(p_ann, p_season, p_month) %>%
    distinct()

saveRDS(p_out, OUT_PROD)
message("Saved: ", OUT_PROD)

# ---- A6) join discharge + climate + productivity into one siteyear table ----
message("Joining discharge + climate + productivity into siteyear table...")

siteyear <- q_metrics_out %>%
    full_join(clim_metrics_out, by = c("site_code", "water_year", "agg_code")) %>%
    mutate(
        runoff_ratio = q_mean / precip_mean,
        source       = "MS"
    ) %>%
    full_join(p_out, by = c("site_code", "water_year", "agg_code")) %>%
    distinct() %>%
    drop_na(agg_code)

saveRDS(siteyear, OUT_SITEYEAR)
message("Saved: ", OUT_SITEYEAR)

message("\n================ AUDIT: discharge_metrics_siteyear ================")
message("Total rows:       ", nrow(siteyear))
message("Distinct sites:   ", n_distinct(siteyear$site_code))
message("Agg codes present: ", paste(sort(unique(siteyear$agg_code)), collapse = ", "))

ann_check <- siteyear %>%
    filter(agg_code == "annual") %>%
    summarize(
        n              = n(),
        temp_non_na    = sum(!is.na(temp_mean)),
        precip_non_na  = sum(!is.na(precip_mean)),
        pptdays_non_na = sum(!is.na(ppt_days)),
        p50_non_na     = sum(!is.na(p50_dowy_exceed)),
        gpp_non_na     = sum(!is.na(gpp_CONUS_30m_median))
    )

message("Annual rows: ", ann_check$n)
message("  temp_non_na: ",    ann_check$temp_non_na)
message("  precip_non_na: ",  ann_check$precip_non_na)
message("  pptdays_non_na: ", ann_check$pptdays_non_na)
message("  p50_non_na: ",     ann_check$p50_non_na)
message("  gpp_non_na: ",     ann_check$gpp_non_na)

dupe_keys <- siteyear %>%
    count(site_code, water_year, agg_code) %>%
    summarize(max_n = max(n), n_dupe_keys = sum(n > 1))

message("Key uniqueness: max_n = ", dupe_keys$max_n,
        " | n_dupe_keys = ", dupe_keys$n_dupe_keys)

if (dupe_keys$n_dupe_keys > 0) {
    warning("DUPLICATE KEYS DETECTED in siteyear. Investigate before proceeding.")
}

bad_cols <- names(siteyear)[grepl("\\.x$|\\.y$", names(siteyear))]
if (length(bad_cols) > 0) {
    stop("JOIN CORRUPTION: .x/.y columns found: ", paste(bad_cols, collapse = ", "))
}
message("No .x/.y columns detected. Join is clean.")
message("====================================================================\n")

# ---- A7) climate trend CSV (feeds section D of 02_compute_trends_and_master_table.R) ----
message("Building climate trend CSV...")

clim_long_trends <- siteyear %>%
    filter(agg_code == "annual") %>%
    select(site_code, water_year, temp_mean, precip_mean, gpp_CONUS_30m_median) %>%
    pivot_longer(
        cols      = c(temp_mean, precip_mean, gpp_CONUS_30m_median),
        names_to  = "var",
        values_to = "val"
    ) %>%
    filter(!is.na(val)) %>%
    transmute(site_code, var, water_year, val)

cat("\n--- AUDIT: climate trend input ---\n")
clim_long_trends %>%
    summarize(n = n(), n_sites = n_distinct(site_code), n_years = n_distinct(water_year)) %>%
    print()

clim_long_trends %>% count(var) %>% print()

clim_trends <- clim_long_trends %>%
    group_by(site_code, var) %>%
    arrange(water_year) %>%
    summarise(
        start = min(water_year),
        end   = max(water_year),
        n     = n(),
        .tmp  = list({
            fit <- zyp::zyp.sen(val ~ water_year, data = cur_data())
            ci  <- zyp::confint.zyp(fit)
            tibble(
                trend           = fit$coefficients[[2]],
                trend_lower     = ci[2, 1],
                trend_upper     = ci[2, 2],
                intercept       = fit$coefficients[[1]],
                intercept_lower = ci[1, 1],
                intercept_upper = ci[1, 2],
                code = if_else(n >= CLIM_TREND_MIN_YEARS, "good", "under_10")
            )
        }),
        .groups = "drop"
    ) %>%
    tidyr::unnest(.tmp) %>%
    select(site_code, var, start, end, n,
           trend, trend_upper, trend_lower,
           intercept, intercept_upper, intercept_lower,
           code)

readr::write_csv(clim_trends, OUT_CLIM_TREND)
message("Saved: ", OUT_CLIM_TREND)

cat("\n--- AUDIT: climate trend output ---\n")
readr::read_csv(OUT_CLIM_TREND, show_col_types = FALSE) %>%
    count(code, var) %>%
    print(n = Inf)

message("\n===== Section A complete =====\n")

# ############################################################
# SECTION B -- volume-weighted mean chemistry (DOC, pH, spCond, Ca, SO4_S)
# ############################################################
#
# Every analyte below gets the same treatment: pair each day's
# concentration with that day's discharge, then VWM = sum(C*Q)/sum(Q)
# per site per water year. That's the formula in the manuscript Methods,
# applied identically across analytes -- there's no H+ back-transform
# for pH here, because the manuscript doesn't use one.
#
# This replaces a step that used to live in a script called metrics.R.
# That script's DOC and pH blocks turned out to be identical (the pH
# block was a copy of the DOC block that never got changed to actually
# filter to pH), and what it did compute came out in a wide, one-column-
# per-analyte shape rather than the long, single-analyte shape the rest
# of this pipeline expects. Rewritten here from the daily paired data
# directly, in the shape 02_compute_trends_and_master_table.R and the
# figure scripts already assume.

message("Computing VWM chemistry (DOC, pH, spCond, Ca, SO4_S)...")

chem_data <- ms_load_product(
    macrosheds_root = MS_ROOT,
    prodname        = "stream_chemistry",
    warn            = FALSE
) %>%
    filter(ms_interp == 0) %>%
    drop_na(val)

assert_has_cols(chem_data, c("site_code", "date", "var", "val"), "stream_chemistry")

# A handful of sites have more than one same-day measurement, from
# overlapping monitoring programs. Average those down to one value per
# site-var-date before joining to discharge, so a day never ends up
# double-weighted in the VWM sum.
chem_daily <- chem_data %>%
    group_by(site_code, var, date) %>%
    summarize(val = mean(val, na.rm = TRUE), .groups = "drop")

# q_data already has ms_interp == 0 discharge in mm/day with water_year
# assigned, from section A -- reuse it instead of reloading discharge.
# Deliberately q_data here, NOT q_good: q_good has already been narrowed
# to "good" site-years by frequency_check() for the discharge-metrics
# eligibility check earlier in section A, and that's a different
# question than what the manuscript's VWM method asks of discharge. See
# the design rule at the top of this file.
chem_q <- chem_daily %>%
    inner_join(
        q_data %>% select(site_code, date, water_year, val_mmd),
        by = c("site_code", "date")
    ) %>%
    mutate(cq = val * val_mmd) %>%
    drop_na(cq)

vwm_by_analyte <- function(analyte) {
    chem_q %>%
        filter(var == analyte) %>%
        group_by(site_code, water_year) %>%
        summarize(
            annual_vwm_mgL = sum(cq, na.rm = TRUE) / sum(val_mmd, na.rm = TRUE),
            n_obs          = n(),
            .groups = "drop"
        )
}

doc_vwm_annual <- vwm_by_analyte("DOC") %>%
    select(site_code, water_year, annual_vwm_mgL)

ph_vwm_annual <- vwm_by_analyte("pH") %>%
    select(site_code, water_year, annual_vwm_mgL)

# spCond, Ca, and SO4_S stay long-format (one file, a var column) --
# that's what section C and the case-study figure script both expect.
chem_vwm_annual <- map_dfr(c("spCond", "Ca", "SO4_S"), function(v) {
    vwm_by_analyte(v) %>%
        transmute(site_code, water_year, var = v, annual_vwm = annual_vwm_mgL)
})

saveRDS(doc_vwm_annual,  here("data_working", "DOC_VWM_annual.rds"))
saveRDS(ph_vwm_annual,   here("data_working", "pH_VWM_annual.rds"))
saveRDS(chem_vwm_annual, here("data_working", "chem_VWM_annual.rds"))

cat("\n--- AUDIT: VWM chemistry ---\n")
cat("DOC: ", n_distinct(doc_vwm_annual$site_code), "sites,", nrow(doc_vwm_annual), "site-years\n")
cat("pH:  ", n_distinct(ph_vwm_annual$site_code), "sites,", nrow(ph_vwm_annual), "site-years\n")
chem_vwm_annual %>% count(var) %>% print()

message("\n===== Section B complete =====\n")

# ############################################################
# SECTION C -- canonical annual VWM tables per analyte
# ############################################################
# These are the direct inputs to the trend engine
# (02_compute_trends_and_master_table.R). Output schema, every file:
#   site_code (character), water_year (integer), value (double), analyte (character)

doc_dat <- doc_vwm_annual
assert_has_cols(doc_dat, c("site_code", "water_year", "annual_vwm_mgL"), "doc_vwm_annual")

doc_annual <- doc_dat %>%
    transmute(
        site_code  = as.character(site_code),
        water_year = as.integer(water_year),
        value      = as.double(annual_vwm_mgL),
        analyte    = "DOC"
    ) %>%
    distinct(site_code, water_year, .keep_all = TRUE) %>%
    arrange(site_code, water_year)

audit_annual(doc_annual, "DOC")
saveRDS(doc_annual, file.path(DIR_ANNUAL, "DOC_annual.rds"))
cat("Saved: DOC_annual.rds\n")

ph_dat <- ph_vwm_annual
assert_has_cols(ph_dat, c("site_code", "water_year", "annual_vwm_mgL"), "ph_vwm_annual")

ph_annual <- ph_dat %>%
    transmute(
        site_code  = as.character(site_code),
        water_year = as.integer(water_year),
        value      = as.double(annual_vwm_mgL),
        analyte    = "pH"
    ) %>%
    distinct(site_code, water_year, .keep_all = TRUE) %>%
    arrange(site_code, water_year)

audit_annual(ph_annual, "pH")
saveRDS(ph_annual, file.path(DIR_ANNUAL, "pH_annual.rds"))
cat("Saved: pH_annual.rds\n")

chem_dat <- chem_vwm_annual
assert_has_cols(chem_dat, c("site_code", "water_year", "var", "annual_vwm"), "chem_vwm_annual")

spcond_annual <- chem_dat %>%
    filter(var == "spCond") %>%
    transmute(
        site_code  = as.character(site_code),
        water_year = as.integer(water_year),
        value      = as.double(annual_vwm),
        analyte    = "spCond"
    ) %>%
    distinct(site_code, water_year, .keep_all = TRUE) %>%
    arrange(site_code, water_year)

# ------------------------------------------------------------------
# Known data issue -- Santee Experimental Forest (WS77/78/79/80), 2010-2018
#
# spCond values for these site-years are ~880-1000x
# too low (mS/cm vs uS/cm unit mixup). WS80 is the only Santee site with
# pre-2010 data, and its 1977-1981 mean (50.4 uS/cm) is physically normal;
# its own 2014-2018 mean (0.081 uS/cm) is not. Rescaling all four sites'
# 2010-2018 values by 1000x brings them into the same 40-65 uS/cm range as
# WS80's pre-1982 record, consistent with a unit mixup confined to this
# site x era block rather than a real ionic-strength shift. None of these
# sites are spCond trend-eligible regardless (all four:
# trend_reason == "no_qualifying_window"), so this only affects
# descriptive/display values, not any published slope.
#
# This correction is applied here, at the annual-table level, rather than
# in section B above where chem_VWM_annual is actually built, because it's
# not yet confirmed whether the mixup originates in MacroSheds' raw Santee
# ingestion (upstream of anything in this script) or somewhere in the old
# VWM computation this section B replaced. If it turns out to be the
# latter and section B's fresh computation no longer reproduces it, this
# block will start correcting already-correct values -- so check that
# before deleting it, don't just delete it on the assumption it's fixed.
# ------------------------------------------------------------------
SANTEE_SPCOND_BUG_SITES <- c("WS77", "WS78", "WS79", "WS80")
SANTEE_SPCOND_BUG_YEARS <- 2010:2018

n_affected <- spcond_annual %>%
    filter(site_code %in% SANTEE_SPCOND_BUG_SITES,
           water_year %in% SANTEE_SPCOND_BUG_YEARS) %>%
    nrow()

spcond_annual <- spcond_annual %>%
    mutate(value = if_else(
        site_code %in% SANTEE_SPCOND_BUG_SITES & water_year %in% SANTEE_SPCOND_BUG_YEARS,
        value * 1000,
        value
    ))

cat(sprintf("Applied Santee spCond x1000 unit correction to %d site-year rows (%s, %d-%d)\n",
            n_affected,
            paste(SANTEE_SPCOND_BUG_SITES, collapse = "/"),
            min(SANTEE_SPCOND_BUG_YEARS), max(SANTEE_SPCOND_BUG_YEARS)))

audit_annual(spcond_annual, "spCond")
saveRDS(spcond_annual, file.path(DIR_ANNUAL, "spCond_annual.rds"))
cat("Saved: spCond_annual.rds\n")

ca_annual <- chem_dat %>%
    filter(var == "Ca") %>%
    transmute(
        site_code  = as.character(site_code),
        water_year = as.integer(water_year),
        value      = as.double(annual_vwm),
        analyte    = "Ca"
    ) %>%
    distinct(site_code, water_year, .keep_all = TRUE) %>%
    arrange(site_code, water_year)

audit_annual(ca_annual, "Ca")
saveRDS(ca_annual, file.path(DIR_ANNUAL, "Ca_annual.rds"))
cat("Saved: Ca_annual.rds\n")

so4s_annual <- chem_dat %>%
    filter(var == "SO4_S") %>%
    transmute(
        site_code  = as.character(site_code),
        water_year = as.integer(water_year),
        value      = as.double(annual_vwm),
        analyte    = "SO4_S"
    ) %>%
    distinct(site_code, water_year, .keep_all = TRUE) %>%
    arrange(site_code, water_year)

audit_annual(so4s_annual, "SO4_S")
saveRDS(so4s_annual, file.path(DIR_ANNUAL, "SO4_S_annual.rds"))
cat("Saved: SO4_S_annual.rds\n")

# Atmospheric deposition annual tables (loop over vars). The climate
# feather keys these by $year rather than $date -- there's no daily
# date to derive a water year from for an annual flux estimate, so we
# use $year directly as water_year. Both SO4_flux_mean and H_flux_mean
# come out of the same loop.
assert_file(PATH_CLIM_FEATHER)
clim_raw <- read_feather(PATH_CLIM_FEATHER)
assert_has_cols(clim_raw, c("site_code", "var", "year", "val"), "spatial_timeseries_climate.feather")

for (dep_var in ATM_DEP_VARS) {

    if (!(dep_var %in% unique(clim_raw$var))) {
        stop(
            sprintf(
                "Atmospheric deposition variable '%s' not found in clim_raw$var.\nAvailable vars (first 30): %s",
                dep_var,
                paste(head(sort(unique(clim_raw$var)), 30), collapse = ", ")
            ),
            call. = FALSE
        )
    }

    analyte_name <- paste0("atm_dep_", dep_var)

    atm_dep <- clim_raw %>%
        filter(var == dep_var) %>%
        transmute(
            site_code  = as.character(site_code),
            water_year = as.integer(year),
            value      = as.double(val),
            analyte    = analyte_name
        ) %>%
        filter(!is.na(water_year)) %>%
        group_by(site_code, water_year, analyte) %>%
        summarize(value = mean(value, na.rm = TRUE), .groups = "drop") %>%
        distinct(site_code, water_year, .keep_all = TRUE) %>%
        arrange(site_code, water_year)

    out_file <- file.path(DIR_ANNUAL, paste0(analyte_name, "_annual.rds"))
    audit_annual(atm_dep, analyte_name)
    saveRDS(atm_dep, out_file)
    cat("Saved:", basename(out_file), "\n")
}

message("\n===== Section C complete -- annual tables saved to: ", DIR_ANNUAL, " =====\n")

# ############################################################
# SECTION D -- annual discharge-metric tables
# ############################################################
# q_mean, runoff_ratio, q_rbi, and q_cv, pulled straight from the annual
# rows of siteyear (built in section A -- no need to re-read it from
# disk). Quality filtering was already applied in section A
# (ms_interp == 0, >= 300 daily values per site-year); the trend engine
# in 02_compute_trends_and_master_table.R handles eligibility from here.

siteyear_annual <- siteyear %>%
    filter(agg_code == "annual")

Q_VARS <- c(
    q_mean       = "q_mean",
    runoff_ratio = "runoff_ratio",
    q_rbi        = "q_rbi",
    q_cv         = "q_cv"
)

for (col in names(Q_VARS)) {

    analyte_name <- Q_VARS[[col]]
    out_path     <- file.path(DIR_ANNUAL, paste0(analyte_name, "_annual.rds"))

    df <- siteyear_annual %>%
        filter(!is.na(.data[[col]])) %>%
        transmute(
            site_code  = as.character(site_code),
            water_year = as.integer(water_year),
            value      = as.double(.data[[col]]),
            analyte    = analyte_name
        ) %>%
        distinct(site_code, water_year, .keep_all = TRUE) %>%
        arrange(site_code, water_year)

    cat("\n--- AUDIT:", analyte_name, "---\n")
    cat("Sites:           ", n_distinct(df$site_code), "\n")
    cat("Site-years:      ", nrow(df), "\n")
    cat("Water year range:", min(df$water_year), "-", max(df$water_year), "\n")

    df %>%
        group_by(site_code) %>%
        summarize(n_yrs = n(), .groups = "drop") %>%
        summarize(
            min_n  = min(n_yrs),
            med_n  = median(n_yrs),
            max_n  = max(n_yrs),
            n_ge10 = sum(n_yrs >= 10)
        ) %>%
        print()

    saveRDS(df, out_path)
    cat("Saved:", out_path, "\n")
}

message("\n===== Section D complete =====\n")

# ############################################################
# SECTION E -- static watershed attribute table
# ############################################################
# Pulls watershed attributes for every MacroSheds CONUS upland site
# directly from the raw spatial feather files, into one wide table
# (one row per site) ready to join onto the trend classification table.
# CONUS filter mirrors the one used in the biplot figure script.

excluded_tz <- c("Antarctica/McMurdo", "Europe/Stockholm", "America/Puerto_Rico")

conus_sites <- site_data %>%
    filter(!timezone_olson %in% excluded_tz) %>%
    pull(site_code)

cat("CONUS upland sites:", length(conus_sites), "\n")

FEATHER_DIR <- here("data_raw", "ms", "v2", "v1")

# Reads a spatial feather, prints what variables are actually in it, and
# filters to CONUS. If the feather's variable names have shifted between
# MacroSheds versions, the printed list is where you'd notice.
read_spatial <- function(fname, vars_keep) {
    path <- file.path(FEATHER_DIR, fname)
    if (!file.exists(path)) {
        warning("File not found, skipping: ", fname)
        return(NULL)
    }
    df <- read_feather(path)
    cat("\n---", fname, "---\n")
    cat("Available vars:", paste(sort(unique(df$var)), collapse = ", "), "\n")

    missing_vars <- setdiff(vars_keep, unique(df$var))
    if (length(missing_vars) > 0)
        warning("Variables not found in ", fname, ": ",
                paste(missing_vars, collapse = ", "))

    df %>%
        filter(site_code %in% conus_sites,
               var %in% vars_keep)
}

# Spatial timeseries are sometimes repeated across dates -- collapse to
# one value per site.
site_mean <- function(df, prefix = "") {
    if (is.null(df) || nrow(df) == 0) return(NULL)
    wide <- df %>%
        group_by(site_code, var) %>%
        summarize(val = mean(val, na.rm = TRUE), .groups = "drop") %>%
        pivot_wider(names_from = var, values_from = val)
    if (nchar(prefix) > 0) {
        wide <- wide %>%
            rename_with(~ paste0(prefix, .x), -site_code)
    }
    wide
}

VARS_SOIL <- c(
    "soil_org", "soil_clay", "soil_ph", "soil_cat_exchange_7", "soil_thickness",
    "geo_CaO_mean", "geo_MgO_mean", "geo_Na2O_mean", "geo_K2O_mean"
)
soil_wide <- read_spatial("spatial_timeseries_parentmaterial.feather", VARS_SOIL) %>%
    site_mean()

VARS_CLIM_ATTR <- c("temp_median", "precip_median", "snow_depth_mean", "swe_mean", "et_ref_median")
clim_wide <- read_spatial("spatial_timeseries_climate.feather", VARS_CLIM_ATTR) %>%
    site_mean()

VARS_LC <- c(
    "nlcd_forest_dec", "nlcd_forest_evr", "nlcd_forest_mix",
    "nlcd_wetland_herb", "nlcd_wetland_wood",
    "nlcd_dev_hi", "nlcd_dev_low", "nlcd_dev_med", "nlcd_dev_open",
    "nlcd_crop", "nlcd_pasture",
    "nlcd_shrub", "nlcd_grass"
)
lc_wide <- read_spatial("spatial_timeseries_landcover.feather", VARS_LC) %>%
    site_mean() %>%
    mutate(
        forest_perc    = rowSums(across(any_of(c("nlcd_forest_dec", "nlcd_forest_evr", "nlcd_forest_mix"))), na.rm = TRUE),
        wetland_perc   = rowSums(across(any_of(c("nlcd_wetland_herb", "nlcd_wetland_wood"))), na.rm = TRUE),
        developed_perc = rowSums(across(any_of(c("nlcd_dev_hi", "nlcd_dev_low", "nlcd_dev_med", "nlcd_dev_open"))), na.rm = TRUE),
        ag_perc        = rowSums(across(any_of(c("nlcd_crop", "nlcd_pasture"))), na.rm = TRUE),
        shrub_perc     = if_else(!is.na(nlcd_shrub), nlcd_shrub, NA_real_),
        grass_perc     = if_else(!is.na(nlcd_grass), nlcd_grass, NA_real_)
    ) %>%
    select(site_code, forest_perc, wetland_perc, developed_perc, ag_perc, shrub_perc, grass_perc)

VARS_TERRAIN <- c("elev_mean", "elev_max", "slope_mean", "aspect_mean")
terrain_wide <- read_spatial("spatial_timeseries_terrain.feather", VARS_TERRAIN) %>%
    site_mean()

VARS_VEG <- c("gpp_CONUS_30m_median", "ndvi_median", "evi_median", "lai_median", "tree_cover_median")
veg_wide <- read_spatial("spatial_timeseries_vegetation.feather", VARS_VEG) %>%
    site_mean()

attrs_all <- list(soil_wide, clim_wide, lc_wide, terrain_wide, veg_wide)
attrs_all <- attrs_all[!sapply(attrs_all, is.null)]

site_attrs <- reduce(attrs_all, full_join, by = "site_code")

cat("\n\n=== Final attribute table ===\n")
cat("Sites:", nrow(site_attrs), "\n")
cat("Columns:", ncol(site_attrs), "\n")
glimpse(site_attrs)

# Rename raw feather var names to the clean names the comparison/figure
# scripts expect.
site_attrs <- site_attrs %>%
    rename_with(~ case_when(
        .x == "soil_org"            ~ "soilC_mean",
        .x == "soil_clay"           ~ "soil_clay_mean",
        .x == "soil_ph"             ~ "soil_pH_mean",
        .x == "soil_cat_exchange_7" ~ "soil_CEC_mean",
        .x == "geo_CaO_mean"        ~ "CaO_mean",
        .x == "temp_median"         ~ "temp_mean",
        .x == "precip_median"       ~ "ppt_mean",
        .x == "forest"              ~ "forest_perc",
        .x == "wetland"             ~ "wetland_perc",
        .x == "developed"           ~ "developed_perc",
        .x == "gpp_CONUS_30m_median" ~ "gpp_mean",
        .x == "ndvi_median"         ~ "ndvi_mean",
        TRUE                        ~ .x
    ))

out_path <- here("data_working", "site_attributes_full.rds")
saveRDS(site_attrs, out_path)
cat("\nSaved:", out_path, "\n")

cat("\n=== Attribute coverage (n non-NA) ===\n")
site_attrs %>%
    summarize(across(-site_code, ~ sum(!is.na(.)))) %>%
    pivot_longer(everything(), names_to = "variable", values_to = "n_nonNA") %>%
    arrange(n_nonNA) %>%
    print(n = 50)

message("\n===== Section E complete -- all of 01_build_analysis_tables.R done =====\n")
