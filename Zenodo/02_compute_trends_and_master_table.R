# ============================================================
# 02_compute_trends_and_master_table.R
#
# Two things that naturally run back to back:
#   A) Theil-Sen trend slopes for every analyte at every site
#   B) the master one-row-per-site table (trend metadata for every
#      analyte, joined together) that the figure scripts read from
#
# Reads the annual tables built by 01_build_analysis_tables.R.
#
# OUTPUTS
#   data_working/trends/*_trends.rds        (one file per analyte)
#   data_working/plot_data/trajectory_biplot_table.rds
#
# TREND METHOD
#   For each site, reduce_to_best_range searches all sub-windows of the
#   site's observed years and keeps the longest one where missingness
#   stays under MAX_MISSING_FRAC. That's a real search, not just "use
#   the whole record" -- it recovers sites that have gaps at the start
#   or end of their record but would otherwise qualify, without ever
#   dropping a site a simpler whole-record rule would have kept.
#   Sites that still can't produce a qualifying window get
#   trend_reason = "no_qualifying_window" rather than being silently
#   excluded.
#
#   Slopes come from zyp.sen(), with confint.zyp() for the 95% CI.
#   Significance is CI-based (lower bound > 0 = sig_positive, upper
#   bound < 0 = sig_negative, CI spans zero = non_sig) -- not a
#   Mann-Kendall p-value. Same method for every analyte in this file.
#
# MASTER TABLE
#   Anchor rule: a site is kept if it has any DOC or pH data at all,
#   trend-eligible or not (trend_reason != "all_missing"). Every other
#   analyte's trend metadata gets left-joined onto that anchor set
#   regardless of its own trend_reason, so a site missing spCond, say,
#   still shows up with NAs in the spCond_* columns rather than getting
#   dropped from the table entirely. One row per site_code, columns
#   named {analyte}_{field} (q_mean_slope_sen, DOC_ci_lower, etc.).
# ============================================================

rm(list = ls())

suppressPackageStartupMessages({
    library(here)
    library(tidyverse)
    library(zyp)
})

source(here("src", "setup.R"))

# ============================================================
# shared config
# ============================================================
MIN_YEARS        <- 10     # minimum observed years within a qualifying window
MAX_MISSING_FRAC <- 0.40   # maximum fraction of gap years allowed in the window

DIR_ANNUAL <- here("data_working", "annual")
DIR_TRENDS <- here("data_working", "trends")
DIR_PLOT   <- here("data_working", "plot_data")
dir.create(DIR_TRENDS, recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_PLOT,   recursive = TRUE, showWarnings = FALSE)

# Analyte name -> annual file. Keys become the analyte label in the
# trend tables and in the master table's column prefixes. File names
# have to match exactly what 01_build_analysis_tables.R writes.
ANNUAL_FILES <- c(
    DOC                   = file.path(DIR_ANNUAL, "DOC_annual.rds"),
    pH                    = file.path(DIR_ANNUAL, "pH_annual.rds"),
    spCond                = file.path(DIR_ANNUAL, "spCond_annual.rds"),
    atm_dep_SO4_flux_mean = file.path(DIR_ANNUAL, "atm_dep_SO4_flux_mean_annual.rds"),
    atm_dep_H_flux_mean   = file.path(DIR_ANNUAL, "atm_dep_H_flux_mean_annual.rds"),
    Ca                    = file.path(DIR_ANNUAL, "Ca_annual.rds"),
    SO4_S                 = file.path(DIR_ANNUAL, "SO4_S_annual.rds"),
    q_mean                = file.path(DIR_ANNUAL, "q_mean_annual.rds"),
    runoff_ratio          = file.path(DIR_ANNUAL, "runoff_ratio_annual.rds"),
    q_rbi                 = file.path(DIR_ANNUAL, "q_rbi_annual.rds"),
    q_cv                  = file.path(DIR_ANNUAL, "q_cv_annual.rds")
)
# Dropped from this list: an "Si" entry (dissolved silica) that pointed at
# an annual file nothing in this pipeline ever builds. It isn't used by
# any figure, table, or stats script, and doesn't appear in the
# manuscript -- looks like the start of an analysis that never got
# finished, not a real dependency. If silica trends turn out to matter
# later, this is where a Si_annual.rds entry would go back in.

PATH_CLIM_TRENDS <- here("data_working", "trends", "full_prism_climate.csv")

# ============================================================
# shared helpers
# ============================================================
assert_file <- function(path) {
    if (!file.exists(path)) stop("Missing required file: ", path, call. = FALSE)
    invisible(TRUE)
}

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

count_non_na <- function(x) sum(!is.na(x))

# ############################################################
# SECTION A -- trend engine
# ############################################################

# For a vector of observed water years: try every sub-window [s, e] and
# keep the longest one where missingness stays under MAX_MISSING_FRAC
# (ties go to the earliest start). Exhaustive O(n^2), which is fine at
# MacroSheds' scale (a few hundred sites, at most ~50-year records).
find_best_range <- function(water_years,
                            max_missing = MAX_MISSING_FRAC,
                            min_years   = MIN_YEARS) {

    yrs <- sort(unique(water_years))

    if (length(yrs) < min_years) {
        return(tibble(
            best_start        = NA_integer_,
            best_end          = NA_integer_,
            best_span         = NA_integer_,
            best_n_obs        = length(yrs),
            best_missing_frac = NA_real_,
            best_range_found  = FALSE
        ))
    }

    all_yrs    <- seq(min(yrs), max(yrs))
    is_present <- all_yrs %in% yrs
    n          <- length(all_yrs)

    best_start  <- NA_integer_
    best_end    <- NA_integer_
    longest_len <- 0L

    for (s in seq_len(n)) {
        for (e in s:n) {
            sub      <- is_present[s:e]
            tot      <- length(sub)
            miss_pct <- sum(!sub) / tot

            if (miss_pct <= max_missing && tot > longest_len) {
                longest_len <- tot
                best_start  <- all_yrs[s]
                best_end    <- all_yrs[e]
            }
        }
    }

    if (is.na(best_start)) {
        return(tibble(
            best_start        = NA_integer_,
            best_end          = NA_integer_,
            best_span         = NA_integer_,
            best_n_obs        = length(yrs),
            best_missing_frac = NA_real_,
            best_range_found  = FALSE
        ))
    }

    obs_in_best  <- sum(yrs >= best_start & yrs <= best_end)
    span         <- best_end - best_start + 1L
    miss_in_best <- 1 - obs_in_best / span

    tibble(
        best_start        = best_start,
        best_end          = best_end,
        best_span         = span,
        best_n_obs        = obs_in_best,
        best_missing_frac = miss_in_best,
        best_range_found  = TRUE
    )
}

# Given one site's annual data (water_year, value): find its best window,
# check it clears MIN_YEARS, fit zyp.sen + confint.zyp, and classify.
compute_trend_for_site <- function(df_site, analyte_name) {

    dat <- df_site %>%
        filter(!is.na(value)) %>%
        distinct(water_year, .keep_all = TRUE) %>%
        arrange(water_year)

    n_obs <- nrow(dat)

    if (n_obs == 0) {
        return(tibble(
            analyte        = analyte_name,
            window_start   = NA_integer_,
            window_end     = NA_integer_,
            n_obs_years    = 0L,
            n_window_years = NA_integer_,
            missing_frac   = NA_real_,
            slope_sen      = NA_real_,
            ci_lower       = NA_real_,
            ci_upper       = NA_real_,
            trend_class    = "insufficient_data",
            trend_reason   = "all_missing"
        ))
    }

    best <- find_best_range(dat$water_year)

    if (!best$best_range_found || best$best_n_obs < MIN_YEARS) {
        return(tibble(
            analyte        = analyte_name,
            window_start   = best$best_start,
            window_end     = best$best_end,
            n_obs_years    = best$best_n_obs,
            n_window_years = best$best_span,
            missing_frac   = best$best_missing_frac,
            slope_sen      = NA_real_,
            ci_lower       = NA_real_,
            ci_upper       = NA_real_,
            trend_class    = "insufficient_data",
            trend_reason   = "no_qualifying_window"
        ))
    }

    dat_win <- dat %>%
        filter(water_year >= best$best_start, water_year <= best$best_end)

    tryCatch({
        fit <- zyp.sen(value ~ water_year, dat_win)
        ci  <- confint.zyp(fit)

        slope <- unname(fit$coefficients[2])
        ci_l  <- ci[2, 1]
        ci_u  <- ci[2, 2]

        if (is.na(slope) || is.na(ci_l) || is.na(ci_u)) {
            return(tibble(
                analyte        = analyte_name,
                window_start   = best$best_start,
                window_end     = best$best_end,
                n_obs_years    = best$best_n_obs,
                n_window_years = best$best_span,
                missing_frac   = best$best_missing_frac,
                slope_sen      = slope,
                ci_lower       = ci_l,
                ci_upper       = ci_u,
                trend_class    = "insufficient_data",
                trend_reason   = "fit_returned_NA"
            ))
        }

        cls <- case_when(
            ci_l > 0 ~ "sig_positive",
            ci_u < 0 ~ "sig_negative",
            TRUE     ~ "non_sig"
        )

        tibble(
            analyte        = analyte_name,
            window_start   = best$best_start,
            window_end     = best$best_end,
            n_obs_years    = best$best_n_obs,
            n_window_years = best$best_span,
            missing_frac   = best$best_missing_frac,
            slope_sen      = slope,
            ci_lower       = ci_l,
            ci_upper       = ci_u,
            trend_class    = cls,
            trend_reason   = "ok"
        )

    }, error = function(e) {
        tibble(
            analyte        = analyte_name,
            window_start   = best$best_start,
            window_end     = best$best_end,
            n_obs_years    = best$best_n_obs,
            n_window_years = best$best_span,
            missing_frac   = best$best_missing_frac,
            slope_sen      = NA_real_,
            ci_lower       = NA_real_,
            ci_upper       = NA_real_,
            trend_class    = "insufficient_data",
            trend_reason   = "fit_failed"
        )
    })
}

compute_trend_table <- function(annual_tbl, analyte_name) {
    assert_has_cols(
        annual_tbl,
        c("site_code", "water_year", "value", "analyte"),
        paste0("annual_", analyte_name)
    )

    annual_tbl %>%
        transmute(
            site_code  = as.character(site_code),
            water_year = as.integer(water_year),
            value      = as.double(value)
        ) %>%
        group_by(site_code) %>%
        group_modify(~ compute_trend_for_site(.x, analyte_name)) %>%
        ungroup() %>%
        mutate(
            trend_class = factor(
                trend_class,
                levels = c("sig_positive", "sig_negative", "non_sig", "insufficient_data")
            ),
            trend_reason = as.character(trend_reason)
        ) %>%
        arrange(site_code)
}

# Prints the count breakdown at each filtering stage: all sites -> any
# data -> >= MIN_YEARS -> eligible (trend_reason == "ok") -> sig_positive
# / sig_negative / non_sig among the eligible ones.
audit_trends <- function(tr, analyte_name) {
    stopifnot(all(c(
        "site_code", "analyte", "trend_class", "trend_reason",
        "n_obs_years", "n_window_years", "missing_frac"
    ) %in% names(tr)))

    n_total    <- nrow(tr)
    n_any_data <- tr %>% filter(trend_reason != "all_missing") %>% nrow()
    n_ge10     <- tr %>% filter(trend_reason != "all_missing", n_obs_years >= MIN_YEARS) %>% nrow()
    n_eligible <- tr %>% filter(trend_reason == "ok") %>% nrow()

    elig  <- tr %>% filter(trend_reason == "ok")
    n_pos <- elig %>% filter(trend_class == "sig_positive") %>% nrow()
    n_neg <- elig %>% filter(trend_class == "sig_negative") %>% nrow()
    n_ns  <- elig %>% filter(trend_class == "non_sig")      %>% nrow()
    n_ins <- tr   %>% filter(trend_reason != "ok")          %>% nrow()

    cat("\n================ TREND TABLE AUDIT ================\n")
    cat("analyte         :", analyte_name, "\n")
    cat("MIN_YEARS       =", MIN_YEARS, " | MAX_MISSING_FRAC =", MAX_MISSING_FRAC, "\n")
    cat("Window method   : reduce_to_best_range (longest qualifying sub-window)\n")
    cat("Significance    : zyp.sen CI excludes zero (NOT Mann-Kendall p-value)\n")
    cat("----------------------------------------------------\n")
    cat("sites total (rows in trend table)          :", n_total, "\n")
    cat("sites with any data (>= 1 observed year)   :", n_any_data, "\n")
    cat("sites with >= 10 observed years (any window):", n_ge10, "\n")
    cat("sites eligible (trend_reason == 'ok')      :", n_eligible, "\n")
    cat("  sig_positive  :", n_pos, "\n")
    cat("  sig_negative  :", n_neg, "\n")
    cat("  non_sig       :", n_ns,  "\n")
    cat("sites not eligible                         :", n_ins, "\n")
    cat("checks:\n")
    cat("  pos + neg + ns == eligible?", (n_pos + n_neg + n_ns) == n_eligible, "\n")
    cat("  eligible + ineligible == total?", (n_eligible + n_ins) == n_total, "\n")
    cat("trend_reason breakdown:\n")
    print(tr %>% count(trend_reason, sort = TRUE))
    cat("====================================================\n")
}

cat("\n===== TREND ENGINE PARAMETERS =====\n")
cat("MIN_YEARS        =", MIN_YEARS, "\n")
cat("MAX_MISSING_FRAC =", MAX_MISSING_FRAC, "\n")
cat("Window method    : reduce_to_best_range\n")
cat("Significance     : zyp.sen CI excludes zero\n")
cat("====================================\n\n")

trend_tables <- list()

for (nm in names(ANNUAL_FILES)) {
    path <- ANNUAL_FILES[[nm]]

    if (!file.exists(path)) {
        stop(
            paste0(
                "Missing annual file: ", path, "\n",
                "Run 01_build_analysis_tables.R first."
            ),
            call. = FALSE
        )
    }

    cat("\nProcessing analyte:", nm, "\n")
    annual_tbl <- readRDS(path)

    tr <- compute_trend_table(annual_tbl, nm)
    audit_trends(tr, nm)

    out_path <- file.path(DIR_TRENDS, paste0(nm, "_trends.rds"))
    saveRDS(tr, out_path)
    cat("Saved:", out_path, "\n")

    trend_tables[[nm]] <- tr
}

message("\n===== Section A complete -- all trend tables saved to: ", DIR_TRENDS, " =====\n")

# ############################################################
# SECTION B -- master biplot table
# ############################################################
# One row per site, trend metadata from every analyte joined on.
# Reads the trend tables straight out of trend_tables (section A, still
# in memory) rather than back off disk.

assert_file(PATH_CLIM_TRENDS)
clim_trends <- readr::read_csv(PATH_CLIM_TRENDS, show_col_types = FALSE)

DOC_T    <- trend_tables[["DOC"]]
PH_T     <- trend_tables[["pH"]]
SPCOND_T <- trend_tables[["spCond"]]
DEP_T    <- trend_tables[["atm_dep_SO4_flux_mean"]]
QMEAN_T  <- trend_tables[["q_mean"]]
RR_T     <- trend_tables[["runoff_ratio"]]
RBI_T    <- trend_tables[["q_rbi"]]
QCV_T    <- trend_tables[["q_cv"]]
CA_T     <- trend_tables[["Ca"]]
SO4_T    <- trend_tables[["SO4_S"]]

cat("\n--- AUDIT: input site counts ---\n")
cat("DOC trend table      :", nrow(DOC_T),    "sites\n")
cat("pH trend table       :", nrow(PH_T),     "sites\n")
cat("spCond trend table   :", nrow(SPCOND_T), "sites\n")
cat("SO4 dep trend table  :", nrow(DEP_T),    "sites\n")
cat("q_mean trend table   :", nrow(QMEAN_T),  "sites\n")
cat("runoff_ratio table   :", nrow(RR_T),     "sites\n")
cat("q_rbi trend table    :", nrow(RBI_T),    "sites\n")
cat("q_cv trend table     :", nrow(QCV_T),    "sites\n")
cat("Ca trend table       :", nrow(CA_T),     "sites\n")
cat("SO4_S trend table    :", nrow(SO4_T),    "sites\n")
cat("Climate trend rows   :", nrow(clim_trends), "\n")

assert_has_cols(clim_trends, c("site_code", "var", "trend"), "full_prism_climate.csv")

clim_wide <- clim_trends %>%
    transmute(
        site_code = as.character(site_code),
        var       = as.character(var),
        trend     = as.double(trend)
    ) %>%
    pivot_wider(names_from = var, values_from = trend)

needed_vars  <- c("temp_mean", "precip_mean", "gpp_CONUS_30m_median")
missing_vars <- setdiff(needed_vars, names(clim_wide))
if (length(missing_vars) > 0) {
    stop("Climate trend table missing required variables: ",
         paste(missing_vars, collapse = ", "), call. = FALSE)
}

drivers <- clim_wide %>%
    transmute(
        site_code,
        temp_trend         = temp_mean,
        precip_trend       = precip_mean,
        productivity_trend = gpp_CONUS_30m_median
    ) %>%
    distinct(site_code, .keep_all = TRUE)

req_cols <- c("site_code", "analyte", "window_start", "window_end",
              "n_obs_years", "n_window_years", "missing_frac",
              "slope_sen", "ci_lower", "ci_upper",
              "trend_class", "trend_reason")

for (nm in c("DOC_T", "PH_T", "SPCOND_T", "DEP_T",
             "QMEAN_T", "RR_T", "RBI_T", "QCV_T",
             "CA_T", "SO4_T")) {
    assert_has_cols(get(nm), req_cols, nm)
}

# Builds a standard metadata block from a trend table. prefix becomes
# the column-name prefix in the master table (e.g. "q_mean" ->
# q_mean_slope_sen, q_mean_trend_class, ...).
make_meta_block <- function(tbl, prefix) {
    tbl %>%
        transmute(
            site_code                              = as.character(site_code),
            "{prefix}_trend_class"   := as.character(trend_class),
            "{prefix}_trend_reason"  := as.character(trend_reason),
            "{prefix}_slope_sen"     := as.double(slope_sen),
            "{prefix}_ci_lower"      := as.double(ci_lower),
            "{prefix}_ci_upper"      := as.double(ci_upper),
            "{prefix}_n_obs_years"   := as.integer(n_obs_years),
            "{prefix}_n_window_years":= as.integer(n_window_years),
            "{prefix}_missing_frac"  := as.double(missing_frac),
            "{prefix}_window_start"  := as.integer(window_start),
            "{prefix}_window_end"    := as.integer(window_end)
        ) %>%
        distinct(site_code, .keep_all = TRUE)
}

spcond_meta <- make_meta_block(SPCOND_T, "spCond")
dep_meta    <- make_meta_block(DEP_T,    "atm_dep_SO4")
doc_meta    <- make_meta_block(DOC_T,    "DOC")
ph_meta     <- make_meta_block(PH_T,     "pH")
qmean_meta  <- make_meta_block(QMEAN_T,  "q_mean")
rr_meta     <- make_meta_block(RR_T,     "runoff_ratio")
rbi_meta    <- make_meta_block(RBI_T,    "q_rbi")
qcv_meta    <- make_meta_block(QCV_T,    "q_cv")
ca_meta     <- make_meta_block(CA_T,     "Ca")
so4_meta    <- make_meta_block(SO4_T,    "SO4_S")

# Anchor set: any site with DOC or pH data at all, trend-eligible or not.
sites_keep <- bind_rows(
    DOC_T %>% filter(trend_reason != "all_missing") %>%
        transmute(site_code = as.character(site_code)),
    PH_T  %>% filter(trend_reason != "all_missing") %>%
        transmute(site_code = as.character(site_code))
) %>%
    distinct(site_code)

cat("\n--- AUDIT: anchor site set ---\n")
cat("Sites with any DOC or pH data:", nrow(sites_keep), "\n")

master <- sites_keep %>%
    left_join(drivers,     by = "site_code") %>%
    left_join(dep_meta,    by = "site_code") %>%
    left_join(spcond_meta, by = "site_code") %>%
    left_join(doc_meta,    by = "site_code") %>%
    left_join(ph_meta,     by = "site_code") %>%
    left_join(qmean_meta,  by = "site_code") %>%
    left_join(rr_meta,     by = "site_code") %>%
    left_join(rbi_meta,    by = "site_code") %>%
    left_join(qcv_meta,    by = "site_code") %>%
    left_join(ca_meta,     by = "site_code") %>%
    left_join(so4_meta,    by = "site_code")

stopifnot("Duplicate site_codes in master table" =
              !any(duplicated(master$site_code)))

bad_cols <- names(master)[grepl("\\.x$|\\.y$", names(master))]
if (length(bad_cols) > 0) {
    stop("JOIN CORRUPTION: .x/.y columns found: ",
         paste(bad_cols, collapse = ", "))
}

cat("\n================ AUDIT: master biplot table ================\n")
cat("Total sites (rows)              :", nrow(master), "\n")
cat("temp_trend non-NA               :", count_non_na(master$temp_trend), "\n")
cat("precip_trend non-NA             :", count_non_na(master$precip_trend), "\n")
cat("productivity_trend non-NA       :", count_non_na(master$productivity_trend), "\n")
cat("DOC_slope_sen non-NA            :", count_non_na(master$DOC_slope_sen), "\n")
cat("pH_slope_sen non-NA             :", count_non_na(master$pH_slope_sen), "\n")
cat("spCond_slope_sen non-NA         :", count_non_na(master$spCond_slope_sen), "\n")
cat("atm_dep_SO4_slope_sen non-NA    :", count_non_na(master$atm_dep_SO4_slope_sen), "\n")
cat("q_mean_slope_sen non-NA         :", count_non_na(master$q_mean_slope_sen), "\n")
cat("runoff_ratio_slope_sen non-NA   :", count_non_na(master$runoff_ratio_slope_sen), "\n")
cat("q_rbi_slope_sen non-NA          :", count_non_na(master$q_rbi_slope_sen), "\n")
cat("q_cv_slope_sen non-NA           :", count_non_na(master$q_cv_slope_sen), "\n")
cat("Ca_slope_sen non-NA             :", count_non_na(master$Ca_slope_sen), "\n")
cat("SO4_S_slope_sen non-NA          :", count_non_na(master$SO4_S_slope_sen), "\n")

cat("\nDOC trend_reason breakdown:\n")
print(master %>% count(DOC_trend_reason, sort = TRUE))
cat("=============================================================\n")

OUT_PATH <- file.path(DIR_PLOT, "trajectory_biplot_table.rds")
saveRDS(master, OUT_PATH)
cat("\nSaved:", OUT_PATH, "\n")

message("\n===== Section B complete -- all of 02_compute_trends_and_master_table.R done =====\n")
