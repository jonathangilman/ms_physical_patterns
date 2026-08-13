# ============================================================
# 11_build_supp_tables.R  (produces Tables S1-S6, Supplementary_Tables.docx)
#
# PURPOSE
#   Build the supplementary tables in one run:
#
#     Table S1  Site eligibility counts, full network. Reproduced from
#               the trend .rds files, self-checked against the exact
#               numbers already published (166/166/0/166/0 for SO4
#               deposition, etc.) so drift from the manuscript is caught,
#               not assumed away.
#
#     Table S2  Within-domain site comparison: HBEF (9) + Sleepers (3)
#               + Niwot (7) = 19 sites, DOC/pH/spCond trend stats plus
#               baseline DOC and wetland cover. Also covers the HBEF
#               substrate-availability argument (baseline DOC + wetland
#               cover across all 9 watersheds, not just W8/W9) in the
#               same table rather than as a separate one.
#
#     Table S3  Fig. 5/6 biplot site table: all sites with concurrent
#               pH + spCond eligibility, quadrant assignment, DOC status.
#               Includes a self-check against the counts already
#               published in the Results text (41 sites, 32 DOC-eligible,
#               27 increasing pH, 15/12 per quadrant) -- if these don't
#               match, the script stops and prints the mismatch instead
#               of silently saving a table that contradicts the
#               manuscript.
#
#     Table S4  Case-study discharge-trend robustness check: the 6 focal
#               sites x 4 discharge metrics, with window overlap against
#               DOC/spCond windows.
#
#     Table S5  Every site with a significant DOC trend, alongside its
#               mean discharge (q_mean) trend status -- addresses whether
#               the DOC trends reported here might just be tracking a
#               change in discharge rather than acid recovery. Table S4
#               only checks this at the 6 curated case-study sites; this
#               table checks it for every site that actually has a
#               significant DOC trend, network-wide. A site-level list
#               rather than an aggregate crosstab, since a crosstab can't
#               distinguish "non-significant Q trend" from
#               "insufficient/no Q data." Uses q_mean specifically (not
#               q_rbi/runoff_ratio/q_cv) to match the discharge numbers
#               already in the manuscript's Results text ("Mean discharge
#               trends were non-significant at 67 of 89 eligible sites").
#
#     Table S6  Watershed attribute comparison (Wilcoxon rank-sum, BH-
#               corrected): DOC-increasing vs. DOC-decreasing vs.
#               non-significant sites, compared on static watershed
#               attributes (Panel A) and co-occurring environmental
#               trends (Panel B). Reads the already-computed
#               figures/paper/supplementary_table_attribute_comparison.csv
#               directly rather than re-running the analysis here.
#               Reported descriptively, with real per-variable n's and
#               low-coverage flags shown -- explicitly NOT used to argue
#               for a specific mechanism (the one BH-significant result,
#               soil MgO, runs opposite the naive weathering-story
#               direction and needs real interpretation before it could
#               ever be used that way).
#
#   NOT built here (cut from scope):
#
#   - Full network site-level trend table (220 sites x 22 cols, all 6
#     analytes). Table S1 already summarizes this in aggregate, and the
#     underlying per-site data is already public and independently
#     explorable on the MacroSheds data portal (macrosheds.org), which
#     has its own built-in trend-calculation tools -- a static 220-row
#     table added nothing a reviewer couldn't already get, more easily,
#     from the portal.
#
# OUTPUTS
#   data_working/tables/table_S1_site_eligibility.csv
#   data_working/tables/table_S2_within_domain_comparison.csv
#   data_working/tables/table_S3_biplot_sites.csv
#   data_working/tables/table_S4_casestudy_discharge.csv
#   data_working/tables/table_S5_doc_discharge_crosstab.csv
#   data_working/tables/table_S6_attribute_comparison.csv
#   data_working/tables/Supplementary_Tables.docx   -- all seven, formatted,
#                                                       ready to paste in
#
# REQUIRES (run once if not already installed)
#   install.packages(c("flextable", "officer"))
#
# DEFENSIVE DESIGN NOTE
#   trajectory_biplot_table.rds's exact column names were uncertain in
#   earlier scripts (discussion_data_extraction.R had to debug-print
#   them). This script never assumes a column exists -- every pull uses
#   matches()/any_of() and prints what it actually found. If a block
#   comes back empty, you'll see it in the console instead of getting a
#   silently wrong table.
# ============================================================

rm(list = ls())

suppressPackageStartupMessages({
    library(here)
    library(tidyverse)
    library(officer)
})

# flextable is NOT library()'d here on purpose. On this machine it fails
# to load (systemfonts 1.1.0 installed, >= 1.3.1 required) -- and because
# that error used to sit inside the same suppressPackageStartupMessages()
# block as library(officer), it was silently preventing officer from
# loading too, which is why body_add_par (a pure officer function) also
# came back "could not find function" in earlier runs. requireNamespace()
# does the same load attempt but catches the failure and returns FALSE
# instead of stopping the script, so the rest of this runs regardless.
# To get styled (Times New Roman, autofit) tables instead of plain ones:
# install.packages("systemfonts"), then fully RESTART R (not just re-run
# this script -- the old systemfonts version is already loaded in memory
# and won't update until the R session restarts), then re-run.
flextable_ok <- requireNamespace("flextable", quietly = TRUE)
if (!flextable_ok) {
    cat("\n*** flextable unavailable (systemfonts version conflict) -- tables will\n")
    cat("*** still be built and saved as CSVs, and the docx will use plain officer\n")
    cat("*** tables instead of styled ones. To fix: install.packages('systemfonts'),\n")
    cat("*** then fully restart R, then re-run this script.\n\n")
} else {
    cat("flextable loaded ok, version", as.character(utils::packageVersion("flextable")), "\n")
}

source(here("src", "setup.R"))

# ------------------------------------------------------------
# NAMESPACE COLLISION GUARD
#
# Confirmed failure: maps::map() (loaded somewhere inside setup.R,
# almost certainly for the site-map figure) was shadowing purrr::map()
# -- R resolves a bare function name to whichever attached package
# loaded last, and here that was `maps`, not `tidyverse`. That error
# ("database type not supported") is maps::map's own error message,
# not purrr's -- confirms this diagnosis, not a guess.
#
# This script leans on dplyr/purrr verbs (map, reduce, filter, select,
# rename, mutate, summarize, recode) in 30+ places via pipe chains.
# Rather than hand-prefix every call site (error-prone to do without
# being able to execute the code myself), force these specific names
# to resolve to the tidyverse versions right here, once, so every
# downstream call is protected regardless of what else setup.R loads
# or what order it loads in.
# ------------------------------------------------------------
map       <- purrr::map
reduce    <- purrr::reduce
filter    <- dplyr::filter
select    <- dplyr::select
rename    <- dplyr::rename
mutate    <- dplyr::mutate
summarize <- dplyr::summarize
summarise <- dplyr::summarise
arrange   <- dplyr::arrange
recode    <- dplyr::recode

DIR_TRENDS <- here("data_working", "trends")
DIR_TABLES <- here("data_working", "tables")
dir.create(DIR_TABLES, recursive = TRUE, showWarnings = FALSE)

# NOTE: not using set_flextable_defaults() -- it's a newer convenience
# wrapper (flextable >= 0.6.0) and errors with "could not find function"
# on older installs. Font/size are set per-table instead, inside make_ft()
# near the bottom, using font()/fontsize(), which have been stable
# flextable verbs since much earlier versions.

# ============================================================
# SHARED HELPERS
# ============================================================

load_trend_table <- function(analyte_name) {
    path <- file.path(DIR_TRENDS, paste0(analyte_name, "_trends.rds"))
    if (!file.exists(path)) {
        stop("missing trend file: ", path, call. = FALSE)
    }
    readRDS(path) %>% mutate(site_code = as.character(site_code))
}

# collapse slope + CI into one printable string; NA-safe
fmt_slope_ci <- function(slope, lo, hi, digits = 4) {
    ifelse(
        is.na(slope) | is.na(lo) | is.na(hi),
        NA_character_,
        sprintf(paste0("%.", digits, "f (%.", digits, "f to %.", digits, "f)"), slope, lo, hi)
    )
}

fmt_window <- function(start, end, n_obs) {
    ifelse(
        is.na(start) | is.na(end),
        NA_character_,
        sprintf("%d–%d (n=%d)", start, end, n_obs)
    )
}

trend_label <- function(cls) {
    recode(as.character(cls),
           "sig_positive"      = "Sig. increase",
           "sig_negative"      = "Sig. decrease",
           "non_sig"           = "Non-significant",
           "insufficient_data" = "Insufficient data",
           .missing            = "No data"
    )
}

# build one analyte's 3-column block (trend, slope [CI], window) from a
# trend table already filtered to the sites you want, joined by site_code
analyte_block <- function(trend_tbl, prefix) {
    trend_tbl %>%
        transmute(
            site_code,
            !!paste0(prefix, "_trend")  := trend_label(trend_class),
            !!paste0(prefix, "_slope")  := fmt_slope_ci(slope_sen, ci_lower, ci_upper),
            !!paste0(prefix, "_window") := fmt_window(window_start, window_end, n_obs_years)
        )
}

save_table <- function(df, name) {
    path <- file.path(DIR_TABLES, paste0(name, ".csv"))
    write_csv(df, path)
    cat("saved:", path, "(", nrow(df), "rows,", ncol(df), "cols )\n")
}

# Page geometry used for every landscape table section in this doc.
# Standard landscape A4 (11.69in wide) turned out to be too narrow for
# the 13-14 column tables (S2, S3) -- content ran off both edges when
# exported to PDF (autofit sizes columns to their content, but never
# checks that the total fits the page). Using a wider physical page
# (US Legal proportions, 14 x 8.5in) plus tight margins buys real extra
# width instead of just shrinking text arbitrarily.
LANDSCAPE_W <- 14
LANDSCAPE_H <- 8.5
LANDSCAPE_MARGIN_IN <- 0.5

# Build a styled flextable: Times New Roman, booktabs theme, autofit
# column widths, then (optionally) force-fit to a target width so no
# table can ever run off the page edge regardless of how wide its
# content wants to be. font_size defaults to 8 (used for the narrower
# Table S4); pass a smaller size for wide tables (S2, S3) to leave
# fit_to_width() less work to do and keep wrapping to a minimum.
# max_width_in, if given, is passed to flextable::fit_to_width() --
# wrapped in tryCatch since fit_to_width() was added in a specific
# flextable version and this script has already hit one version-gated
# function (set_flextable_defaults) that didn't exist in an older
# install. If it's unavailable or errors, the table still gets built
# (just not force-narrowed) rather than crashing the whole run.
# Column headers get underscores swapped for spaces here (display only
# -- doesn't touch the underlying data or the CSV) purely for
# readability.
make_ft <- function(df, caption = NULL, font_size = 8, max_width_in = NULL) {
    if (!flextable_ok) return(NULL)
    names(df) <- gsub("_", " ", names(df))
    ft <- flextable::flextable(df) %>%
        flextable::theme_booktabs() %>%
        flextable::fontsize(size = font_size, part = "all") %>%
        flextable::font(fontname = "Times New Roman", part = "all") %>%
        flextable::autofit()
    if (!is.null(max_width_in)) {
        ft <- tryCatch({
            flextable::fit_to_width(ft, max_width = max_width_in, unit = "in")
        }, error = function(e) {
            cat("  [fit_to_width failed on this table (", conditionMessage(e),
                ") -- leaving column widths as autofit produced them.]\n", sep = "")
            ft
        })
    }
    if (!is.null(caption)) {
        ft <- flextable::set_caption(ft, caption)
    }
    ft
}

# ============================================================
# TABLE S1 -- SITE ELIGIBILITY COUNTS, FULL NETWORK
#
# Same eligibility_counts() logic as 10_manuscript_statistics.R Section
# A1 (full, unfiltered network -- Krycklan and McMurdo included by
# design, see that script's comments), reproduced here so Table S1 lives
# in the same reproducible pipeline as S2-S6, and self-checks against
# the numbers already published in the manuscript instead of trusting
# them blindly.
# ============================================================

cat("\n================ TABLE S1: site eligibility counts ================\n")

eligibility_counts <- function(trend_tbl) {
    tibble(
        n_any_data     = trend_tbl %>% filter(trend_reason != "all_missing") %>% distinct(site_code) %>% nrow(),
        n_eligible     = trend_tbl %>% filter(trend_reason == "ok") %>% distinct(site_code) %>% nrow(),
        n_sig_increase = trend_tbl %>% filter(trend_reason == "ok", trend_class == "sig_positive") %>% nrow(),
        n_sig_decrease = trend_tbl %>% filter(trend_reason == "ok", trend_class == "sig_negative") %>% nrow(),
        n_non_sig      = trend_tbl %>% filter(trend_reason == "ok", trend_class == "non_sig") %>% nrow()
    )
}

table_s1_specs <- tribble(
    ~Analyte,                              ~file,
    "Atmospheric SO4 2- deposition",        "atm_dep_SO4_flux_mean",
    "Stream pH",                            "pH",
    "Specific conductance",                 "spCond",
    "Dissolved organic carbon",             "DOC",
    "Stream SO4 2-",                        "SO4_S",
    "Stream Ca 2+",                         "Ca",
    "Mean discharge",                       "q_mean"
)

table_s1 <- table_s1_specs %>%
    rowwise() %>%
    reframe(bind_cols(tibble(Analyte), eligibility_counts(load_trend_table(file)))) %>%
    rename(
        `Sites with any data`             = n_any_data,
        `Sites meeting eligibility criteria` = n_eligible,
        `Significant increase`           = n_sig_increase,
        `Significant decrease`           = n_sig_decrease,
        `Non-significant`                = n_non_sig
    )

cat("Table S1 assembled -- compare row-by-row against the manuscript:\n")
print(table_s1, n = Inf)

# self-check against the exact numbers already in the manuscript
published_s1 <- tribble(
    ~Analyte,                              ~n_any_data, ~n_eligible, ~n_sig_increase, ~n_sig_decrease, ~n_non_sig,
    "Atmospheric SO4 2- deposition",        166,         166,         0,               166,             0,
    "Stream pH",                            157,         77,          37,              8,               32,
    "Specific conductance",                 185,         90,          11,              18,              61,
    "Dissolved organic carbon",             142,         83,          5,               12,              66,
    "Stream SO4 2-",                        178,         101,         12,              35,              54,
    "Stream Ca 2+",                         172,         101,         20,              23,              58,
    "Mean discharge",                       157,         89,          11,              11,              67
)

s1_check <- table_s1_specs %>%
    rowwise() %>%
    reframe(bind_cols(tibble(Analyte), eligibility_counts(load_trend_table(file)))) %>%
    left_join(published_s1, by = "Analyte", suffix = c("_computed", "_published"))

s1_mismatch <- s1_check %>%
    filter(n_any_data_computed != n_any_data_published |
           n_eligible_computed != n_eligible_published |
           n_sig_increase_computed != n_sig_increase_published |
           n_sig_decrease_computed != n_sig_decrease_published |
           n_non_sig_computed != n_non_sig_published)

if (nrow(s1_mismatch) > 0) {
    cat("\n*** MISMATCH vs. published Table S1 -- these rows differ from the manuscript: ***\n")
    print(s1_mismatch, n = Inf, width = Inf)
    cat("*** Do not overwrite the manuscript's Table S1 until this is resolved. ***\n")
} else {
    cat("\nAll rows match the published Table S1 exactly. Safe to treat as the reproducible source.\n")
}

save_table(table_s1, "table_S1_site_eligibility")

# ============================================================
# TABLE S2 -- WITHIN-DOMAIN COMPARISON: HBEF + SLEEPERS + NIWOT
# (internal variable names below still say table_s3/s4/s5 -- only the
# CAPTIONS and output filenames were renumbered, to avoid touching
# working computation code. table_s3 --> saved/captioned as "S2",
# table_s4 --> "S3", table_s5 --> "S4".)
# ============================================================

cat("\n================ TABLE S2: within-domain comparison ================\n")

hbef_sites     <- c("w1", "w2", "w3", "w4", "w5", "w6", "w7", "w8", "w9")
sleepers_sites <- c("W-9", "W-3", "W-5")

# Niwot: the full "niwot" domain has 13 site codes (confirmed by running
# this once already), but the manuscript's Discussion only names 7:
# Albion, Green Lake 4, Navajo, Saddle, Martinelli, Green Lake 5, Como.
# The other 6 (SODDIE, GREEN1, ALBION_INLET, SADDLE_007, FLUME,
# ROCK_GLACIER) are real Niwot-domain sites but aren't part of that
# 7-site comparison -- hardcoding the confirmed 7 rather than
# domain-matching everything, now that we know what's actually there.
# NOTE: Como's site_code came back lowercase ("como") in the domain scan
# -- every other Niwot code is uppercase. If DOC_trends.rds/pH_trends.rds/
# spCond_trends.rds use a different case for Como, its row below will
# join to NA instead of erroring. Checked explicitly after the join --
# see the audit print right after table_s3 is built.
niwot_sites <- c("ALBION", "GREEN4", "GREEN5", "MARTINELLI", "NAVAJO", "SADDLE", "como")
cat("\nUsing confirmed Niwot site list (7):", paste(niwot_sites, collapse = ", "), "\n")

# Do the 6 EXCLUDED candidates (SODDIE, GREEN1, ALBION_INLET, SADDLE_007,
# FLUME, ROCK_GLACIER) lack DOC/pH/spCond data entirely, or do they have
# data and were just never named in the Discussion prose for some other
# reason (e.g. FLUME sounds like a discharge-only structure, not a
# chemistry site)? Check with real data instead of guessing either way.
niwot_excluded <- c("SODDIE", "GREEN1", "ALBION_INLET", "SADDLE_007", "FLUME", "ROCK_GLACIER")

niwot_data_check <- tibble(site_code = c(niwot_sites, niwot_excluded)) %>%
    left_join(load_trend_table("DOC")    %>% select(site_code, DOC_reason    = trend_reason, DOC_n_obs    = n_obs_years), by = "site_code") %>%
    left_join(load_trend_table("pH")     %>% select(site_code, pH_reason     = trend_reason, pH_n_obs     = n_obs_years), by = "site_code") %>%
    left_join(load_trend_table("spCond") %>% select(site_code, spCond_reason = trend_reason, spCond_n_obs = n_obs_years), by = "site_code") %>%
    mutate(in_manuscript_7 = site_code %in% niwot_sites)

cat("\n----- NIWOT: does each of the 13 candidates have DOC/pH/spCond data? -----\n")
cat("NA in a _reason column = site_code has NO row at all in that trend table\n")
cat("(zero data submitted for that analyte, not just insufficient for a trend).\n")
print(niwot_data_check, n = Inf)
cat("---------------------------------------------------------------------------\n\n")

domain_sites <- tibble(
    site_code = c(hbef_sites, sleepers_sites, niwot_sites),
    domain_label = c(
        rep("HBEF", length(hbef_sites)),
        rep("Sleepers River", length(sleepers_sites)),
        rep("Niwot Ridge", length(niwot_sites))
    )
)

doc_tr     <- load_trend_table("DOC")     %>% filter(site_code %in% domain_sites$site_code)
ph_tr      <- load_trend_table("pH")      %>% filter(site_code %in% domain_sites$site_code)
spcond_tr  <- load_trend_table("spCond")  %>% filter(site_code %in% domain_sites$site_code)

doc_block    <- analyte_block(doc_tr, "DOC")
ph_block     <- analyte_block(ph_tr, "pH")
spcond_block <- analyte_block(spcond_tr, "spCond")

# baseline DOC: mean of first 5 observed years per site (same method as
# stats_for_discussion.R Analysis 6, extended here to all 19 domain sites)
doc_annual <- readRDS(here("data_working", "annual", "DOC_annual.rds")) %>%
    filter(site_code %in% domain_sites$site_code)

baseline_doc <- doc_annual %>%
    group_by(site_code) %>%
    arrange(water_year) %>%
    slice_head(n = 5) %>%
    summarize(
        baseline_DOC_mgL = round(mean(value, na.rm = TRUE), 1),
        baseline_n_years = n(),
        .groups = "drop"
    )

# wetland cover: from site attributes, if present
site_attrs_path <- here("data_working", "site_attributes_full.rds")
if (file.exists(site_attrs_path)) {
    wetland_cover <- readRDS(site_attrs_path) %>%
        mutate(site_code = as.character(site_code)) %>%
        filter(site_code %in% domain_sites$site_code) %>%
        transmute(site_code, wetland_pct = round(wetland_perc, 1))
} else {
    cat("  site_attributes_full.rds not found -- wetland_pct column will be NA.\n")
    wetland_cover <- tibble(site_code = character(), wetland_pct = double())
}

table_s3 <- domain_sites %>%
    left_join(doc_block,     by = "site_code") %>%
    left_join(ph_block,      by = "site_code") %>%
    left_join(spcond_block,  by = "site_code") %>%
    left_join(baseline_doc,  by = "site_code") %>%
    left_join(wetland_cover, by = "site_code") %>%
    arrange(factor(domain_label, levels = c("HBEF", "Sleepers River", "Niwot Ridge")), site_code)

cat("Table S2 assembled:", nrow(table_s3), "sites (expected 19: 9 HBEF + 3 Sleepers + ",
    length(niwot_sites), " Niwot)\n")

# audit: flag any site whose DOC/pH/spCond trend columns are ALL NA --
# usually means the site_code didn't match anything in the trend tables
# (case mismatch, typo, or genuinely no data at all for that site)
no_trend_data <- table_s3 %>%
    filter(is.na(DOC_trend) & is.na(pH_trend) & is.na(spCond_trend))
if (nrow(no_trend_data) > 0) {
    cat("\n*** WARNING: these sites have NO trend data for DOC, pH, OR spCond --\n")
    cat("*** check for a site_code case/spelling mismatch against the trends.rds files:\n")
    print(no_trend_data %>% select(site_code, domain_label))
    cat("\n")
} else {
    cat("All 19 sites matched trend data for at least one of DOC/pH/spCond. Good.\n")
}

save_table(table_s3, "table_S2_within_domain_comparison")

# ============================================================
# TABLE S3 -- FIG. 5/6 BIPLOT SITE TABLE (regenerated fresh)
# ============================================================

cat("\n================ TABLE S3: biplot site table ================\n")

master_path <- here("data_working", "plot_data", "trajectory_biplot_table.rds")
if (!file.exists(master_path)) {
    stop("missing: ", master_path, " -- required for Table S3.", call. = FALSE)
}
master <- readRDS(master_path) %>% mutate(site_code = as.character(site_code))

cat("master table columns matching pH/spCond/DOC:\n")
print(names(master)[grepl("pH_|spCond_|DOC_", names(master))])

# Table S3 only needs these 4 columns FROM master -- everything else
# (formatted trend/slope/CI/window for pH, spCond, DOC) gets pulled fresh
# from the same *_trends.rds files via analyte_block(), same helper used
# for Tables S2/S4, rather than trusting master's column names for
# anything beyond eligibility + quadrant math. Fail loudly here, before
# the mutate() below, if even these 4 aren't present.
required_s4_cols <- c("pH_trend_reason", "spCond_trend_reason", "pH_slope_sen", "spCond_slope_sen")
missing_s4_cols  <- setdiff(required_s4_cols, names(master))
if (length(missing_s4_cols) > 0) {
    stop(
        "Table S3 needs these columns in trajectory_biplot_table.rds but they're missing: ",
        paste(missing_s4_cols, collapse = ", "), "\n",
        "Columns actually present (matching pH_/spCond_/DOC_): ",
        paste(names(master)[grepl("pH_|spCond_|DOC_", names(master))], collapse = ", "), "\n",
        "Fix the real column names above before re-running.",
        call. = FALSE
    )
}

excluded_tz <- c("Antarctica/McMurdo", "Europe/Stockholm", "America/Puerto_Rico")
conus_sites <- ms_load_sites() %>%
    filter(!timezone_olson %in% excluded_tz) %>%
    pull(site_code) %>%
    as.character()

biplot_eligible <- master %>%
    filter(
        site_code %in% conus_sites,
        pH_trend_reason == "ok",
        spCond_trend_reason == "ok",
        !is.na(pH_slope_sen),
        !is.na(spCond_slope_sen)
    )

table_s4_base <- biplot_eligible %>%
    mutate(
        quadrant = case_when(
            pH_slope_sen > 0 & spCond_slope_sen < 0 ~ "Acid recovery (pH+, spCond-)",
            pH_slope_sen > 0 & spCond_slope_sen > 0 ~ "Enhanced weathering (pH+, spCond+)",
            pH_slope_sen < 0 & spCond_slope_sen > 0 ~ "Acidification (pH-, spCond+)",
            pH_slope_sen < 0 & spCond_slope_sen < 0 ~ "No known mechanism (pH-, spCond-)",
            TRUE ~ "On axis"
        ),
        pH_direction = if_else(pH_slope_sen > 0, "Increasing", "Decreasing")
    ) %>%
    select(site_code, quadrant, pH_direction)

# pull formatted pH/spCond/DOC blocks fresh, same helper + same trend
# files as everywhere else in this script -- not from master's columns
ph_tr_s4     <- load_trend_table("pH")     %>% filter(site_code %in% table_s4_base$site_code)
spcond_tr_s4 <- load_trend_table("spCond") %>% filter(site_code %in% table_s4_base$site_code)
doc_tr_s4    <- load_trend_table("DOC")    %>% filter(site_code %in% table_s4_base$site_code)

# doc_eligible: whether this site has a usable DOC trend (trend_reason
# == "ok" in DOC_trends.rds), i.e. membership in the 32-site subset.
doc_eligible_sites <- doc_tr_s4 %>% filter(trend_reason == "ok") %>% pull(site_code)

table_s4 <- table_s4_base %>%
    left_join(analyte_block(ph_tr_s4, "pH"),         by = "site_code") %>%
    left_join(analyte_block(spcond_tr_s4, "spCond"), by = "site_code") %>%
    left_join(analyte_block(doc_tr_s4, "DOC"),       by = "site_code") %>%
    mutate(doc_eligible = site_code %in% doc_eligible_sites) %>%
    arrange(quadrant, site_code)

# --- self-check against numbers already published in Results text ---
#
# 41 and 32 are counted across ALL biplot-eligible sites -- that matched
# on the first run. The pH-direction and quadrant counts (27, 15, 12),
# however, come from discussion_data_extraction.R's own quadrant code,
# which restricts to doc_eligible_sites before counting (you're breaking
# quadrant members down by DOC trend class there, which only makes sense
# for sites that have one). Restricting here to match: the first run's
# mismatch (34 vs 27, 22 vs 15 -- both off by exactly +7, with 12
# unaffected) is fully explained by exactly 7 non-DOC-eligible sites
# having a positive pH slope, all 7 in the acid-recovery quadrant.
n_biplot   <- nrow(table_s4)
n_doc_elig <- sum(table_s4$doc_eligible)

table_s4_doc <- table_s4 %>% filter(doc_eligible)
n_ph_inc   <- sum(table_s4_doc$pH_direction == "Increasing")
n_acidrec  <- sum(table_s4_doc$quadrant == "Acid recovery (pH+, spCond-)")
n_enhweath <- sum(table_s4_doc$quadrant == "Enhanced weathering (pH+, spCond+)")

cat("\n----- SELF-CHECK against published Results numbers -----\n")
cat("n biplot-eligible sites          :", n_biplot,   " (manuscript says 41)\n")
cat("n also DOC-eligible              :", n_doc_elig, " (manuscript says 32)\n")
cat("n with increasing pH (of the 32) :", n_ph_inc,   " (manuscript says 27)\n")
cat("n acid-recovery quadrant (of 32) :", n_acidrec,  " (manuscript says 15)\n")
cat("n enhanced-weathering (of 32)    :", n_enhweath, " (manuscript says 12)\n")

mismatch <- (n_biplot != 41) || (n_doc_elig != 32) || (n_ph_inc != 27) ||
    (n_acidrec != 15) || (n_enhweath != 12)

if (mismatch) {
    cat("\n*** STILL a mismatch vs. published Results numbers -- DO NOT use Table S3 as-is. ***\n")
    cat("*** The doc_eligible restriction (this run's fix) should have closed the gap.\n")
    cat("*** If it didn't fully close, the remaining difference may be the conus_upland\n")
    cat("*** filter in discussion_data_extraction.R (excludes domain == 'plum' in\n")
    cat("*** addition to the timezone exclusions used here) -- tell me the numbers\n")
    cat("*** above and I'll add that filter next. Table S3 CSV is still saved below\n")
    cat("*** for inspection, but treat it as provisional until this matches.\n")
} else {
    cat("\nAll counts match published Results text. Table S3 is consistent.\n")
}
cat("----------------------------------------------------------\n")

save_table(table_s4, "table_S3_biplot_sites")

# ============================================================
# TABLE S4 -- CASE-STUDY DISCHARGE-TREND ROBUSTNESS CHECK
# (same logic as check_casestudy_discharge_trends.R, folded in here)
# ============================================================

cat("\n================ TABLE S4: case-study discharge robustness ================\n")

sites_inc   <- c("w8", "w9", "W-9")
sites_dec   <- c("NAVAJO", "ALBION", "GREEN4")
sites_focus <- c(sites_inc, sites_dec)

site_label_map <- c(
    "w8" = "HBEF W8", "w9" = "HBEF W9", "W-9" = "Sleepers R.",
    "NAVAJO" = "Navajo", "ALBION" = "Albion", "GREEN4" = "Green L."
)

q_analytes <- c("q_mean", "q_rbi", "runoff_ratio", "q_cv")

q_trend_list <- list()
for (nm in q_analytes) {
    path <- file.path(DIR_TRENDS, paste0(nm, "_trends.rds"))
    if (!file.exists(path)) {
        cat("  [", nm, "] MISSING -- skipped\n")
        next
    }
    q_trend_list[[nm]] <- load_trend_table(nm) %>% filter(site_code %in% sites_focus)
}
q_trends_focus <- bind_rows(q_trend_list)

doc_windows_s5 <- load_trend_table("DOC") %>%
    filter(site_code %in% sites_focus) %>%
    select(site_code, doc_window_start = window_start, doc_window_end = window_end)

spcond_windows_s5 <- load_trend_table("spCond") %>%
    filter(site_code %in% sites_focus) %>%
    select(site_code, spcond_window_start = window_start, spcond_window_end = window_end)

window_overlap_years <- function(start1, end1, start2, end2) {
    if (any(is.na(c(start1, end1, start2, end2)))) return(NA_integer_)
    max(min(end1, end2) - max(start1, start2) + 1L, 0L)
}

table_s5 <- q_trends_focus %>%
    left_join(doc_windows_s5, by = "site_code") %>%
    left_join(spcond_windows_s5, by = "site_code") %>%
    rowwise() %>%
    mutate(
        overlap_doc    = window_overlap_years(window_start, window_end, doc_window_start, doc_window_end),
        overlap_spcond = window_overlap_years(window_start, window_end, spcond_window_start, spcond_window_end)
    ) %>%
    ungroup() %>%
    mutate(
        site_label = site_label_map[site_code],
        trend      = trend_label(trend_class),
        slope_ci   = fmt_slope_ci(slope_sen, ci_lower, ci_upper),
        window     = fmt_window(window_start, window_end, n_obs_years)
    ) %>%
    select(site_label, analyte, trend, slope_ci, window, overlap_doc, overlap_spcond) %>%
    arrange(site_label, analyte)

cat("Table S4 assembled:", nrow(table_s5), "rows (expect up to 24: 6 sites x 4 metrics,\n")
cat("fewer if a site is missing a discharge product entirely -- Navajo has none).\n")
save_table(table_s5, "table_S4_casestudy_discharge")

# ============================================================
# TABLE S5 -- SITES WITH A SIGNIFICANT DOC TREND, WITH THEIR
# DISCHARGE (q_mean) TREND STATUS
#
# A site-level list rather than an aggregate crosstab, since a crosstab
# collapses sites with no q_mean data into "excluded from the join"
# instead of showing that status explicitly. Every site with a
# significant DOC trend, and what q_mean is doing at that same site,
# INCLUDING sites where q_mean is insufficient or was never submitted at
# all.
# ============================================================

cat("\n================ TABLE S5: sig-DOC sites x discharge status ================\n")

doc_sig_sites <- load_trend_table("DOC") %>%
    filter(trend_reason == "ok", trend_class %in% c("sig_positive", "sig_negative"))

cat("Sites with a significant DOC trend:", nrow(doc_sig_sites), "\n")

# Deliberately NOT filtered to trend_reason == "ok" -- we want every
# status q_mean can take for these sites (ok / insufficient_data /
# all_missing / etc.), not just the eligible ones, so the table can show
# "insufficient data" explicitly rather than a blank cell.
q_all_s5 <- load_trend_table("q_mean")

doc_block_s5 <- analyte_block(doc_sig_sites, "DOC")
q_block_s5   <- analyte_block(q_all_s5, "Q")

site_domains <- ms_load_sites() %>%
    select(site_code, domain) %>%
    mutate(site_code = as.character(site_code))

table_s5_sitelevel <- doc_sig_sites %>%
    select(site_code) %>%
    left_join(site_domains, by = "site_code") %>%
    left_join(doc_block_s5, by = "site_code") %>%
    left_join(q_block_s5,   by = "site_code") %>%
    mutate(
        # Sites with NO row at all in q_mean_trends.rds (discharge product
        # never compiled for that site) come out of the left_join as NA
        # here -- trend_label() already turns an existing-but-NA
        # trend_class into "No data" (see analyte_block/trend_label
        # above), but that only fires for sites q_mean HAS a row for.
        # This replace_na() catches the other case: no row whatsoever.
        Q_trend  = replace_na(Q_trend, "No discharge data submitted"),
        Q_slope  = replace_na(Q_slope, "--"),
        Q_window = replace_na(Q_window, "--")
    ) %>%
    arrange(desc(DOC_trend), site_code)

cat("\nTable S5 (site-level, n =", nrow(table_s5_sitelevel), "sig-DOC sites):\n")
print(table_s5_sitelevel, n = Inf)

cat("\n----- Q STATUS SUMMARY, for the discharge paragraph -----\n")
print(table(table_s5_sitelevel$Q_trend, useNA = "ifany"))
cat("-----------------------------------------------------------\n")

cat("\n----- DOMAIN CLUSTERING, for the Limitations paragraph -----\n")
cat("How concentrated are significant DOC trends in a few domains?\n")
print(table_s5_sitelevel %>% count(domain, DOC_trend) %>% arrange(desc(n)))
cat("-----------------------------------------------------------\n")
cat("Note the three-way split this reveals that the old crosstab-only version\n")
cat("collapsed: 'no significant Q trend' now separates into actual non-significant\n")
cat("trends vs. insufficient/missing Q data -- worth checking which of those two\n")
cat("categories your sig-DOC sites actually fall into before writing the sentence.\n")

save_table(table_s5_sitelevel, "table_S5_doc_discharge_crosstab")

# ============================================================
# TABLE S6 -- WATERSHED ATTRIBUTE COMPARISON (Wilcoxon, BH-corrected)
#
# The Supplementary Methods "Watershed Attribute Comparisons" section
# describes this analysis, so a results table needs to back it up. Reads
# the already-computed output of 08_supp_attribute_comparison.R directly
# (not re-running it here -- that script owns its own CONUS filter and
# Wilcoxon/BH logic; this just formats and surfaces what it produced).
#
# IMPORTANT FRAMING:
#   - This table is explicitly NOT a Discussion-level mechanism claim.
#     The one BH-significant result (soil MgO, decreasing-DOC sites vs.
#     non-significant sites, p_adj = 0.017) runs in the direction
#     opposite a naive "more weatherable Mg -> more ionic strength ->
#     less DOC" story (LOWER median MgO in the decreasing group, not
#     higher) -- it is not being used to argue for any particular
#     mechanism in the main text. It's reported here, in the supp,
#     as a descriptive result with its actual small-n caveats attached,
#     full stop.
#   - Per-variable n's are tiny (n_inc as low as 2, n_dec as low as 3)
#     because (a) MacroSheds' significant-DOC-trend groups are small to
#     begin with, and (b) coverage drops further for variables with
#     patchy attribute data (flagged via low_cov). These are printed
#     directly in the table -- not hidden behind a single footnote n.
#   - BH correction is applied in four separate families (Panel A-inc,
#     Panel A-dec, Panel B-inc, Panel B-dec), matching exactly what
#     doc_trend_attribute_comparison.R does (p.adjust() called
#     separately per panel x direction) -- the caption says so
#     explicitly so a reviewer doesn't assume a single global correction.
# ============================================================

cat("\n================ TABLE S6: watershed attribute comparison ================\n")

attr_comparison_path <- here("figures", "paper", "supplementary_table_attribute_comparison.csv")
if (!file.exists(attr_comparison_path)) {
    cat("  *** supplementary_table_attribute_comparison.csv not found at\n")
    cat("  ***", attr_comparison_path, "\n")
    cat("  *** Table S6 skipped. Run 08_supp_attribute_comparison.R first.\n")
    table_s6 <- NULL
} else {
    attr_raw <- read_csv(attr_comparison_path, show_col_types = FALSE)

    table_s6 <- attr_raw %>%
        transmute(
            Panel        = panel,
            Variable     = label,
            n_increase   = n_inc,
            n_decrease   = n_dec,
            n_nonsig     = n_non,
            median_increase = round(median_inc, 2),
            median_decrease = round(median_dec, 2),
            median_nonsig   = round(median_non, 2),
            p_adj_increase  = round(p_adj_inc, 4),
            p_adj_decrease  = round(p_adj_dec, 4),
            effect_r_increase = round(effect_r_inc, 3),
            effect_r_decrease = round(effect_r_dec, 3),
            # as.character() first: sig_inc is blank for every single row
            # (no attribute distinguishes "increase" sites from anything --
            # a real result, not a bug) so read_csv parses it as logical NA
            # instead of character, and replace_na() errors on the type
            # mismatch without this coercion.
            sig_increase = replace_na(as.character(sig_inc), ""),
            sig_decrease = replace_na(as.character(sig_dec), ""),
            low_coverage = low_cov
        )

    cat("Table S6 assembled:", nrow(table_s6), "rows (", sum(table_s6$Panel == "A: Static watershed attributes"),
        "static attributes +", sum(table_s6$Panel == "B: Co-occurring environmental trends"), "co-occurring trends ).\n")
    cat("BH-significant results (p_adj < 0.05): ",
        sum(table_s6$sig_increase == "*", na.rm = TRUE), "increase-direction,",
        sum(table_s6$sig_decrease == "*", na.rm = TRUE), "decrease-direction.\n")
    cat("Marginal (p_adj < 0.10, flagged with dagger): ",
        sum(table_s6$sig_increase == "†", na.rm = TRUE), "increase-direction,",
        sum(table_s6$sig_decrease == "†", na.rm = TRUE), "decrease-direction.\n")
    cat("Rows flagged low_coverage (sparse attribute data, interpret n's with extra caution): ",
        sum(table_s6$low_coverage), "of", nrow(table_s6), "\n")

    save_table(table_s6, "table_S6_attribute_comparison")
}

# ============================================================
# ASSEMBLE ALL FIVE INTO ONE WORD DOC
# ============================================================

cat("\n================ ASSEMBLING Supplementary_Tables.docx ================\n")

# NOTE: make_ft() is already defined above (SHARED HELPERS section) --
# not redefining it here.
#
# body_add_flextable() (flextable's officer bridge) already turned out to
# be version-sensitive once this session (set_flextable_defaults). Rather
# than trust it blindly across all 4 tables, each table is added through
# add_table_to_doc(), which tries the nicely formatted flextable version
# first and, if THAT specific call errors for any reason, falls back to
# officer's own native body_add_table() -- a data.frame -> Word table
# with no flextable dependency at all. Worst case you get four plainer
# tables instead of four styled ones; either way the run finishes and
# the docx has real data in it instead of crashing on table 4 of 4.
# Display-only trims: drop two low-value columns from the DOCX tables
# (both are diagnostic/audit columns, not results a reader needs to see
# in the table itself) purely to buy back width for tables S2 and S3,
# which are otherwise 13-14 columns wide -- too wide for even the
# widened landscape page at a readable font. The full CSVs (table_s3,
# table_s4 -- unrenamed internal names, see note above) keep every
# column; only these *_display copies feed the Word table.
#   - baseline_n_years: almost always 5 by construction (mean of the
#     first 5 observed years) -- noted in the caption instead of given
#     its own column.
#   - doc_eligible: a TRUE/FALSE already implied by whether the DOC
#     columns are populated for that row -- redundant as a column.
table_s3_display <- table_s3 %>% select(-baseline_n_years)
table_s4_display <- table_s4 %>% select(-doc_eligible)

add_table_to_doc <- function(doc, df, caption, font_size = 8, max_width_in = NULL) {
    doc <- body_add_par(doc, caption, style = "heading 2")

    result <- NULL
    if (flextable_ok) {
        ft <- make_ft(df, font_size = font_size, max_width_in = max_width_in)
        result <- tryCatch({
            flextable::body_add_flextable(doc, ft)
        }, error = function(e) {
            cat("  [", caption, "] flextable insert failed (", conditionMessage(e), ")\n", sep = "")
            cat("  falling back to a plain officer table for this one.\n")
            NULL
        })
    }

    if (is.null(result)) {
        result <- body_add_table(doc, df)
    }

    body_end_section_landscape(result, w = LANDSCAPE_W, h = LANDSCAPE_H)
}

doc <- read_docx() %>%
    body_add_par("Supplementary Tables", style = "heading 1")

usable_width_in <- LANDSCAPE_W - 2 * LANDSCAPE_MARGIN_IN

# NOTE: no table_s2 here -- the full network table (formerly S2) was cut
# by decision. table_s3/s4/s5 are the actual data (unrenamed internally,
# see comment near TABLE S2 heading above); only their captions/filenames
# were bumped to match the new S2-S4 numbering. S2 and S3 (13-14 cols)
# get a smaller font and a forced fit_to_width so they can't run off the
# page; S4 (7 cols) already fits comfortably at the normal size.
doc <- add_table_to_doc(doc, table_s1,
                        "Table S1. Site counts at each stage of trend eligibility filtering for all analytes across the full MacroSheds network (n = 383 sites). Eligibility requires >=10 observed years within a qualifying sub-window containing <=40% missing years. Significance is determined by whether the 95% confidence interval on the Theil-Sen slope excludes zero. CONUS-specific site counts for dissolved organic carbon are reported in the main text.",
                        font_size = 9, max_width_in = usable_width_in)
doc <- add_table_to_doc(doc, table_s3_display,
                        "Table S2. Within-domain site comparison: HBEF, Sleepers River, and Niwot Ridge. Baseline DOC is the mean of the first 5 observed years at each site.",
                        font_size = 7, max_width_in = usable_width_in)
doc <- add_table_to_doc(doc, table_s4_display,
                        "Table S3. Fig. 5/6 biplot site table: quadrant assignment and DOC status. Blank DOC columns indicate the site does not have a usable DOC trend (not DOC-eligible).",
                        font_size = 7, max_width_in = usable_width_in)
doc <- add_table_to_doc(doc, table_s5,
                        "Table S4. Case-study discharge-trend robustness check for the 6 focal sites discussed in the main text, across 4 discharge metrics (q_mean, q_rbi, runoff_ratio, q_cv). overlap_doc and overlap_spcond give the number of years each discharge metric's trend window shares with that site's DOC and specific-conductance trend windows, respectively -- low overlap means the discharge trend was estimated over a different period than the DOC/spCond trends and is a weaker check on whether they're tracking the same thing.",
                        font_size = 8, max_width_in = usable_width_in)
doc <- add_table_to_doc(doc, table_s5_sitelevel,
                        "Table S5. Every site with a significant DOC trend, its domain, and the mean discharge (q_mean) trend status at that same site -- significant increase/decrease, non-significant, or insufficient/no discharge data. Domain is included because significant DOC trends are not evenly spread across the network (see Limitations): several domains contribute more than one significant site.",
                        font_size = 8, max_width_in = usable_width_in)

if (!is.null(table_s6)) {
    doc <- add_table_to_doc(doc, table_s6,
                            "Table S6. Watershed attribute comparison between DOC-increasing, DOC-decreasing, and non-significant sites (Wilcoxon rank-sum tests, CONUS sites with available attribute data only). Benjamini-Hochberg correction was applied separately within each of four families (Panel A/increase, Panel A/decrease, Panel B/increase, Panel B/decrease); p_adj columns reflect this. n_increase/n_decrease/n_nonsig give the actual sample size behind each test, which is small throughout and in some rows very small (as low as 2-3) -- treat significance and effect-size columns accordingly. low_coverage flags variables with especially sparse underlying attribute data. * = p_adj < 0.05, dagger = p_adj < 0.10 (marginal). This table is reported descriptively; it is not used to argue for a specific mechanism in the main text.",
                            font_size = 7, max_width_in = usable_width_in)
}

out_docx <- file.path(DIR_TABLES, "Supplementary_Tables.docx")
print(doc, target = out_docx)
cat("saved:", out_docx, "\n")

cat("\n===== build_supplementary_tables.R complete =====\n")
cat("Tables saved to:", DIR_TABLES, "\n")
cat("\nBEFORE TRUSTING THE OUTPUT, check the console above for:\n")
cat("  1. Any 'MISSING' analyte warnings in Table S4\n")
cat("  2. The Niwot data-availability check (do the 6 excluded sites actually lack data?)\n")
cat("  3. Table S2's 'no trend data' warning, if any (site_code mismatch check)\n")
cat("  4. The Table S3 self-check against published Results numbers (41/32/27/15/12)\n")
cat("  5. Table S5's Q-status summary -- confirm how many sig-DOC sites fall into\n")
cat("     non-significant vs. insufficient/missing Q data before writing the exact\n")
cat("     count into the discharge paragraph\n")
cat("  6. Table S6's BH-significant/marginal counts and low_coverage count -- confirm\n")
cat("     they still match the MgO (p_adj_dec=0.017) and flow-CV (p_adj_dec=0.097)\n")
cat("     results this table was built around before trusting it unattended\n")

