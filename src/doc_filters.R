# DOC data filtering script

#### README ####
# The following script will perform filtering
# for DOC data. It will filter data
# according to rough data coverage filters akin
# to what the main "metrics" script does for the
# discharge and climate data.

#remove all existing variables
rm(list=ls())

#### Load packages ####
library(here)
source(here('src', 'setup.R'))

#### Load data ####

# Annual volume weighted means
doc_annual_vwm <- readRDS("data_working/DOC_VWM_annual.rds")

# Monthly volume weighted means
doc_monthly_vwm <- readRDS("data_working/DOC_VWM_monthly.rds")

## Good data filtering

# Thresholds (edit here)
MIN_MONTHS    <- 6   # e.g., require >=1 DOC obs in at least 6 months of the WY
MIN_TOTAL_OBS <- 2   # e.g., require >=2 total DOC samples in that WY

# doc_monthly_vwm columns:
# site_code, ws_area_ha, water_year, month, monthly_vwm_mgL, n_of_obs_chem, monthly_vwm_mgLha

# 1) Monthly coverage flags (Oct–Sep water-year frame)
doc_month_flags <- doc_monthly_vwm %>%
    transmute(
        site_code,
        water_year,
        month = as.integer(month),
        n_obs  = n_of_obs_chem
    ) %>%
    complete(site_code, water_year, month = 1:12, fill = list(n_obs = 0)) %>%
    pivot_wider(names_from = month, values_from = n_obs) %>%
    # reorder months to Oct–Sep (10,11,12,1..9)
    select(site_code, water_year, `10`, `11`, `12`, `1`, `2`, `3`, `4`, `5`, `6`, `7`, `8`, `9`) %>%
    mutate(
        across(c(`10`,`11`,`12`,`1`,`2`,`3`,`4`,`5`,`6`,`7`,`8`,`9`),
               ~ as.integer(.x >= 1),
               .names = "flag_{col}"),
        flag_months = rowSums(across(starts_with("flag_")))
    ) %>%
    select(site_code, water_year, flag_months)

# 2) Total observations per site-year
doc_site_totals <- doc_monthly_vwm %>%
    transmute(
        site_code,
        water_year,
        n_obs = n_of_obs_chem
    ) %>%
    group_by(site_code, water_year) %>%
    summarize(total_obs = sum(n_obs, na.rm = TRUE), .groups = "drop")

# 3) Keep site-years that pass BOTH rules
good_years <- doc_month_flags %>%
    inner_join(doc_site_totals, by = c("site_code","water_year")) %>%
    filter(flag_months >= MIN_MONTHS, total_obs >= MIN_TOTAL_OBS) %>%
    select(site_code, water_year)

# 4) Apply to annual DOC VWM
# If not loaded, uncomment the readRDS line at the top
doc_annual_vwm_filtered <- doc_annual_vwm %>%
    semi_join(good_years, by = c("site_code","water_year"))

# 5) Quick sanity counts (optional)
message("All annual site-years: ", nrow(doc_annual_vwm))
message("Good annual site-years: ", nrow(doc_annual_vwm_filtered))
doc_annual_vwm_filtered %>%
    count(site_code, name = "n_good_years") %>%
    arrange(desc(n_good_years)) %>%
    print(n = 20)


## Zipper (coverage) plot -------------------------------------------------
# Build durations **from the good years** (what your title implies)
doc_duration <- good_years %>%
    group_by(site_code) %>%
    summarize(
        start_year = min(water_year),
        end_year   = max(water_year),
        n_years    = n(),
        .groups = "drop"
    ) %>%
    arrange(desc(n_years)) %>%
    mutate(site_code = fct_rev(factor(site_code, levels = site_code)))  # flip order for plotting

doc_zipper <- ggplot(doc_duration,
                     aes(x = start_year, xend = end_year,
                         y = site_code,  yend = site_code)) +
    geom_segment(linewidth = 0.6) +
    labs(
        title = paste0("DOC data coverage across sites meeting thresholds (≥",
                       MIN_TOTAL_OBS, " obs & ≥", MIN_MONTHS, " months per WY)"),
        x = "Water Year",
        y = "Site Code"
    ) +
    theme_minimal() +
    theme(
        axis.text.x = element_text(size = 10),
        axis.text.y = element_text(size = 6, color = "black"),
        panel.grid = element_blank(),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.25),
        axis.ticks.x = element_line(color = "black")
    )

print(doc_zipper)
# ggsave(here("figures/doc_zipper_plot.png"), plot = doc_zipper, width = 8, height = 10, dpi = 300)


############### Filtering #######################

# ===============================
# DOC filtering: 11-year window
# Rule: ≥5 years within window, and each counted year has ≥2 DOC samples
# Inputs:
#   - data_working/DOC_VWM_annual.rds
#       columns: site_code, ws_area_ha, water_year, annual_vwm_mgL, n_of_obs_chem, annual_vwm_mgLha
#   - data_working/DOC_VWM_monthly.rds
#       columns: site_code, ws_area_ha, water_year, month, monthly_vwm_mgL, n_of_obs_chem, monthly_vwm_mgLha
# Outputs:
#   - data_working/DOC_site_years_eligible.rds        (site-years with ≥2 obs)
#   - data_working/DOC_annual_VWM_filtered.rds        (annual VWM limited to good sites/years in window)
#   - data_working/DOC_11yr_avg_VWM.rds               (per-site averages over the window, with years used)
#   - (optional) zipper plot object `doc_zipper_11yr`
# ===============================

# Clean workspace (optional if you’re running standalone)
# rm(list = ls())

# ---- Packages & small helpers ----
library(tidyverse)
library(here)
library(forcats)

# ---- Load data ----
doc_annual_vwm  <- readRDS(here("data_working", "DOC_VWM_annual.rds"))
doc_monthly_vwm <- readRDS(here("data_working", "DOC_VWM_monthly.rds"))

# ---- Parameterize the 11-year window & per-year minimum ----
target_years         <- 2010:2020     # inclusive 11-year window
min_years_for_site   <- 5             # ≥ 5 years within the window
min_obs_per_year     <- 2             # ≥ 2 DOC samples in a water year

# ---- Define *eligible* site-years: those with ≥2 DOC samples in a WY ----
# Use the monthly file (sum the monthly counts per WY)
doc_site_years <- doc_monthly_vwm %>%
    group_by(site_code, water_year) %>%
    summarize(total_obs = sum(n_of_obs_chem, na.rm = TRUE), .groups = "drop") %>%
    filter(total_obs >= min_obs_per_year) %>%
    select(site_code, water_year)

# Save for transparency/debugging
saveRDS(doc_site_years, here("data_working", "DOC_site_years_eligible.rds"))

message("Eligible site-years (>= ", min_obs_per_year, " obs): ", nrow(doc_site_years))

# ---- Identify good sites under the 11-year rule ----
good_sites <- doc_site_years %>%
    filter(water_year %in% target_years) %>%
    group_by(site_code) %>%
    summarize(n_years_in_window = n_distinct(water_year), .groups = "drop") %>%
    filter(n_years_in_window >= min_years_for_site) %>%
    pull(site_code)

message("Sites meeting 11-year rule (>= ", min_years_for_site, " eligible years in window): ", length(good_sites))

# ---- Filter the annual VWM to those sites and the window ----
doc_annual_vwm_filtered <- doc_annual_vwm %>%
    filter(site_code %in% good_sites,
           water_year %in% target_years)

# Save filtered annual data
saveRDS(doc_annual_vwm_filtered, here("data_working", "DOC_annual_VWM_filtered.rds"))

message("Filtered annual rows kept: ", nrow(doc_annual_vwm_filtered))

# ---- Compute per-site 11-year average (over whatever eligible years they have in the window) ----
doc_11yr_avg_vwm <- doc_annual_vwm_filtered %>%
    group_by(site_code) %>%
    summarize(
        n_years_used     = n_distinct(water_year),
        avg_11yr_doc_vwm = mean(annual_vwm_mgL, na.rm = TRUE),
        .groups = "drop"
    ) %>%
    arrange(desc(n_years_used), site_code)

# Safety check: enforce the ≥5-year rule
stopifnot(all(doc_11yr_avg_vwm$n_years_used >= min_years_for_site))

# Save the per-site 11-yr averages
saveRDS(doc_11yr_avg_vwm, here("data_working", "DOC_11yr_avg_VWM.rds"))

# Quick peek
print(doc_11yr_avg_vwm, n = 20)

# ---- (Optional) Zipper plot of coverage for *eligible* years within the window ----
# This shows each site's earliest/latest eligible year within the target window.
doc_duration <- doc_site_years %>%
    filter(water_year %in% target_years,
           site_code %in% good_sites) %>%
    group_by(site_code) %>%
    summarize(
        start_year = min(water_year),
        end_year   = max(water_year),
        n_years    = n_distinct(water_year),
        .groups = "drop"
    ) %>%
    arrange(desc(n_years)) %>%
    mutate(site_code = fct_rev(factor(site_code, levels = site_code)))

stopifnot(nrow(doc_duration) > 0)

# Order sites by coverage (n_years), most to least
doc_duration <- doc_duration %>%
    arrange(desc(n_years), site_code) %>%
    mutate(site_code = forcats::fct_rev(factor(site_code, levels = site_code)))

doc_zipper_11yr <- ggplot(doc_duration) +
    geom_segment(aes(x = start_year, xend = end_year,
                     y = site_code,  yend = site_code),
                 linewidth = 0.7) +
    geom_point(aes(x = start_year, y = site_code), size = 0.7) +
    geom_point(aes(x = end_year,   y = site_code), size = 0.7) +
    scale_x_continuous(limits = c(min(target_years), max(target_years)),
                       breaks = seq(min(target_years), max(target_years), by = 2)) +
    guides(y = guide_axis(check.overlap = TRUE)) +
    labs(
        title = paste0("DOC coverage in ", min(target_years), "–", max(target_years),
                       " for sites meeting rule (≥", min_years_for_site,
                       " yrs with ≥", min_obs_per_year, " obs/yr)"),
        x = "Water Year",
        y = "Site Code"
    ) +
    theme_minimal() +
    theme(
        axis.text.x = element_text(size = 9),
        axis.text.y = element_text(size = 6),
        panel.grid  = element_blank(),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.3),
        axis.ticks.x = element_line(color = "black")
    )

print(doc_zipper_11yr)
# ggsave(here("figures/doc_zipper_window_11.png"),
#        plot = doc_zipper_11yr, width = 8, height = 10, dpi = 300)







######## Everything below is OLD #################


#### Best Data Range ####

# Start from doc_site_years, which has REAL sampled years
site_year_expanded <- doc_site_years %>%
    select(site_code, water_year)  # Only need site and water_year

# Create 5-year windows
min_year <- min(site_year_expanded$water_year)
max_year <- max(site_year_expanded$water_year)
window_starts <- min_year:(max_year - 4)  # (max - 4) because it's 5-year windows

# Count sites with full coverage in each window
window_summary_full <- map_dfr(window_starts, function(start_yr) {
    end_yr <- start_yr + 4
    target_years <- start_yr:end_yr

    sites_with_full_coverage <- site_year_expanded %>%
        filter(water_year %in% target_years) %>%
        group_by(site_code) %>%
        summarize(n_years = n_distinct(water_year)) %>%
        filter(n_years == 5) %>%  # Exactly 5 years covered
        pull(site_code)

    tibble(
        window = paste0(start_yr, "–", end_yr),
        start_year = start_yr,
        end_year = end_yr,
        n_sites_full_coverage = length(sites_with_full_coverage)
    )
})

# View best 5-year window
best_window5_full <- window_summary_full %>%
    arrange(desc(n_sites_full_coverage)) %>%
    slice(1)

print(best_window5_full)
# 2011-2015 has 39 sites out of 99

target_years <- 2011:2015

# Identify good sites with full coverage in 2011–2015
good_sites <- site_year_expanded %>%
    filter(water_year %in% target_years) %>%
    group_by(site_code) %>%
    summarize(n_years = n_distinct(water_year)) %>%
    filter(n_years == 5) %>%
    pull(site_code)

# Filter annual VWM data to these good sites and years
doc_annual_vwm_clean <- doc_annual_vwm %>%
    filter(site_code %in% good_sites,
           water_year %in% target_years)

# Calculate the 5-year average DOC VWM for each site
doc_5yr_avg_vwm <- doc_annual_vwm_clean %>%
    group_by(site_code) %>%
    summarize(avg_5yr_doc_vwm = mean(annual_DOC_vwm_mgL, na.rm = TRUE))

# Export filtered data.
#saveRDS(doc_5yr_avg_vwm, "data_working/doc_5yr_avg_VWM.rds")


# make zipper plot with 5 yr window
doc_zipper_window_5 <- ggplot(doc_duration, aes(x = start_year, xend = end_year,
                                                y = site_code, yend = site_code)) +
    geom_rect(aes(xmin = 2011, xmax = 2015, ymin = -Inf, ymax = Inf),
              fill = "steelblue", alpha = 0.01, inherit.aes = FALSE) +
    geom_segment(linewidth = 0.6) +
    annotate("text", x = min(doc_duration$start_year), y = 0,
             label = paste0("best 5 yr coverage = ", best_window5_full$n_sites_full_coverage, " sites"),
             color = "blue", size = 5, hjust = 0, vjust = -1) +
    scale_y_discrete(limits = rev) +  # this flips the y-axis
    labs(title = "DOC data coverage across sites with at least 2 observations per year",
         x = "Water Year",
         y = "Site Code") +
    theme_minimal() +
    theme(
        axis.text.x = element_text(size = 10),
        axis.text.y = element_text(size = 6, color = "black"),
        panel.grid = element_blank(),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.25),
        axis.ticks.x = element_line(color = "black")
    )
doc_zipper_window_5


ggsave(here("figures/doc_zipper_window_5.png"),
       plot = doc_zipper_window_5, width = 8, height = 6, dpi = 300)


#########################################################

# Now to filter for data density (i.e., minimum 10 years of
# data for trend analysis).
doc_years <- doc_mos_yrs_trim %>%
    group_by(site_code) %>%
    mutate(years = length(unique(water_year)),
           start = min(water_year),
           end = max(water_year))

# And trim down only to sites with sufficient data.
doc_yrs_trim <- doc_years %>%
    # First filter = 10 years minimum
    filter(years >= 10) %>% # down to 693 site-years
    # And perform calculations for data coverage
    mutate(duration = end - start) %>%
    mutate(coverage = years/duration) %>%
    # Second filter = 60% of data present
    filter(coverage > 0.6) %>%
    select(site_code, water_year) # down to 631 site-years


# Finally merge with annual vwm data.
doc_annual_vwm_filtered <- left_join(doc_yrs_trim, doc_annual_vwm,
                                   by = c("site_code",
                                          "water_year"))
# No loss of data.

# Export filtered data.
#saveRDS(doc_annual_vwm_filtered, "data_working/doc_annual_VWM_good.rds")

## Monthly #####

# Next working on filters for monthly-level data.
# Using the monthly dataset, let's count observations per month
# and trim down to >1 obs. per month.
doc_mos_trim <- doc_monthly_vwm %>%
    select(site_code, year, month, n_obs) %>%
    filter(n_obs >= 1)

# Now to filter for data density (i.e., minimum 10 years of
# data for trend analysis).
doc_moyears <- doc_mos_trim %>%
    group_by(site_code, month) %>%
    mutate(years = length(unique(year)),
           start = min(year),
           end = max(year)) %>%
    ungroup()

# And trim down only to sites with sufficient data.
doc_moyrs_trim <- doc_moyears %>%
    # First filter = 10 years minimum
    filter(years >= 10) %>% # 856 site-months of data remaining
    # And perform calculations for data coverage
    mutate(duration = end - start) %>%
    mutate(coverage = years/duration) %>%
    # Second filter = 60% of data present
    filter(coverage > 0.6) %>%
    select(site_code, year, month) # 856 site-months remaining

# Finally merge with annual vwm data.
doc_monthly_vwm_filtered <- left_join(doc_moyrs_trim, doc_monthly_vwm,
                                    by = c("site_code",
                                           "year", "month"))
# This drops us from 10045 site-months to 7288 site-months or
# a 27% loss of data.

# Export filtered data.
#saveRDS(doc_monthly_vwm_filtered, "data_working/doc_monthly_VWM_good.rds")



############    Sensitivity Analysis   #############

# Get all 10-year windows
min_year <- min(doc_site_years$water_year)
max_year <- max(doc_site_years$water_year)
window_starts <- min_year:(max_year - 9)

# Count number of unique sites in each window (any observation in any year)
window_summary_10yr_any <- map_dfr(window_starts, function(start_yr) {
    end_yr <- start_yr + 9
    sites_in_window <- doc_site_years %>%
        filter(water_year >= start_yr, water_year <= end_yr) %>%
        distinct(site_code) %>%
        pull(site_code)

    tibble(
        window = paste0(start_yr, "–", end_yr),
        start_year = start_yr,
        end_year = end_yr,
        n_sites = length(unique(sites_in_window))
    )
})

# View best 10-year window
best_window_10yr_any <- window_summary_10yr_any %>%
    arrange(desc(n_sites)) %>%
    slice(1)

print(best_window_10yr_any)
### going to move forward with 2010-2020 (even though that is 11 years)



# Helper function for counting qualifying sites
count_sites <- function(data, target_years, required_years) {
    data %>%
        filter(water_year %in% target_years) %>%
        group_by(site_code) %>%
        summarize(n_years = n_distinct(water_year), .groups = "drop") %>%
        filter(n_years >= required_years) %>%
        pull(site_code) %>%
        unique() %>%
        length()
}

# Define year windows
years_5 <- 2011:2015
years_11 <- 2010:2020

# Count sites under each rule
strategy_counts <- tibble(
    strategy = c("A: Strict 5-year (5/5)",
                 "B: Relaxed 5-year (3/5)",
                 "C: 10-year loose (5/11)",
                 "D: 10-year moderate (8/11)",
                 "E: 10-year strict (11/11)"),
    n_sites = c(
        count_sites(doc_site_years, years_5, 5),
        count_sites(doc_site_years, years_5, 3),
        count_sites(doc_site_years, years_11, 5),
        count_sites(doc_site_years, years_11, 8),
        count_sites(doc_site_years, years_11, 11)
    )
)

strategy_counts

#### identify new target sites and calc VWM averages

# Define window and rule
target_years <- 2010:2020       # inclusive (11 years)
min_years_for_site <- 5         # require ≥5 years within the window
min_obs_per_year   <- 2         # already enforced upstream in doc_site_years

# Identify "good" sites: ≥2 obs in ≥5 of 11 years (via doc_site_years)
good_sites <- doc_site_years %>%
    filter(water_year %in% target_years) %>%
    group_by(site_code) %>%
    summarize(n_years = n_distinct(water_year), .groups = "drop") %>%
    filter(n_years >= min_years_for_site) %>%
    pull(site_code)

# Filter annual VWM data to these good sites and years
doc_annual_vwm_clean <- doc_annual_vwm %>%
    filter(site_code %in% good_sites,
           water_year %in% target_years)

# Calculate average DOC VWM for each site over 2010–2020
# Include the number of years used (for transparency)
doc_11yr_avg_vwm <- doc_annual_vwm_clean %>%
    group_by(site_code) %>%
    summarize(
        n_years_used      = n_distinct(water_year),
        avg_11yr_doc_vwm  = mean(annual_DOC_vwm_mgL, na.rm = TRUE),
        .groups = "drop"
    ) %>%
    arrange(desc(n_years_used), site_code)

# Safety check: ensure all retained sites meet the ≥5-year rule
stopifnot(all(doc_11yr_avg_vwm$n_years_used >= min_years_for_site))

# Export
saveRDS(doc_11yr_avg_vwm, "data_working/doc_11yr_avg_VWM.rds")


# End of script.
