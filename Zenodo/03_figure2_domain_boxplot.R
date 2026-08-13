# ============================================================
# 03_figure2_domain_boxplot.R  (produces manuscript Figure 2)
#
# purpose
#   5 stacked panels sharing one x-axis of domains ("watersheds"),
#   sorted left -> right by descending median DOC.
#     1. atm SO4 deposition           (box, log y)
#     2. VWM DOC                      (box, log y)   <- defines sort order
#     3. VWM pH                       (box, linear y)
#     4. VWM spCond                   (box, log y)
#     5. years of DOC record (bars), longest-running qualifying site per
#        domain, with a dashed reference line at the 10-yr trend-
#        eligibility threshold; carries the domain x-axis labels
#   Boxes/bars are filled with a 6-region palette (zone_color below).
#   There is NO faceting by region -- one continuous x-axis, on purpose,
#   so region color can visibly scatter (or not) across the DOC ranking.
#   A small schematic region-color key sits in its own row at the top of
#   the stack -- a legend, not a map.
#
# row/column definition ("watershed")
#   Physically co-located sub-catchments within one experimental domain
#   (e.g. HBEF's 9 gauged watersheds) are lumped into ONE column per
#   domain. NEON stays split by individual site_code -- those sites are
#   geographically scattered across the continent, not one physical
#   watershed, so lumping them would misrepresent their region
#   assignment. catalina_jemez is kept as one domain. NEON's WALK is
#   excluded (co-located with walker_branch, ~67-196m away -- same
#   physical stream).
#
# eligibility
#   A row appears ONLY if it has >=1 site with >=MIN_YEARS_DOC years of
#   DOC data -- DOC is the sort key, so a row with no qualifying DOC data
#   has no defensible x-position.
#   Per analyte, per site: >=MIN_YEARS_ANALYTE years of that analyte's own
#   annual data to count toward that row for that analyte specifically
#   (independent-per-analyte rule).
#
# box construction
#   - >=3 qualifying sites -> "between-site" box: 5-number summary of
#     those sites' own per-site medians. One point per site, so every
#     site counts equally regardless of how many years it has (a
#     40-year site and a 3-year site both contribute exactly one
#     number). SOLID box border.
#   - 1-2 qualifying sites -> "pooled-annual" box: 5-number summary of
#     the RAW annual values pooled across those 1-2 sites' qualifying
#     years. This is the only variability the data actually supports
#     when there's just one site (its own interannual spread); with
#     exactly 2 sites it necessarily mixes between-site and
#     within-site variability -- a real limitation, not hidden. DASHED
#     box border, so a reader can tell at a glance that these boxes
#     mean something different from the solid ones.
#   Every row+analyte combination with >=1 qualifying site gets a real
#   box. A row+analyte with ZERO qualifying sites renders as a blank gap
#   in that panel (no box, no placeholder) -- the intended behavior for
#   missing data.
#
#   The DRAWN whisker for pooled-annual boxes is capped at Q1/Q3 (IQR
#   only, no whisker beyond the box). A pooled-annual box's whisker would
#   otherwise span that site's raw min/max across YEARS (including any
#   single anomalous dilute/low-flow year), while a between-site
#   whisker spans the min/max of per-site MEDIANS -- already a robust
#   statistic, rarely extreme. Comparing a raw-year whisker to a
#   robust-median whisker on the same axis would make 1-2 site domains
#   look far more variable than >=3 site domains, which would be an
#   artifact of construction, not a real geographic signal. The true
#   min/max are untouched in row_analyte_summary's lo/hi columns, just
#   not rendered, so the y-axis range (analyte_y_scale below) doesn't
#   stretch to fit a value that isn't drawn.
#
# aggregation
#   - Per site: median of that site's own annual VWM values across its
#     qualifying years (VWM = discharge-weighted mean, already computed
#     upstream in *_annual.rds -- no new aggregation decision here).
#   - Sort key = the DOC "med" field (median of the row's site-level DOC
#     medians for >=3-site rows; median of pooled annual DOC values for
#     1-2 site rows) -- NOT the mean. Chosen so the statistic that
#     decides a column's x-position is the exact same statistic drawn as
#     that column's own box-median line, always. Concrete reason this
#     matters: HBEF's W8/W9 run 4-7x higher DOC than its other 7 sub-
#     catchments -- a mean-based sort key would get pulled up by those
#     two and could rank HBEF visibly higher than where its own
#     box-median line sits.
#   - Bar height (years-of-record panel) = MAX years of DOC record among
#     a row's DOC-qualifying sites (its longest-running sub-catchment).
#
# aesthetics
#   - Every panel has a visible border (theme_bw-style panel.border) so
#     the 5 panels read as clearly divided, not bleeding into each other.
#   - Faint vertical gridlines run down every panel so a column can be
#     traced from the top panel to its x-axis label 5 panels down.
#   - Boxes have a small display-only minimum height (2.5% of that
#     panel's plotted range) so a genuinely tiny IQR still renders as a
#     visible box instead of an invisible hairline. Does NOT change the
#     underlying q1/q3 values, only where the box edges are drawn.
#   - The schematic region key is its own thin row at the top of the
#     stack (a simple independent scale, 6 tiles in a row).
#   - No title/subtitle/caption is rendered into the PNG -- that
#     explanatory text belongs in the manuscript's own figure caption.
#
# region assignment (assign_zone())
#   Six ad hoc geographic groupings, not a formal ecoregion
#   classification -- shown as a flat legend rather than a map so the
#   figure doesn't imply more spatial precision than the categories
#   actually have. The eastern US is split into three longitude/latitude
#   bands rather than one flat cutoff, because the real north/south
#   divide between "Northeast" and "Southeast & Mid-Atlantic" shifts
#   north as you move east (the Ohio River near Cincinnati sits around
#   39N; the Mason-Dixon/PA-NY line sits around 41N). See assign_zone()
#   for the full band-by-band logic and the Texas/Oklahoma judgment call
#   (kept in Southeast & Mid-Atlantic).
#
# GROUP_BY_REGION (config toggle below, default TRUE)
#   When on, sorts domains by region first, then by descending median
#   DOC within each region, instead of one continuous DOC-only rank.
#   This answers a different question than the continuous rank ("how
#   does DOC rank order sites within a region" vs. "does DOC rank
#   happen to correlate with region at all") -- with regions grouped,
#   same-color boxes are adjacent by construction, so the color becomes
#   more decorative than evidentiary. Both views are available; the
#   output filename encodes which mode produced it. Region-group
#   boundaries are marked with light vertical divider lines in every
#   panel when the toggle is on.
#
# inputs (existing pipeline artifacts)
#   data_working/annual/DOC_annual.rds
#   data_working/annual/pH_annual.rds
#   data_working/annual/spCond_annual.rds
#   data_working/annual/atm_dep_SO4_flux_mean_annual.rds
#
# output
#   figures/paper/region_map_figure/domain_boxplot_by_doc_rank_{grouped_by_region|doc_rank_only}.png
#   figures/paper/region_map_figure/domain_region_map.png (standalone US
#   region map, saved separately from the figure above)
#
# note
#   source(here("src","setup.R")) loads a package that shadows
#   purrr::map() with maps::map() -- same issue documented in
#   11_build_supp_tables.R. purrr::map() is called explicitly where used
#   here to avoid it.
# ============================================================

rm(list = ls())

suppressPackageStartupMessages({
    library(tidyverse)
    library(here)
    library(patchwork)      # stacks the panels with aligned x-axes; also used for
    # the Alaska inset_element() on the CONUS map below
    library(sf)              # small US inset map (region-key section) --
    library(rnaturalearth)   # unlabeled polygons only
    library(rnaturalearthdata)
})
source(here("src", "setup.R"))

# ============================================================
# config
# ============================================================
MIN_YEARS_DOC        <- 3   # per-site eligibility floor, DOC (sort/inclusion variable)
MIN_YEARS_ANALYTE    <- 3   # per-site eligibility floor, all 4 analytes (independent per analyte)
TREND_ELIGIBLE_YEARS <- 10  # reference line in panel 1 -- matches the trend-eligibility
# threshold used elsewhere in this analysis (trend_reason == "ok")

# If TRUE, domains are grouped by region (zone, in zone_order below)
# first, then sorted by descending median DOC WITHIN each region. If
# FALSE, one continuous DOC-only rank that ignores region entirely. See
# the GROUP_BY_REGION header note above for the trade-off -- this is NOT
# a strict improvement over the continuous sort, it answers a different
# question and gives up the "does region predict DOC rank" read that the
# continuous rank makes possible.
GROUP_BY_REGION <- TRUE

fig_dir <- here("figures", "paper", "region_map_figure")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# ============================================================
# load site metadata
# ============================================================
site_data <- ms_load_sites() %>%
    select(site_code, site_fullname, domain, domain_fullname, latitude, longitude) %>%
    distinct()

stopifnot(
    "site_data$site_code must be unique -- a duplicate would silently fan out every join below" =
        !anyDuplicated(site_data$site_code)
)

# ============================================================
# load annual tables (site_code x water_year x value)
# ============================================================
annual_dir <- here("data_working", "annual")

read_annual <- function(path, analyte_name) {
    if (!file.exists(path)) stop("missing annual file: ", path, call. = FALSE)
    x <- readRDS(path)
    req_cols <- c("site_code", "water_year", "value")
    miss <- setdiff(req_cols, names(x))
    if (length(miss) > 0) {
        stop(sprintf("[%s] missing required columns: %s (has: %s)",
                     analyte_name, paste(miss, collapse = ", "), paste(names(x), collapse = ", ")),
             call. = FALSE)
    }
    x %>%
        transmute(
            site_code  = as.character(site_code),
            water_year = as.integer(water_year),
            value      = as.double(value)
        ) %>%
        filter(!is.na(value)) %>%
        distinct(site_code, water_year, .keep_all = TRUE)
}

DOC_annual    <- read_annual(file.path(annual_dir, "DOC_annual.rds"), "DOC")
pH_annual     <- read_annual(file.path(annual_dir, "pH_annual.rds"), "pH")
spCond_annual <- read_annual(file.path(annual_dir, "spCond_annual.rds"), "spCond")
SO4_annual    <- read_annual(file.path(annual_dir, "atm_dep_SO4_flux_mean_annual.rds"), "atm SO4 dep")

annual_tbls   <- list(DOC = DOC_annual, pH = pH_annual, spCond = spCond_annual, SO4 = SO4_annual)
analyte_order <- c("SO4", "DOC", "pH", "spCond")   # panel order, top to bottom under the bar panel
log_analytes  <- c("SO4", "DOC", "spCond")

analyte_ylab <- c(
    SO4    = "Atm SO4 dep.\n(kg S ha-1 yr-1)",
    DOC    = "VWM DOC\n(mg/L)",
    pH     = "VWM pH",
    spCond = "VWM spCond\n(uS/cm)"
)

# ============================================================
# helpers (mostly carried over from ecoregion_spread_map_figure.R)
# ============================================================

sites_at_min_years <- function(annual_tbl, min_years) {
    annual_tbl %>%
        group_by(site_code) %>%
        summarize(n_years = n_distinct(water_year), .groups = "drop") %>%
        filter(n_years >= min_years) %>%
        pull(site_code)
}

n_years_by_site <- function(annual_tbl) {
    annual_tbl %>%
        group_by(site_code) %>%
        summarize(n_years = n_distinct(water_year), .groups = "drop")
}

site_medians <- function(annual_tbl, min_years) {
    annual_tbl %>%
        group_by(site_code) %>%
        filter(n_distinct(water_year) >= min_years) %>%
        summarize(median_value = median(value, na.rm = TRUE), .groups = "drop")
}

assign_zone <- function(lat, lon) {
    case_when(
        lat > 50 & lon < -100                             ~ "Alaska",
        !between(lat, 24, 50) | !between(lon, -125, -66)   ~ "International",
        lon <= -113                                        ~ "Pacific / West Coast",
        # Deep South / Gulf Coast (TX, OK, AR, LA, MS, AL, GA, FL, SC, NC,
        # TN) vs. the upper Midwest/Northern Plains at similar longitude
        # (KS, NE, IA, MO, MN, WI, the Dakotas) -- longitude alone can't
        # separate these (Georgia and Minnesota sit at nearly the same
        # meridian), so this band needs its own latitude cutoff. TX and OK
        # are a real judgment call (both have a Plains-flavored western
        # half) -- kept in Southeast & Mid-Atlantic here, since neither
        # currently has a MacroSheds domain sitting in that western
        # Plains-like part; if one gets added out in the
        # Panhandle/Trans-Pecos, its OWN lon (not the state's average)
        # would already route it to Interior via the lon <= -100 rule a
        # few lines up, regardless of this override.
        between(lon, -100, -87) & lat < 36                 ~ "Southeast & Mid-Atlantic",
        lon <= -87                                         ~ "Interior West & Plains",
        # East of -87: the real south/north divide between "Southeast"
        # and "Interior West & Plains"/"Northeast" shifts north as you
        # move east, so each meridian band below gets its own latitude
        # cutoff instead of one flat number for the whole eastern half of
        # the country. A single cutoff here would misclassify
        # Great-Lakes-latitude places (Michigan, northern Ohio, upstate
        # NY) as Southeast just for being west of the New England
        # meridian. Kansas/Oklahoma sit right at the 36 used above; the
        # Ohio River near Cincinnati sits around 39; the Mason-Dixon
        # Line/PA-NY line further east sits around 41.
        between(lon, -87, -80) & lat < 39                  ~ "Southeast & Mid-Atlantic",
        lon <= -80                                          ~ "Interior West & Plains",
        # East of -80 (PA/NJ/DE/MD/VA/WV through NY/New England): Mid-
        # Atlantic (south of ~41 deg N, roughly the PA/NY line -- PA/MD/
        # DE/VA are the "Mid-Atlantic" the zone name refers to) vs. the
        # Northeast proper (north of it).
        lat < 41                                            ~ "Southeast & Mid-Atlantic",
        TRUE                                                ~ "Northeast"
    )
}

zone_order <- c("Pacific / West Coast", "Interior West & Plains",
                "Southeast & Mid-Atlantic", "Northeast", "Alaska", "International")

zone_color <- c(
    "Pacific / West Coast"     = "#00A0E1",
    "Interior West & Plains"   = "#E6A532",
    "Southeast & Mid-Atlantic" = "#D7642C",
    "Northeast"                = "#5C46B4",
    "Alaska"                   = "#41AFAA",
    "International"            = "#6B6B6B"
)

# ============================================================
# build the row set: domain rows + individually-split NEON rows
# (identical logic to ecoregion_spread_map_figure.R, extended so the
# "any qualifying analyte" union used for row inclusion now includes SO4)
# ============================================================

qualifying_sites_3yr     <- purrr::map(annual_tbls, sites_at_min_years, min_years = MIN_YEARS_ANALYTE)
all_qualifying_sites_3yr <- unique(unlist(qualifying_sites_3yr))

base_domain_rows <- site_data %>%
    filter(site_code %in% all_qualifying_sites_3yr, domain != "neon") %>%
    group_by(domain) %>%
    summarize(
        centroid_lat = mean(latitude, na.rm = TRUE),
        centroid_lon = mean(longitude, na.rm = TRUE),
        .groups = "drop"
    ) %>%
    mutate(zone = assign_zone(centroid_lat, centroid_lon), row_type = "domain") %>%
    rename(row_label = domain)

# NEON stays split by individual site -- see header note. WALK dropped:
# co-located with walker_branch (same physical stream).
neon_rows <- site_data %>%
    filter(domain == "neon", site_code %in% all_qualifying_sites_3yr, site_code != "WALK") %>%
    mutate(zone = assign_zone(latitude, longitude), row_type = "neon_site") %>%
    select(row_label = site_code, centroid_lat = latitude, centroid_lon = longitude, zone, row_type)

all_rows <- bind_rows(base_domain_rows, neon_rows)

stopifnot(
    "row_label must be unique in all_rows -- a duplicate would silently fan out the joins below" =
        !anyDuplicated(all_rows$row_label),
    "zone must never be NA in all_rows -- a row would silently vanish downstream" =
        !anyNA(all_rows$zone)
)

cat(sprintf("\n=== ROW SET: %d domain rows + %d individually-split NEON rows = %d total candidate rows ===\n",
            nrow(base_domain_rows), nrow(neon_rows), nrow(all_rows)))

# site_code -> row_label lookup (domain name, except NEON sites map to
# themselves; WALK is dropped entirely, matching the exclusion above)
site_to_row <- bind_rows(
    site_data %>% filter(domain != "neon") %>% transmute(site_code, row_label = domain),
    site_data %>% filter(domain == "neon", site_code != "WALK") %>% transmute(site_code, row_label = site_code)
) %>%
    filter(row_label %in% all_rows$row_label)

stopifnot(
    "site_to_row$site_code must be unique -- a duplicate would fan out every join below" =
        !anyDuplicated(site_to_row$site_code)
)

# ============================================================
# per-site medians, all 4 analytes (each site's own median across its
# qualifying years, independent per analyte) -- used for the between-site
# box branch below, and for n_points/eligibility counting
# ============================================================
site_medians_long <- bind_rows(
    site_medians(DOC_annual,    MIN_YEARS_ANALYTE) %>% mutate(analyte = "DOC"),
    site_medians(pH_annual,     MIN_YEARS_ANALYTE) %>% mutate(analyte = "pH"),
    site_medians(spCond_annual, MIN_YEARS_ANALYTE) %>% mutate(analyte = "spCond"),
    site_medians(SO4_annual,    MIN_YEARS_ANALYTE) %>% mutate(analyte = "SO4")
) %>%
    inner_join(site_to_row, by = "site_code")

stopifnot(
    "median_value must be > 0 for the 3 log-scaled analytes (SO4/DOC/spCond) -- a non-positive value would silently vanish under log10" =
        site_medians_long %>%
        filter(analyte %in% log_analytes) %>%
        pull(median_value) %>%
        { length(.) == 0 || all(. > 0, na.rm = TRUE) }
)

# ============================================================
# row x analyte summary -- EVERY row+analyte with >=1 qualifying site
# gets a real box, computed one of two ways depending on how many
# independent sites are available (see header note for the reasoning):
#
#   >=3 qualifying sites -> "between_site" box: 5-number summary of
#     those sites' own per-site medians (one point per site).
#
#   1-2 qualifying sites -> "pooled_annual" box: 5-number summary of the
#     RAW annual values pooled across those 1-2 sites' qualifying years.
# ============================================================

n_sites_per_row_analyte <- site_medians_long %>%
    count(row_label, analyte, name = "n_points")

between_site_summary <- site_medians_long %>%
    semi_join(n_sites_per_row_analyte %>% filter(n_points >= 3), by = c("row_label", "analyte")) %>%
    group_by(row_label, analyte) %>%
    summarize(
        n_points = n(),
        q1  = quantile(median_value, 0.25, na.rm = TRUE, type = 7),
        med = median(median_value, na.rm = TRUE),
        q3  = quantile(median_value, 0.75, na.rm = TRUE, type = 7),
        lo  = min(median_value, na.rm = TRUE),
        hi  = max(median_value, na.rm = TRUE),
        .groups = "drop"
    ) %>%
    mutate(box_basis = "between_site")

# raw annual values, long format, restricted to sites that individually
# qualify for that analyte (same MIN_YEARS_ANALYTE floor as
# site_medians_long, via the semi_join against it below) -- so a
# pooled_annual box only ever draws on qualifying years from qualifying
# sites, never a site's sub-threshold partial record
annual_long_qualifying <- bind_rows(
    DOC_annual    %>% mutate(analyte = "DOC"),
    pH_annual     %>% mutate(analyte = "pH"),
    spCond_annual %>% mutate(analyte = "spCond"),
    SO4_annual    %>% mutate(analyte = "SO4")
) %>%
    inner_join(site_to_row, by = "site_code") %>%
    semi_join(site_medians_long %>% select(row_label, analyte, site_code), by = c("row_label", "analyte", "site_code"))

pooled_annual_summary <- annual_long_qualifying %>%
    semi_join(n_sites_per_row_analyte %>% filter(n_points < 3), by = c("row_label", "analyte")) %>%
    group_by(row_label, analyte) %>%
    summarize(
        n_points = n_distinct(site_code),  # sites contributing -- keeps the "(n=X)" label about SITE count, not years
        n_obs    = n(),                     # underlying site-years actually pooled into the box (diagnostic only)
        q1  = quantile(value, 0.25, na.rm = TRUE, type = 7),
        med = median(value, na.rm = TRUE),
        q3  = quantile(value, 0.75, na.rm = TRUE, type = 7),
        lo  = min(value, na.rm = TRUE),
        hi  = max(value, na.rm = TRUE),
        .groups = "drop"
    ) %>%
    mutate(box_basis = "pooled_annual")

row_analyte_summary <- bind_rows(between_site_summary, pooled_annual_summary)

stopifnot(
    "row_analyte_summary must have exactly one row per (row_label, analyte) -- a duplicate means a row/analyte got classified into both box_basis branches" =
        !anyDuplicated(row_analyte_summary %>% select(row_label, analyte))
)

cat("\n=== SANITY CHECK: box basis per analyte (between_site = >=3 sites, pooled_annual = 1-2 sites) ===\n")
print(row_analyte_summary %>% count(analyte, box_basis), n = Inf)

# ============================================================
# panel 1 input: years of DOC record, longest-running qualifying site per row
# ============================================================
doc_years_by_site <- n_years_by_site(DOC_annual) %>%
    filter(site_code %in% sites_at_min_years(DOC_annual, MIN_YEARS_DOC)) %>%
    inner_join(site_to_row, by = "site_code")

row_doc_years <- doc_years_by_site %>%
    group_by(row_label) %>%
    summarize(n_years_doc_max = max(n_years), .groups = "drop")

# ============================================================
# row order: descending median DOC (between-site median-of-medians for
# >=3-site rows; median of pooled annual values for 1-2 site rows -- see
# row_analyte_summary above). Rows with NO qualifying DOC data are
# dropped here (inner_join) -- they have no defensible x-position on a
# DOC-ranked axis, same as the old script's DOC-only figure.
# ============================================================
row_doc_med <- row_analyte_summary %>%
    filter(analyte == "DOC") %>%
    select(row_label, med)

# manual exclusion: panola's median DOC sits ~1.5 orders of magnitude
# below every other row (~0.03 mg/L). Left in, it forces the shared log10
# DOC axis to stretch down another full decade just to show one point,
# compressing every other domain's box into a narrower visual band.
# Same call the old script made for its own DOC-only figure, same reason.
MANUAL_EXCLUDE_DOMAINS <- c("panola")

domain_order_tbl <- all_rows %>%
    inner_join(row_doc_med, by = "row_label") %>%
    filter(!row_label %in% MANUAL_EXCLUDE_DOMAINS)

# GROUP_BY_REGION switches the sort key from "desc(med) alone" to "zone
# (in the fixed zone_order above), then desc(med) within zone." See the
# GROUP_BY_REGION header note above for what this trades away (the
# continuous-rank "does region cluster" read).
if (GROUP_BY_REGION) {
    domain_order_tbl <- domain_order_tbl %>%
        mutate(zone = factor(zone, levels = zone_order)) %>%
        arrange(zone, desc(med))
} else {
    domain_order_tbl <- domain_order_tbl %>%
        arrange(desc(med))
}

domain_order <- domain_order_tbl$row_label
n_domains    <- length(domain_order)
fig_width    <- max(10, n_domains * 0.32)  # computed early -- used for ggsave() width below

# x-positions (1-indexed, matching domain_order) of the boundary
# between one region group and the next, used to draw divider lines in
# every panel below. Empty (no lines drawn) when GROUP_BY_REGION is
# FALSE, since domains aren't grouped by region in that mode.
region_dividers <- if (GROUP_BY_REGION) {
    domain_order_tbl %>%
        mutate(x = row_number()) %>%
        group_by(zone) %>%
        summarize(xmax = max(x), .groups = "drop") %>%
        arrange(xmax) %>%
        pull(xmax) %>%
        head(-1) %>%
        { . + 0.5 }
} else {
    numeric(0)
}

stopifnot(
    "domain_order is empty -- every candidate row lacks qualifying DOC data; check MIN_YEARS_DOC and DOC_annual upstream" =
        n_domains > 0
)

unmatched <- anti_join(all_rows, row_doc_med, by = "row_label")
cat(sprintf(
    "\n=== %d of %d candidate rows have qualifying DOC data and appear in the figure (dropped for no DOC data: %d; manually excluded: %s) ===\n",
    n_domains, nrow(all_rows), nrow(unmatched), paste(MANUAL_EXCLUDE_DOMAINS, collapse = ", ")
))
if (nrow(unmatched) > 0) {
    cat("Rows dropped for lacking qualifying DOC data:\n")
    print(unmatched %>% select(row_label, zone), n = Inf)
}

row_zone_lookup <- all_rows %>% select(row_label, zone) %>% deframe()

# ============================================================
# DISPLAY LABELS -- carried over verbatim from ecoregion_spread_map_figure.R.
# Any row NOT in this table falls back to a title-cased, underscore-to-
# space version of its code, so nothing renders blank. "(n=X)" is the
# number of DOC-qualifying sites contributing to that row's DOC box (the
# same count used for the box_basis split, DOC column specifically).
# ============================================================
row_display_names <- c(
    hjandrews      = "H. J. Andrews EF",
    trout_lake     = "Trout Lake Station",
    boulder        = "Boulder Creek",
    konza          = "Konza Prairie",
    loch_vale      = "Loch Vale",
    niwot          = "Niwot Ridge",
    east_river     = "East River SFA",
    santee         = "Santee EF",
    shale_hills    = "Susquehanna Shale Hills",
    walker_branch  = "Walker Branch",
    plum           = "Plum Island Ecosystems",
    hbef           = "Hubbard Brook EF",
    sleepers       = "Sleepers River",
    bear           = "Bear Brook",
    bonanza        = "Bonanza Creek",
    arctic         = "Arctic",
    krycklan       = "Krycklan CS",
    luquillo       = "Luquillo",
    mcmurdo        = "McMurdo Dry Valleys",
    suef           = "South Umpqua River",
    usgs           = "Black Earth Creek",
    baltimore      = "Baltimore Ecosystem Study LTER",
    calhoun        = "Calhoun Critical Zone Observatory",
    catalina_jemez = "Santa Catalina & Jemez CZO",
    fernow         = "Fernow Experimental Forest",
    krew           = "Kings River Experimental Watersheds (KREW)",
    santa_barbara  = "Santa Barbara Coastal LTER",
    BIGC = "Upper Big Creek",     MART = "Martha Creek",       MCRA = "McRae Creek",
    COMO = "Como Creek",          ARIK = "Arikaree River",      BLDE = "Blacktail Deer Creek",
    WLOU = "West St Louis Creek", PRIN = "Pringle Creek",       BLWA = "Black Warrior River",
    MAYF = "Mayfield Creek",      CARI = "Caribou Creek",       OKSR = "Oksrukuyik Creek",
    CUPE = "Rio Cupeyes"
)

fallback_label <- function(code) str_to_title(str_replace_all(code, "_", " "))

row_n_doc_lookup <- row_analyte_summary %>%
    filter(analyte == "DOC", row_label %in% domain_order) %>%
    select(row_label, n_points) %>%
    deframe()

display_labels <- function(codes) {
    known     <- row_display_names[codes]
    base_name <- ifelse(is.na(known), fallback_label(codes), known)
    sprintf("%s (n=%d)", base_name, row_n_doc_lookup[codes])
}

# ============================================================
# assemble plotting data, all keyed to the SAME row_label factor levels
# (domain_order) so patchwork aligns all panels' x-axes by construction
# ============================================================

row_doc_years_final <- row_doc_years %>%
    filter(row_label %in% domain_order) %>%
    mutate(
        row_label = factor(row_label, levels = domain_order),
        zone      = row_zone_lookup[as.character(row_label)]
    )

stopifnot(
    "every row in domain_order should have a panel-1 n_years value -- a mismatch means the DOC eligibility logic disagrees with itself between row_doc_years and row_doc_med" =
        all(domain_order %in% row_doc_years_final$row_label)
)

box_data <- row_analyte_summary %>%
    filter(row_label %in% domain_order) %>%
    mutate(
        row_label = factor(row_label, levels = domain_order),
        analyte   = factor(analyte, levels = analyte_order),
        zone      = row_zone_lookup[as.character(row_label)],
        # DRAWN whisker bounds, real units. For between_site boxes the
        # whisker legitimately spans the full min-max of per-site MEDIANS
        # -- an already-robust statistic, so it's rarely extreme. For
        # pooled_annual boxes (1-2 sites), the true min/max is that one
        # site's single most anomalous YEAR (e.g. one unusually dilute or
        # low-flow year), not a robust summary -- drawing it as a full
        # whisker next to a between-site box (whose whiskers span
        # medians, not raw years) visually overstates how unusual that
        # domain's spread is. Fix: cap the DRAWN whisker at Q1/Q3 for
        # pooled_annual boxes -- show IQR only, no whisker.
        # True min/max (lo/hi columns above) are untouched in the
        # underlying data, just not drawn here.
        whisker_lo_real = if_else(box_basis == "between_site", lo, q1),
        whisker_hi_real = if_else(box_basis == "between_site", hi, q3),
        plot_q1  = if_else(analyte %in% log_analytes, log10(q1),  q1),
        plot_med = if_else(analyte %in% log_analytes, log10(med), med),
        plot_q3  = if_else(analyte %in% log_analytes, log10(q3),  q3),
        plot_whisker_lo = if_else(analyte %in% log_analytes, log10(whisker_lo_real), whisker_lo_real),
        plot_whisker_hi = if_else(analyte %in% log_analytes, log10(whisker_hi_real), whisker_hi_real)
    )

# minimum VISIBLE box height per analyte (2.5% of that analyte's own
# plotted range) -- display-only padding of the drawn box edges so a
# genuinely tight IQR (several sites/years landing on nearly the same
# value) doesn't render as an invisible hairline. Does NOT change the
# underlying q1/q3 in plot_q1/plot_q3 -- only plot_q1_draw/plot_q3_draw,
# the coordinates actually passed to geom_boxplot, are padded. Note
# analyte_range is now based on the DRAWN whisker bounds (plot_whisker_lo/
# hi), not the true lo/hi -- so a capped-off pooled_annual whisker no
# longer inflates either the box-height floor or (via analyte_y_scale
# below) the axis range for a value that isn't even being drawn.
box_data <- box_data %>%
    group_by(analyte) %>%
    mutate(
        analyte_range  = diff(range(c(plot_whisker_lo, plot_whisker_hi), na.rm = TRUE)),
        min_box_height = analyte_range * 0.025,
        pad_half       = pmax(0, (min_box_height - (plot_q3 - plot_q1)) / 2),
        plot_q1_draw   = plot_q1 - pad_half,
        plot_q3_draw   = plot_q3 + pad_half
    ) %>%
    ungroup()

# ============================================================
# per-analyte y-axis (breaks/labels computed from real, untransformed
# values so ticks show real units, not raw log10 numbers). Uses the
# DRAWN whisker bounds (whisker_lo_real/whisker_hi_real), not the true
# lo/hi -- a pooled_annual box's hidden extreme year no longer stretches
# the shared axis for a value nothing on the panel actually shows.
# ============================================================
analyte_y_scale <- function(analyte_name, log_scale, axis_label) {
    raw_vals <- c(
        box_data %>% filter(analyte == analyte_name) %>% pull(whisker_lo_real),
        box_data %>% filter(analyte == analyte_name) %>% pull(whisker_hi_real)
    )
    raw_vals <- raw_vals[!is.na(raw_vals)]
    if (log_scale) raw_vals <- raw_vals[raw_vals > 0]

    if (length(raw_vals) == 0) {
        stop(sprintf("analyte_y_scale(): no real %s values found among domain_order rows -- can't compute a y-axis range", analyte_name))
    }

    if (log_scale) {
        breaks_real  <- scales::breaks_log(n = 6)(range(raw_vals))
        breaks_pos   <- log10(breaks_real)
        plot_range   <- range(log10(raw_vals))
        break_labels <- scales::label_number(accuracy = NULL, big.mark = "", drop0trailing = TRUE)(breaks_real)
    } else {
        breaks_pos   <- scales::breaks_extended(n = 6)(range(raw_vals))
        plot_range   <- range(raw_vals)
        break_labels <- scales::label_number(accuracy = NULL, big.mark = "", drop0trailing = TRUE)(breaks_pos)
    }

    pad <- diff(plot_range) * 0.08
    list(
        scale = scale_y_continuous(
            name   = axis_label,
            breaks = breaks_pos,
            labels = break_labels,
            limits = plot_range + c(-pad, pad),
            expand = expansion(mult = 0)
        ),
        breaks = breaks_pos
    )
}

# shared panel styling: visible border on every panel + faint vertical
# gridlines so a column can be traced from the top panel to its x-axis
# label several panels down. Horizontal gridlines are left off since
# each panel already draws its own reference lines at its y-axis breaks.
panel_frame_theme <- function(show_x_labels) {
    theme_bw(base_size = 9) +
        theme(
            panel.grid.major.y = element_blank(),
            panel.grid.minor   = element_blank(),
            panel.grid.major.x = element_line(color = "grey88", linewidth = 0.2),
            panel.border       = element_rect(color = "grey35", fill = NA, linewidth = 0.5),
            axis.title.y       = element_text(face = "bold", size = 12),
            axis.text.y        = element_text(size = 9),
            axis.title.x       = element_blank(),
            # angled (not vertical) -- easier to read than straight-up
            # 90-degree text, still compact enough not to need much more
            # vertical room than fully vertical labels would
            axis.text.x        = if (show_x_labels) element_text(angle = 45, hjust = 1, vjust = 1, size = 7.5) else element_blank(),
            axis.ticks.x       = if (show_x_labels) element_line(color = "grey50") else element_blank(),
            plot.margin        = margin(t = 1, r = 8, b = 1, l = 5.5)
        )
}

# ============================================================
# panel builder (panels 2-5: SO4 / DOC / pH / spCond)
# ============================================================
build_panel <- function(analyte_name, log_scale, axis_label, show_x_labels = FALSE) {

    ax <- analyte_y_scale(analyte_name, log_scale, axis_label)
    bx <- box_data %>% filter(analyte == analyte_name)

    p <- ggplot() +
        geom_hline(yintercept = ax$breaks, color = "grey88", linewidth = 0.25)

    # Region-group divider lines (only when GROUP_BY_REGION is TRUE and
    # there's more than one group) -- drawn before the boxes so they sit
    # behind the data, not on top of it. This is the visual cue that
    # domains are grouped by region, since fill color alone becomes
    # redundant with adjacency once grouped.
    if (length(region_dividers) > 0) {
        p <- p + geom_vline(xintercept = region_dividers, color = "grey55",
                            linewidth = 0.4, linetype = "22")
    }

    if (nrow(bx) > 0) {
        # geom_boxplot(stat = "identity") draws box/whiskers/median directly
        # from pre-computed summary stats (ymin/lower/middle/upper/ymax) --
        # standard ggplot2 mechanism for "I already have the 5-number
        # summary, just draw it." linetype encodes box_basis (solid =
        # between-site, dashed = pooled-annual). ymin/ymax use the CAPPED
        # whisker bounds (plot_whisker_lo/hi), not the true lo/hi -- for
        # pooled_annual boxes those are equal to Q1/Q3, so no whisker
        # extends beyond the box at all (IQR only; see box_data comments).
        #
        # KNOWN geom_boxplot QUIRK, worked around below: the median tick
        # shares the SAME linetype aesthetic as the box border. For a
        # dashed (pooled_annual) box, that means the median line itself
        # renders dashed too -- and depending on where the dash pattern's
        # phase lands relative to the box width, the visible dash can
        # cover only part of it, looking like a broken/half-length median
        # bar rather than a clean tick. Fix: draw the median as its own
        # separate, always-solid geom_segment
        # layered on top of the box, instead of relying on geom_boxplot's
        # built-in median line at all.
        p <- p +
            geom_boxplot(
                data = bx,
                aes(x = row_label, ymin = plot_whisker_lo, lower = plot_q1_draw, middle = plot_med,
                    upper = plot_q3_draw, ymax = plot_whisker_hi, fill = zone, linetype = box_basis),
                stat = "identity", width = 0.62, color = "grey25", linewidth = 0.35,
                alpha = 0.9, fatten = 0  # fatten=0 -> built-in median tick has zero linewidth (invisible); drawn separately below
            ) +
            geom_segment(
                data = bx,
                aes(x = as.numeric(row_label) - 0.31, xend = as.numeric(row_label) + 0.31,
                    y = plot_med, yend = plot_med),
                color = "grey10", linewidth = 0.55, linetype = "solid", inherit.aes = FALSE
            )
    }

    p +
        scale_fill_manual(values = zone_color, guide = "none") +
        scale_linetype_manual(values = c(between_site = "solid", pooled_annual = "dashed"), guide = "none") +
        scale_x_discrete(limits = domain_order, labels = display_labels, drop = FALSE) +
        ax$scale +
        panel_frame_theme(show_x_labels)
}

# spCond is not the bottom panel (years-of-record is, see below), so it
# doesn't carry the domain x-axis labels; show_x_labels defaults to
# FALSE for all four analyte panels.
p_so4    <- build_panel("SO4",    log_scale = TRUE,  axis_label = unname(analyte_ylab["SO4"]))
p_doc    <- build_panel("DOC",    log_scale = TRUE,  axis_label = unname(analyte_ylab["DOC"]))
p_ph     <- build_panel("pH",     log_scale = FALSE, axis_label = unname(analyte_ylab["pH"]))
p_spcond <- build_panel("spCond", log_scale = TRUE,  axis_label = unname(analyte_ylab["spCond"]))

# ============================================================
# years-of-DOC-record panel (bars) + 10-yr eligibility reference line --
# the bottom panel in the stack. Carries the domain x-axis labels.
# ============================================================
years_max_y <- max(row_doc_years_final$n_years_doc_max, na.rm = TRUE)

# the "10-yr eligibility" label used to sit INSIDE the panel at a fixed
# x-position -- fragile, because whether that spot is actually empty
# depends entirely on how tall the nearby bars happen to be (it landed on
# top of a bar in the real run). Fixed properly this time: a secondary
# y-axis on the right with ONE break, at y = TREND_ELIGIBLE_YEARS, labeled
# with the text. Secondary-axis labels always render in the panel's
# margin, never over the data, regardless of bar heights -- not a
# guess-and-check position.
p_years <- ggplot(row_doc_years_final, aes(x = row_label, y = n_years_doc_max, fill = zone)) +
    geom_col(width = 0.7, color = "grey30", linewidth = 0.2) +
    { if (length(region_dividers) > 0) {
        geom_vline(xintercept = region_dividers, color = "grey55",
                   linewidth = 0.4, linetype = "22")
    } } +
    geom_hline(yintercept = TREND_ELIGIBLE_YEARS, linetype = "dashed", color = "black", linewidth = 0.6) +
    scale_fill_manual(values = zone_color, guide = "none") +
    scale_x_discrete(limits = domain_order, labels = display_labels, drop = FALSE) +
    scale_y_continuous(
        name   = "DOC Record Length\n(yrs) ",
        expand = expansion(mult = c(0, 0.08)),
        sec.axis = sec_axis(~., breaks = TREND_ELIGIBLE_YEARS,
                            labels = sprintf("%d-yr\neligibility for\ntrend analysis", TREND_ELIGIBLE_YEARS))
    ) +
    theme_bw(base_size = 9) +
    theme(
        # now the bottom panel -- carries the domain x-axis labels, angled
        # to match every other tilted-label panel in the figure (see
        # panel_frame_theme() above)
        axis.text.x         = element_text(angle = 45, hjust = 1, vjust = 1, size = 7.5),
        axis.ticks.x        = element_line(color = "grey50"),
        axis.title.x        = element_blank(),
        axis.title.y        = element_text(face = "bold", size = 12),
        axis.text.y         = element_text(size = 9),
        axis.title.y.right  = element_blank(),
        axis.text.y.right   = element_text(size = 8.5, lineheight = 0.85),
        panel.grid.minor    = element_blank(),
        panel.grid.major.x  = element_line(color = "grey88", linewidth = 0.2),
        panel.grid.major.y  = element_line(color = "grey92", linewidth = 0.2),
        panel.border        = element_rect(color = "grey35", fill = NA, linewidth = 0.5),
        plot.margin         = margin(t = 1, r = 14, b = 1, l = 5.5)  # r bumped 8->14 to give the
        # larger (8.5pt, was 6.5pt) 3-line eligibility label enough margin room not to clip
    )

# ============================================================
# region key -- flat swatch legend (color square + label, multiple per
# row), not a labeled map: the 6 zones are ad hoc geographic groupings,
# not a formal ecoregion classification, so a labeled map would overclaim
# geographic precision.
#
# The small US region map built further down is a separate, unlabeled
# companion to this legend (no per-region text labels of its own, since
# the flat legend already provides them) -- pure visual context for which
# colored blob is roughly where, not a second source of labels to keep
# in sync. It's saved as its own separate PNG rather than spliced into
# this figure (see the "save the US region map SEPARATELY" section
# further down), so this legend stands alone as the figure's own compact
# top row.
#
# Laid out as a 2-column x 3-row grid. zone_key_ncol below drives both
# the column positions and the xlim/ylim math, so this is a one-variable
# change if the column count needs to move.
# ============================================================

zone_key_ncol <- 2  # columns in the legend grid; rows = ceiling(6 / ncol)
zone_key_nrow <- ceiling(length(zone_order) / zone_key_ncol)

# row-major fill (reads left-to-right across each row, top row first),
# not column-major (which would read top-to-bottom down the left column
# first)
zone_key_idx <- seq_along(zone_order)
zone_legend_df <- tibble(
    zone = factor(zone_order, levels = zone_order),
    col  = ((zone_key_idx - 1) %% zone_key_ncol) + 1,
    row  = zone_key_nrow - ((zone_key_idx - 1) %/% zone_key_ncol)
)

zone_key_col_spacing <- 1.1  # tight column spacing; still enough room for
# "Southeast & Mid-Atlantic" before the next column
zone_key_xlim <- c(0.5, zone_key_ncol * zone_key_col_spacing + 2.6)

# plot.title's hjust is a fraction (0-1) of the FULL panel width, which is
# wider than just the swatch block (there's empty margin on both sides
# per zone_key_xlim). hjust = 0 (the default) anchors the title at the
# panel's far-left edge, well to the left of where the first swatch
# actually starts -- computing hjust from the real data coordinates
# below scoots the title to start directly above that first swatch
# instead of guessing a fixed number.
zone_key_first_swatch_left <- 1 * zone_key_col_spacing - 0.16 / 2
zone_key_title_hjust <- (zone_key_first_swatch_left - zone_key_xlim[1]) / diff(zone_key_xlim)

p_zone_key <- ggplot() +
    geom_tile(data = zone_legend_df, aes(x = col * zone_key_col_spacing, y = row, fill = zone),
              width = 0.16, height = 0.42, show.legend = FALSE) +
    geom_text(data = zone_legend_df, aes(x = col * zone_key_col_spacing + 0.08 + 0.16 / 2, y = row, label = zone),
              hjust = 0, size = 2.8, color = "grey15") +
    scale_fill_manual(values = zone_color) +
    scale_x_continuous(limits = zone_key_xlim) +
    scale_y_continuous(limits = c(0.5, zone_key_nrow + 0.5)) +
    labs(title = "U.S. Region") +
    theme_void(base_size = 8) +
    theme(
        plot.title  = element_text(face = "bold", size = 7.5, hjust = zone_key_title_hjust, margin = margin(b = 2)),
        plot.margin = margin(t = 2, r = 4, b = 0, l = 5.5)
    )

# ============================================================
# small US region map -- unlabeled state polygons colored by zone. Saved
# as its OWN separate file below (see "save the US region map
# SEPARATELY"), not spliced into the main figure. Uses assign_zone() (the
# SAME classifier used to build the domain rows) on each state's
# centroid, so the map can never drift out of sync with how domains are
# actually colored elsewhere in the figure -- one classifier, one source
# of truth. Alaska is drawn as its own small inset box in the main map's
# bottom-left corner (standard convention for US choropleth maps -- AK is
# ~1,400 mi from the CONUS extent and would make the main map tiny and
# distorted if plotted in true geographic position). Hawaii and Puerto
# Rico are excluded -- not requested, and both would need their own
# inset boxes too; International (Krycklan/Sweden, McMurdo/Antarctica,
# Luquillo/PR) isn't a domestic-map concept anyway and only appears in
# the flat legend, not on this map.
# ============================================================

us_states_raw <- ne_states(country = "United States of America", returnclass = "sf")

us_state_centroids   <- suppressWarnings(st_coordinates(st_centroid(st_geometry(us_states_raw))))
us_states_raw$c_lon  <- us_state_centroids[, 1]
us_states_raw$c_lat  <- us_state_centroids[, 2]
us_states_raw$zone   <- assign_zone(us_states_raw$c_lat, us_states_raw$c_lon)

us_states_conus <- us_states_raw %>% filter(!name %in% c("Alaska", "Hawaii"))
us_states_ak    <- us_states_raw %>% filter(name == "Alaska")

stopifnot(
    "us_states_ak must have exactly 1 row -- if ne_states() renamed/split Alaska this map silently drops it" =
        nrow(us_states_ak) == 1
)

p_us_map_main <- ggplot(us_states_conus) +
    geom_sf(aes(fill = zone), color = "white", linewidth = 0.15, show.legend = FALSE) +
    scale_fill_manual(values = zone_color, drop = FALSE) +
    coord_sf(xlim = c(-125, -66), ylim = c(24, 50), expand = FALSE) +
    theme_void()

p_us_map_ak <- ggplot(us_states_ak) +
    geom_sf(aes(fill = zone), color = "white", linewidth = 0.15, show.legend = FALSE) +
    scale_fill_manual(values = zone_color, drop = FALSE) +
    coord_sf(xlim = c(-180, -129), ylim = c(51, 72), expand = FALSE) +
    theme_void()

# inset_element() places the small Alaska map INSIDE the main map's own
# panel area, at fractional (0-1) coordinates within that panel -- bottom
# -left corner, sized to roughly a third of the main map's width/height,
# matching how AK insets are conventionally drawn on US choropleths.
# NOTE: bottom/top are fractions of the MAIN panel's height (0 = the
# panel's own bottom edge, 1 = its top edge) -- bottom was already at 0
# (flush with the panel floor), so nudging Alaska down further means
# going NEGATIVE (patchwork allows inset_element() coordinates outside
# 0-1, which places it partially below/outside the main panel), not
# picking a smaller positive number. top is lowered by the same amount
# so the box keeps the same height (0.38 tall) instead of just shrinking.
p_us_map <- p_us_map_main +
    inset_element(p_us_map_ak, left = 0, bottom = -0.08, right = 0.34, top = 0.30)

# ============================================================
# assemble the panel stack -- NO title/subtitle/caption on the figure
# itself: that explanatory text (sort key, box_basis meaning, MIN_YEARS,
# exclusions, etc.) belongs in the manuscript's own figure caption
# instead, not rendered into the PNG.
#
# Years-of-DOC-record (bars) is the BOTTOM panel in the stack, below
# spCond, so it carries the domain x-axis labels.
#
# The region map is NOT spliced into this figure via patchwork -- it's
# saved as its own separate PNG below (see the "save the US region map
# SEPARATELY" section). The legend (p_zone_key) is this figure's own
# compact top row, with nothing to its right.
#
# The years panel's height weight is 1.2, not the 1.15 used for the box
# panels -- just enough extra room for the tilted x-axis labels below it
# (the box panels don't need that room, since they're not the bottom
# panel). A bigger bump reads as "the bars panel is enormous compared to
# everything else" once rendered, because the visual comparison people
# actually make is panel-to-panel, not panel-to-total-figure -- a panel
# looking noticeably taller than its 4 neighbors is a lot more
# noticeable than the raw ratio suggests.
# The region-key legend is 2 columns x 3 rows; its height weight (0.24
# below) is tuned to that ylim -- if the legend's row/column layout
# changes, this weight needs to scale with it, or the panel-height
# weight and the legend's actual data-coordinate content fall out of
# sync and the legend stretches oddly.
# ============================================================
fig_final <- (p_zone_key / p_so4 / p_doc / p_ph / p_spcond / p_years) +
    plot_layout(heights = c(0.24, 1.15, 1.15, 1.15, 1.15, 1))


# ============================================================
# save main figure -- width scales with the number of domains so labels
# stay legible
# ============================================================
fig_height <- 10

out_path <- file.path(fig_dir, sprintf(
    "domain_boxplot_by_doc_rank%s.png",
    if (GROUP_BY_REGION) "_grouped_by_region" else "_doc_rank_only"
))
ggsave(out_path, fig_final, width = fig_width, height = fig_height, dpi = 300, bg = "white", limitsize = FALSE)

cat(sprintf("\n*** SAVED: %s (%d domain columns, figure width %.1f in) ***\n", out_path, n_domains, fig_width))
cat("If you don't see this exact message and file path printed, the script did NOT complete --\n")
cat("check for a red error above (likely one of the stopifnot()/stop() checks) before looking at any PNG.\n")

# ============================================================
# save the US region map SEPARATELY. Sized as its own standalone image
# (not tied to fig_width/fig_height, which are about the domain figure's
# width scaling with domain count -- irrelevant here).
# ============================================================
map_out_path <- file.path(fig_dir, "domain_region_map.png")
ggsave(map_out_path, p_us_map, width = 6, height = 4, dpi = 300, bg = "white")

cat(sprintf("*** SAVED: %s (standalone region map, not combined with the figure above) ***\n", map_out_path))

row_display_lookup <- tibble(row_label = domain_order) %>%
    mutate(display_name = display_labels(row_label))

saveRDS(
    list(
        row_analyte_summary = row_analyte_summary,
        domain_order        = domain_order,
        row_display_lookup  = row_display_lookup,
        site_medians_long   = site_medians_long,
        row_zone_lookup     = row_zone_lookup
    ),
    here::here("data_working", "fig2_domain_summary.rds")
)

