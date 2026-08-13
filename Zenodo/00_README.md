# Code for Gilman et al., "Recovery from acidification does not consistently alter dissolved organic carbon exports from small watersheds"

Manuscript authors: Jonathan P. Gilman, Heili E. Lowman, Michael J. Vlah, Nic
Gubbins, Matthew R.V. Ross, Emily S. Bernhardt.
Journal: Biogeochemistry.

This repository contains the R code used to compute site-year metrics,
estimate trends, and generate every main-text and supplementary figure and
table in the manuscript. It does not include data: all stream chemistry,
discharge, and watershed attribute data analyzed here are publicly available
through the MacroSheds v2 database (see **Data sources** below), and
atmospheric deposition data are publicly available from NADP. This matches
the manuscript's own Data Availability statement.

## How to cite

Gilman, J.P., Lowman, H.E., Vlah, M.J., Gubbins, N., Ross, M.R.V., Bernhardt, E.S.
Code for: Recovery from acidification does not consistently alter dissolved
organic carbon exports from small watersheds. Zenodo.
https://doi.org/10.5281/zenodo.21874377

## How to run this

This archive ships code only, not data or a working-directory scaffold — all
data used here is already public (see **Data sources**). To run these
scripts:

1. Install R and the packages listed in `src/setup.R` (see **Software**).
2. **Set up the folder skeleton.** These scripts use the `here` package,
   which resolves paths relative to the nearest `.Rproj`/git root, not the
   script's own location. Create a project root with `data_raw/`,
   `data_working/`, and `figures/` as siblings of this `Zenodo/` folder.
3. **Get MacroSheds v2.** Install the `macrosheds` R package and use its data
   download functions (see package documentation) to fetch MacroSheds v2 —
   the full synthesis product, including the stream chemistry, discharge,
   and spatial-summary (watershed attribute) data. Place it so
   `data_raw/ms/v2/...` resolves correctly, matching the paths referenced in
   `src/setup.R` and `01_build_analysis_tables.R`.
4. **Get NADP NTN deposition data.** Download annual SO4 wet-deposition grids
   for 1985–1990 from the NADP National Trends Network
   (https://nadp.slh.wisc.edu/networks/national-trends-network/, gridded/
   isopleth data products) and place them at
   `data_working/nadp/SO4_dep_{year}/dep_so4_{year}.tif` for each year
   1985–1990, matching what `05_figure4_map.R` expects. The exact file
   layout NADP serves may differ slightly from this — check the downloaded
   files against what `05_figure4_map.R` reads before running it.
5. Run scripts in numeric order, 01 through 11. Each script's own header
   comment states its exact inputs and outputs. `src/setup.R` is sourced by
   every script and does not need to be run directly.

Scripts 01 and 02 are the upstream pipeline — everything else reads their
output rather than touching raw data directly, so those two need to run
first and in order. 03 through 11 (figures, supplementary material, and
manuscript statistics) don't depend on each other and can run in any order
after that, though numeric order is the simplest way to go through them.

## Script → manuscript item map

| Script | Produces |
|---|---|
| `01_build_analysis_tables.R` | Upstream: site-year discharge/climate/productivity metrics, VWM chemistry (DOC/pH/spCond/Ca/SO4_S), annual tables per analyte, annual discharge-metric tables, static watershed attributes |
| `02_compute_trends_and_master_table.R` | Upstream: Theil-Sen trend computation for every analyte, master biplot table assembly |
| `03_figure2_domain_boxplot.R` | **Figure 2** |
| `04_figure3_trends_summary.R` | **Figure 3** |
| `05_figure4_map.R` | **Figure 4** |
| `06_figure5_case_study.R` | **Figure 5** |
| `07_figure6_biplot.R` | **Figure 6** |
| `08_supp_attribute_comparison.R` | **Table S6**, **Figs. S5–S7** |
| `09_supp_figures.R` | **Figs. S1–S4** |
| `10_manuscript_statistics.R` | Results- and Discussion-section quantitative values (site counts, slope summaries, magnitude checks, biplot quadrant counts, case-study detail, substrate-availability/temperature/geology mechanism checks) |
| `11_build_supp_tables.R` | **Tables S1–S6** (also produces the combined `Supplementary_Tables.docx`) |

Figure 1 is a conceptual diagram, not code-generated.

## Data sources

This archive contains no data. Everything below is publicly available;
fetch it fresh rather than expecting it bundled here (see **How to run
this** for exact placement).

- **MacroSheds v2** (Vlah et al. 2023), archived at the Environmental Data
  Initiative: https://doi.org/10.6073/pasta/5ffad974009ff64d0cfc2183c816790b
  — also fetchable directly via the `macrosheds` R package.
- **Atmospheric sulfate deposition**: National Atmospheric Deposition
  Program, National Trends Network: https://nadp.slh.wisc.edu/
- Additional watershed-attribute sources (see Supplementary Methods in the
  manuscript for full citations): NLCD 2019 land cover (Dewitz 2021, via
  Google Earth Engine); parent-material geochemistry (Olson & Hawkins 2014,
  USGS); soil properties (NRCS gSSURGO, Soil Survey Staff 2022; soil
  thickness from Pelletier et al. 2016, ORNL DAAC); terrain via the `elevatr`
  R package (Hollister et al. 2020); GPP (Robinson et al. 2018); NDVI (MODIS
  MOD13Q1, Didan 2015); climate (PRISM, Daly et al. 2008).

## Software

R packages required (from `src/setup.R`): here, macrosheds, foreach,
ggplot2, ggrepel, ggthemes, ggtext, viridis, patchwork, ggforce, mapview,
plotly, scales, e1071, lfstat, trend, zyp, naniar, lubridate, tidyverse, sf,
feather, logger. `11_build_supp_tables.R` additionally requires `officer`
and (optionally, for styled table output) `flextable`. Several figure scripts
also use packages not listed in `setup.R` directly (e.g. `terra`, `rnaturalearth`,
`rnaturalearthdata`, `cowplot`, `ggnewscale`, `ggspatial` for the map figure) —
see the session info below for the complete attached-package list actually
used to produce the manuscript's results.

No `renv.lock` exists for this project; the session info below is the
pinning record in its place. If package versions drift and a script stops
reproducing a published number, this is the reference point to diff against.

```
R version 4.4.2 (2024-10-31)
Platform: aarch64-apple-darwin20
Running under: macOS Sequoia 15.4.1

other attached packages:
 ggspatial_1.1.10        cowplot_1.1.3           ggnewscale_0.5.2
 terra_1.8-15            rnaturalearthdata_1.0.0 rnaturalearth_1.2.0
 logger_0.4.0            feather_0.3.5           sf_1.0-19
 naniar_1.1.0            zyp_0.11-1              Kendall_2.2.1
 trend_1.1.6             lfstat_0.9.12           lattice_0.22-6
 lmom_3.2                xts_0.14.1              zoo_1.8-12
 e1071_1.7-16            scales_1.4.0            plotly_4.10.4
 mapview_2.11.2          ggforce_0.4.2           patchwork_1.3.0
 viridis_0.6.5           viridisLite_0.4.2       ggtext_0.1.2
 ggthemes_5.1.0          ggrepel_0.9.6           foreach_1.5.2
 macrosheds_2.0.2        officer_0.7.3           lubridate_1.9.4
 forcats_1.0.0           stringr_1.5.1           dplyr_1.1.4
 purrr_1.0.4             readr_2.1.5             tidyr_1.3.1
 tibble_3.2.1            ggplot2_4.0.2           tidyverse_2.0.0
 here_1.0.1
```

## Trend methodology (brief)

Theil-Sen slopes (`zyp::zyp.sen`), 95% CI via `confint.zyp`; a site-analyte
combination is eligible for trend estimation if it has a qualifying
sub-window with ≥10 observed years and ≤40% missing years (searched via
`reduce_to_best_range`, not a simple whole-record rule). Significance:
CI excludes zero. Full detail in the manuscript Methods and Supplementary
Methods.

## Notes

- **VWM chemistry** (DOC, pH, spCond, Ca, SO4_S; `01_build_analysis_tables.R`,
  Section B) is computed directly from paired daily concentration-discharge
  data per the formula in the manuscript Methods
  (Σ(Cᵢ×Qᵢ)/ΣQᵢ, applied identically to every analyte, including pH).
- **Figure 5** is generated in its published form (DOC/pH/spCond) only.
  `06_figure5_case_study.R` still loads Ca and SO4_S data upstream, but does
  not build or save the unused Ca+SO4 panel version.
- **Site population for Fig. 6 / Table S3 / the biplot statistics in
  `10_manuscript_statistics.R`** is consistent across all three: no domain
  is excluded beyond the international/non-CONUS timezone filter. This
  includes Plum Island, whose specific conductance runs high from saltwater
  intrusion.
- This archive was prepared with the assistance of Claude (Anthropic),
  directed and verified by the corresponding author (J. Gilman).
