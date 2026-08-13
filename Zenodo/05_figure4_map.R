# ============================================================
# 05_figure4_map.R  (produces manuscript Figure 4)
#
# Purpose:
#   Single-panel map of DOC trend classification across CONUS
#   MacroSheds sites, with 1985-1990 mean SO4 wet deposition
#   from NADP NTN shown as a continuous gradient background.
#
# Input files:
#   data_working/nadp/SO4_dep_{year}/dep_so4_{year}.tif  (1985-1990)
#   data_working/plot_data/trajectory_biplot_table.rds
#
# Citation for deposition data:
#   National Atmospheric Deposition Program (NADP). National Trends Network.
#   NADP Program Office, Wisconsin State Laboratory of Hygiene.
#   https://nadp.slh.wisc.edu/networks/national-trends-network/
#
# Output: figures/paper/fig2_map.png  (11 x 7 in)
# ============================================================

rm(list = ls())

suppressPackageStartupMessages({
    library(here)
    library(tidyverse)
    library(macrosheds)
    library(sf)
    library(terra)
    library(rnaturalearth)
    library(rnaturalearthdata)
    library(ggrepel)
    library(ggnewscale)
    library(cowplot)
    library(ggspatial)
})

OUT_DIR <- here("figures", "paper")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# CONFIG
# ============================================================
focal_sites <- c("w8", "w9", "W-9", "NAVAJO", "ALBION", "GREEN4",
                 "WS77", "WS79", "CJ", "N01B")

site_label_map <- c(
    "w8"     = "HBEF W8",      "w9"     = "HBEF W9",
    "W-9"    = "Sleepers R.",  "NAVAJO" = "Niwot Navajo",
    "ALBION" = "Niwot Albion", "GREEN4" = "Niwot Green L.",
    "WS77"   = "Santee WS77",  "WS79"   = "Santee WS79",
    "CJ"     = "Bonanza CJ",   "N01B"   = "Konza Prairie"
)

# Option D point aesthetics (shape = 21 throughout):
#   Background sites:  fill = trend_group color, color = "white" (white stroke)
#   Focal sites:       same inner dot PLUS an outer ring layer (fill = NA, color = trend_group)
# ggnewscale::new_scale_fill() resets the fill aesthetic after the raster so
# scale_fill_gradientn (raster) and scale_fill_manual (dots) don't conflict.
group_colors <- c(
    "Sig. increase"     = "#D7191C",   # red — matches all other figs
    "Sig. decrease"     = "#2C7BB6",   # blue — matches all other figs
    "Non-significant"   = "grey10",
    "Insufficient data" = "grey72"
)

group_labels <- c(
    "Sig. increase"     = "Significant increase",
    "Sig. decrease"     = "Significant decrease",
    "Non-significant"   = "Non-significant",
    "Insufficient data" = "Insufficient data"
)

xlim <- c(-125, -66)
ylim <- c(24, 50)

# ============================================================
# STEP 1 — LOAD AND AVERAGE NADP NTN SO4 GEOTIFFS (1985-1990)
# ============================================================
so4_cache <- here("data_working", "nadp_SO4_mean_1985_1990.tif")

if (!file.exists(so4_cache)) {
    cat("Stacking and averaging NADP SO4 deposition rasters (1985-1990)...\n")

    years     <- 1985:1990
    tif_paths <- here(
        "data_working", "nadp",
        paste0("SO4_dep_", years),
        paste0("dep_so4_", years, ".tif")
    )

    missing <- tif_paths[!file.exists(tif_paths)]
    if (length(missing) > 0) {
        stop("Missing GeoTIFF files:\n", paste(missing, collapse = "\n"))
    }

    stk      <- terra::rast(tif_paths)
    so4_mean <- terra::app(stk, fun = mean, na.rm = TRUE)

    terra::writeRaster(so4_mean, so4_cache, overwrite = TRUE)
    cat(sprintf("  Cached mean raster to %s\n", so4_cache))
    cat(sprintf("  SO4 range: %.1f - %.1f kg/ha/yr\n",
                terra::global(so4_mean, "min", na.rm = TRUE)[[1]],
                terra::global(so4_mean, "max", na.rm = TRUE)[[1]]))
} else {
    cat("Loading cached mean SO4 raster...\n")
    so4_mean <- terra::rast(so4_cache)
    cat(sprintf("  SO4 range: %.1f - %.1f kg/ha/yr\n",
                terra::global(so4_mean, "min", na.rm = TRUE)[[1]],
                terra::global(so4_mean, "max", na.rm = TRUE)[[1]]))
}

# ============================================================
# STEP 2 — CROP, MASK, AND CONVERT RASTER
# ============================================================
cat("Preparing raster for plotting...\n")

usa    <- ne_states(country = "united states of america", returnclass = "sf")
canada <- ne_countries(country = "canada", returnclass = "sf", scale = "medium")
mexico <- ne_countries(country = "mexico", returnclass = "sf", scale = "medium")

land_sf <- bind_rows(usa, canada, mexico) %>% st_union()

if (!terra::same.crs(so4_mean, "EPSG:4326")) {
    cat("  Reprojecting raster to WGS84...\n")
    so4_mean <- terra::project(so4_mean, "EPSG:4326", method = "bilinear")
}

r_crop   <- terra::crop(so4_mean,
                        terra::ext(xlim[1], xlim[2], ylim[1], ylim[2]))
r_masked <- terra::mask(r_crop, terra::vect(land_sf %>% st_transform(4326)))

so4_df <- as.data.frame(r_masked, xy = TRUE) %>%
    rename(so4 = 3) %>%
    filter(!is.na(so4), so4 > 0)

cat(sprintf("  Raster cells: %d, SO4 range: %.1f - %.1f kg/ha/yr\n",
            nrow(so4_df), min(so4_df$so4), max(so4_df$so4)))

# ============================================================
# STEP 3 — SITE DATA
# ============================================================
biplot <- readRDS(here("data_working", "plot_data",
                       "trajectory_biplot_table.rds")) %>%
    filter(!is.na(DOC_trend_class)) %>%
    mutate(
        trend_group = case_when(
            DOC_trend_class == "sig_positive"      ~ "Sig. increase",
            DOC_trend_class == "sig_negative"      ~ "Sig. decrease",
            DOC_trend_class == "insufficient_data" ~ "Insufficient data",
            TRUE                                   ~ "Non-significant"
        ),
        trend_group = factor(trend_group,
                             levels = c("Sig. increase", "Sig. decrease",
                                        "Non-significant", "Insufficient data")),
        is_focal   = site_code %in% focal_sites,
        site_label = site_label_map[site_code]
    )

site_meta <- ms_load_sites() %>%
    select(site_code, latitude, longitude) %>%
    filter(!is.na(latitude), !is.na(longitude))

conus_df <- biplot %>%
    left_join(site_meta, by = "site_code") %>%
    filter(
        !is.na(latitude), !is.na(longitude),
        longitude >= xlim[1], longitude <= xlim[2],
        latitude  >= ylim[1], latitude  <= ylim[2]
    )

cat("CONUS sites:", nrow(conus_df), "\n")
print(table(conus_df$trend_group))

# ============================================================
# STEP 4 — BUILD MAP
# ============================================================

so4_cap <- 30

# Light 3x3 smoothing to reduce PRISM orographic noise in the Rockies
r_smooth <- terra::focal(r_masked, w = 3, fun = "mean", na.policy = "omit",
                         na.rm = TRUE)
so4_df_plot <- as.data.frame(r_smooth, xy = TRUE) %>%
    rename(so4 = 3) %>%
    filter(!is.na(so4), so4 > 0) %>%
    mutate(so4_capped = pmin(so4, so4_cap))

# Palette: compressed low end so the West stays near-white,
# dramatic dark at top so the NE hotspot reads clearly
so4_colors <- c("#FEFEFE", "#FFF3D4", "#FDBB6A", "#C95C0A", "#5C1A00")
so4_values <- scales::rescale(c(0, 3, 10, 20, 30))

p_map <- ggplot() +

    # --- Deposition gradient (behind everything) ---
    geom_raster(
        data = so4_df_plot,
        aes(x = x, y = y, fill = so4_capped),
        interpolate = TRUE
    ) +
    scale_fill_gradientn(
        colours  = so4_colors,
        values   = so4_values,
        limits   = c(0, so4_cap),
        na.value = NA,
        name     = "SO\u2084 deposition\n(kg ha\u207B\u00B9 yr\u207B\u00B9)",
        breaks   = c(0, 10, 20, 30),
        labels   = c("0", "10", "20", "\u226530"),
        guide    = guide_colorbar(
            title.position  = "top",
            title.hjust     = 0,
            barwidth        = unit(0.45, "cm"),
            barheight       = unit(3.0, "cm"),
            ticks.colour    = "grey30",
            ticks.linewidth = 0.5,
            frame.colour    = "grey30",
            frame.linewidth = 0.4,
            order           = 2
        )
    ) +

    # --- Basemap borders ---
    geom_sf(data = canada, fill = NA, color = "grey55", linewidth = 0.22) +
    geom_sf(data = mexico, fill = NA, color = "grey55", linewidth = 0.22) +
    geom_sf(data = usa,    fill = NA, color = "grey60", linewidth = 0.14) +

    # --- Reset fill scale so site dots can use fill = trend_group
    #     without conflicting with scale_fill_gradientn above ---
    new_scale_fill() +

    # --- Non-focal insufficient data (lowest z-order) ---
    geom_point(
        data = conus_df %>%
            filter(!is_focal, trend_group == "Insufficient data"),
        aes(x = longitude, y = latitude, fill = trend_group),
        shape = 21, size = 2.5, stroke = 0.9, color = "white"
    ) +

    # --- Non-focal non-significant ---
    geom_point(
        data = conus_df %>%
            filter(!is_focal, trend_group == "Non-significant"),
        aes(x = longitude, y = latitude, fill = trend_group),
        shape = 21, size = 2.9, stroke = 0.9, color = "white"
    ) +

    # --- Non-focal significant ---
    geom_point(
        data = conus_df %>%
            filter(!is_focal,
                   trend_group %in% c("Sig. increase", "Sig. decrease")),
        aes(x = longitude, y = latitude, fill = trend_group),
        shape = 21, size = 3.4, stroke = 1.1, color = "white"
    ) +

    # --- Focal sites: inner solid dot with white stroke ---
    geom_point(
        data  = conus_df %>% filter(is_focal),
        aes(x = longitude, y = latitude, fill = trend_group),
        shape = 21, size = 5.0, stroke = 1.5, color = "white"
    ) +

    # --- Focal sites: outer ring (fill = NA, color = trend group) ---
    # Drawn on top; ring radius slightly larger than the inner dot.
    geom_point(
        data  = conus_df %>% filter(is_focal),
        aes(x = longitude, y = latitude, color = trend_group),
        shape = 21, size = 7.2, stroke = 1.0, fill = NA
    ) +

    # --- Fill scale: solid site dot colors + legend ---
    scale_fill_manual(
        values = group_colors,
        labels = group_labels,
        name   = "DOC trend",
        breaks = c("Sig. increase", "Sig. decrease",
                   "Non-significant", "Insufficient data"),
        guide  = guide_legend(
            title.position = "top",
            title.hjust    = 0,
            keywidth       = unit(0.5, "cm"),
            keyheight      = unit(0.5, "cm"),
            order          = 1,
            override.aes   = list(
                shape  = c(21, 21, 21, 21),
                size   = c(3.5, 3.5, 2.9, 2.5),
                stroke = c(1.1, 1.1, 0.9, 0.9),
                color  = "white"
            )
        )
    ) +

    # --- Color scale: drives focal outer ring + text repel labels ---
    # Hidden from legend (guide = "none") — legend uses fill scale above.
    scale_color_manual(
        values = group_colors,
        guide  = "none"
    ) +

    # --- Focal site labels ---
    # Split into two calls: Navajo is pinned above-right with nudge to prevent
    # repel from shoving it far away due to the tight Niwot cluster.
    # All other focal labels use free repelling.

    # Navajo: force label above and slightly right of the point
    geom_text_repel(
        data = conus_df %>% filter(is_focal & site_code == "NAVAJO"),
        aes(x = longitude, y = latitude,
            label = site_label, color = trend_group),
        size              = 2.75, fontface = "bold", family = "sans",
        nudge_x           = 1.2, nudge_y = 1.8,
        segment.size      = 0.28, segment.color = "grey20",
        segment.curvature = 0,
        direction         = "both",
        box.padding       = 0.2, point.padding = 0.3,
        max.overlaps      = 30, show.legend = FALSE, seed = 42,
        bg.color = "white", bg.r = 0.18
    ) +

    # All other focal labels: normal repelling
    geom_text_repel(
        data = conus_df %>% filter(is_focal & !is.na(site_label) &
                                       site_code != "NAVAJO"),
        aes(x = longitude, y = latitude,
            label = site_label, color = trend_group),
        size              = 2.75, fontface = "bold", family = "sans",
        box.padding       = 0.55, point.padding = 0.4,
        segment.size      = 0.28, segment.color = "grey20",
        segment.curvature = -0.1,
        max.overlaps      = 30, show.legend = FALSE, seed = 42,
        bg.color = "white", bg.r = 0.18
    ) +

    # (geom_text_repel inherits color from scale_color_manual above)

    # --- Data source credit ---
    annotate(
        "text",
        x = xlim[1] + 0.6, y = ylim[1] + 0.7,
        label    = "Background: mean SO\u2084 wet deposition 1985\u20131990 (NADP NTN)",
        hjust = 0, vjust = 0, size = 2.9,
        color = "grey10", fontface = "bold"
    ) +

    coord_sf(xlim = xlim, ylim = ylim, expand = FALSE) +
    labs(x = NULL, y = NULL) +

    theme_bw(base_size = 11) +
    theme(
        panel.background     = element_rect(fill = "white", color = NA),
        panel.grid           = element_line(color = alpha("grey80", 0.4),
                                            linewidth = 0.18),
        panel.border         = element_rect(color = "grey30", linewidth = 0.5,
                                            fill = NA),
        axis.text            = element_text(size = 7, color = "grey25",
                                            family = "sans"),
        axis.ticks           = element_line(color = "grey45", linewidth = 0.25),

        # Legends positioned inside the panel — top-right corner
        legend.position      = c(0.985, 0.53),
        legend.justification = c(1, 1),
        legend.box           = "vertical",
        legend.box.just      = "right",
        legend.title         = element_text(size = 8, face = "bold",
                                            color = "grey15"),
        legend.text          = element_text(size = 7.5, color = "grey20"),
        legend.key           = element_rect(fill = NA, color = NA),
        legend.key.size      = unit(0.45, "cm"),
        legend.spacing.y     = unit(0.3, "cm"),
        legend.margin        = margin(4, 6, 4, 6),
        legend.background    = element_rect(
            fill      = alpha("white", 0.88),
            color     = "grey60",
            linewidth = 0.3),
        plot.margin = margin(2, 2, 2, 2)
    )


# ============================================================
# STEP 5b — ALASKA INSET FOR BONANZA CJ
# ============================================================
# CJ is excluded from the main CONUS map (outside xlim/ylim).
# We build a small inset showing Alaska with:
#   - Alaska state outline filled grey (no SO4 raster available)
#   - Bonanza CJ plotted with full focal site styling
#   - A note that deposition data is not available for Alaska
# ============================================================

alaska_sf <- ne_states(country = "united states of america",
                       returnclass = "sf") %>%
    filter(name == "Alaska")

# CJ coordinates
cj_data <- biplot %>%
    left_join(site_meta, by = "site_code") %>%
    filter(site_code == "CJ")

cat("Bonanza CJ coordinates:\n")
print(cj_data %>% select(site_code, latitude, longitude, trend_group))

# Alaska xlim/ylim — tight crop around mainland Alaska
ak_xlim <- c(-170, -130)
ak_ylim <- c(54,   72)

p_alaska <- ggplot() +

    # Grey state fill (no SO4 data)
    geom_sf(data = alaska_sf,
            fill  = "grey88",
            color = "grey55",
            linewidth = 0.3) +

    # Bonanza CJ — inner dot
    geom_point(
        data  = cj_data,
        aes(x = longitude, y = latitude, fill = trend_group),
        shape = 21, size = 5.0, stroke = 1.5, color = "white"
    ) +

    # Bonanza CJ — outer ring
    geom_point(
        data  = cj_data,
        aes(x = longitude, y = latitude, color = trend_group),
        shape = 21, size = 7.2, stroke = 1.0, fill = NA
    ) +

    # Label
    geom_text_repel(
        data = cj_data,
        aes(x = longitude, y = latitude,
            label = site_label, color = trend_group),
        size         = 2.5, fontface = "bold",
        nudge_x      = 3, nudge_y = -2,
        segment.size = 0.28, segment.color = "grey20",
        box.padding  = 0.2, point.padding = 0.3,
        show.legend  = FALSE, seed = 42,
        bg.color = "white", bg.r = 0.18
    ) +

    # No SO4 note
    annotate("text",
             x = ak_xlim[1] + 1, y = ak_ylim[1] + 1,
             label    = "SO\u2084 dep. data\nnot available",
             hjust = 0, vjust = 0, size = 2.0,
             color = "grey40", fontface = "italic") +

    scale_fill_manual(values  = group_colors, guide = "none") +
    scale_color_manual(values = group_colors, guide = "none") +

    coord_sf(xlim = ak_xlim, ylim = ak_ylim, expand = FALSE) +
    labs(x = NULL, y = NULL) +

    theme_bw(base_size = 8) +
    theme(
        panel.background = element_rect(fill = "white", color = NA),
        panel.border     = element_rect(color = "grey30", linewidth = 0.4,
                                        fill = NA),
        panel.grid       = element_line(color = alpha("grey80", 0.3),
                                        linewidth = 0.15),
        axis.text        = element_text(size = 5.5, color = "grey35"),
        axis.ticks       = element_line(color = "grey45", linewidth = 0.2),
        plot.margin      = margin(0, 0, 0, 0)
    )

# ============================================================
# STEP 6 — COMPOSITE MAIN MAP + ALASKA INSET
# ============================================================
# Alaska inset placed bottom-left, inside the main panel area.
# xmin/ymin/width/height are in npc (0-1 of total figure space).
# ============================================================

final_map <- ggdraw(p_map) +
    draw_plot(
        p_alaska,
        x      = 0.005,   # left edge
        y      = 0.145,   # slightly above bottom edge
        width  = 0.25,   # ~22% of figure width
        height = 0.25    # ~22% of figure height
    )

# ============================================================
# STEP 7 — SAVE
# ============================================================
ggsave(
    file.path(OUT_DIR, "fig2_map.png"),
    final_map,
    width  = 11,
    height = 7,
    dpi    = 300,
    bg     = "white"
)
cat("Saved: figures/paper/fig2_map.png\n")

# ============================================================
# ============================================================
# FIGURE 3b — INSET MAP VERSION
#
# Assembly strategy:
#   1. Build p_map_inset — main CONUS map, full canvas,
#      no panel border, legend inside. Leader lines drawn
#      as geom_segment() in geographic coordinates so they
#      are always correctly projected.
#   2. Build 5 inset ggplots via make_inset().
#   3. Compose with ggdraw() + draw_plot() absolute positioning.
#   4. Save with ggsave().
#
# npc layout (all coords: x=0 left, x=1 right, y=0 bottom, y=1 top):
#   HBEF     : top-right,  x=0.75 y=0.52 w=0.24 h=0.46  (larger: 9 sites)
#   Sleepers : right,      x=0.75 y=0.06 w=0.24 h=0.40
#   Niwot    : left,       x=0.01 y=0.44 w=0.22 h=0.38
#   Santee   : bottom-left x=0.01 y=0.03 w=0.22 h=0.36
#   Konza    : bottom-ctr  x=0.36 y=0.01 w=0.18 h=0.28
#
# Leader line anchors (geographic coords corresponding to the
# nearest inset edge, computed as:
#   lon = xlim[1] + npc_x * diff(xlim)
#   lat = ylim[1] + npc_y * diff(ylim)
# Precomputed and hardcoded below for transparency / easy tuning.
#
# Reuses: conus_df, group_colors, group_labels, usa, canada,
#   mexico, so4_df_plot, so4_colors, so4_values, so4_cap,
#   xlim, ylim
# ============================================================
# ============================================================

cat("\n--- Building Figure 3b (inset map version) ---\n")

FIG_W <- 14
FIG_H <-  8

# Geographic extent of main map (set earlier in script)
# ============================================================
# INSET CONFIG
# Bounding boxes: site range + 0.04° padding each side (tight).
# For point clusters (Konza, Santee) use 0.06° total extent
# centered on the cluster so sites fill the panel.
#
# Layout (npc, bottom-left origin):
#   HBEF     : right, top     x=0.76 y=0.55 w=0.23 h=0.43
#   Sleepers : right, bottom  x=0.76 y=0.09 w=0.23 h=0.38
#   Niwot    : left,  upper   x=0.01 y=0.46 w=0.22 h=0.36
#   Santee   : left,  lower   x=0.01 y=0.05 w=0.22 h=0.33
#   Konza    : bottom-right   x=0.76 y=0.09 ... wait, taken by Sleepers
#              → move to bottom-left BELOW Santee? No, no room.
#              → right side below Sleepers: x=0.76 y=0.01 but too small
#              → best: bottom edge, centre-right x=0.54 y=0.01 w=0.20 h=0.30
# ============================================================

inset_cfg <- list(

    sleepers = list(
        # W-2: 44.52/-72.14  W-5: 44.42/-72.01  W-9: 44.52/-72.19
        # Full extent + 0.03 pad
        sites    = c("W-3","W-5","W-9"),
        label    = "Sleepers River, VT",
        geo_xlim = c(-72.19, -72.02),
        geo_ylim = c(44.41,  44.55),
        npc      = list(x = 0.76, y = 0.67, w = 0.23, h = 0.31)
    ),

    hbef = list(
        # w1-w6 cluster: ~43.95-43.96 / -71.716 to -71.743
        # w7-w9 cluster: ~43.916-43.929 / -71.752 to -71.773
        # Full bbox + 0.01 pad each side
        sites    = c("w1","w2","w3","w4","w5","w6","w7","w8","w9"),
        label    = "Hubbard Brook, NH",
        geo_xlim = c(-71.775, -71.715),
        geo_ylim = c(43.913,  43.965),
        npc      = list(x = 0.76, y = 0.34, w = 0.23, h = 0.31)
    ),

    santee = list(
        # Full polygon extent across all 4 watersheds + 0.01 pad
        # lon: -79.803 to -79.659 = 0.144 wide
        # lat:  33.085 to  33.159 = 0.074 tall
        sites    = c("WS77","WS78","WS79","WS80"),
        label    = "Santee, SC",
        geo_xlim = c(-79.815, -79.647),
        geo_ylim = c(33.080,  33.171),
        npc      = list(x = 0.75, y = 0.02, w = 0.24, h = 0.31)
    ),

    niwot = list(
        # lat 40.035-40.057, lon -105.643 to -105.589 + 0.015 pad
        sites    = c("NAVAJO","ALBION","GREEN4","GREEN5","MARTINELLI","SADDLE","como"),
        label    = "Niwot Ridge, CO",
        npc      = list(x = 0.01, y = 0.55, w = 0.3, h = 0.31),
        geo_xlim = c(-105.658, -105.53),
        geo_ylim = c(40.022,   40.075)
    ),

    konza = list(
        # All sites ~39.088-39.092 / -96.580 to -96.574
        # Very tight cluster — use 0.04 pad to give breathing room
        sites    = c("N01B","N02B","N04D","N20B"),
        label    = "Konza Prairie, KS",
        geo_xlim = c(-96.605, -96.557),
        geo_ylim = c(39.068,  39.097),
        npc      = list(x = 0.01, y = 0.16, w = 0.22, h = 0.31)
    )
)

# ============================================================
# LOAD WATERSHED BOUNDARIES
# Path: data_raw/ms/v2/{domain}/ws_boundary/{site}/{site}.shp
# ============================================================

all_inset_sites <- unlist(lapply(inset_cfg, `[[`, "sites"))

cat("Loading watershed boundaries...\n")

site_domains <- ms_load_sites() %>%
    select(site_code, domain) %>%
    filter(site_code %in% all_inset_sites)

boundary_list <- lapply(seq_len(nrow(site_domains)), function(i) {
    sc  <- site_domains$site_code[i]
    dom <- site_domains$domain[i]
    shp <- here("data_raw", "ms", "v2", dom, "ws_boundary", sc,
                paste0(sc, ".shp"))
    if (!file.exists(shp)) {
        message(sprintf("  No boundary: %s (%s)", sc, dom))
        return(NULL)
    }
    tryCatch(
        sf::read_sf(shp) %>% mutate(site_code = sc),
        error = function(e) {
            message(sprintf("  Read error %s: %s", sc, conditionMessage(e)))
            NULL
        }
    )
})

boundary_list <- Filter(Negate(is.null), boundary_list)

if (length(boundary_list) > 0) {
    ws_bounds <- bind_rows(boundary_list) %>% st_transform(4326)
    cat(sprintf("  Loaded boundaries for %d sites\n", nrow(ws_bounds)))
} else {
    ws_bounds <- NULL
    cat("  No boundaries — insets will show points only.\n")
}



# ============================================================
# HELPER: build one inset ggplot
# ============================================================

make_inset <- function(cfg) {

    inset_df  <- conus_df %>% filter(site_code %in% cfg$sites)
    bounds_df <- if (!is.null(ws_bounds))
        ws_bounds %>% filter(site_code %in% cfg$sites) else NULL

    ns_df  <- inset_df %>%
        filter(trend_group %in% c("Non-significant", "Insufficient data"))
    sig_df <- inset_df %>%
        filter(trend_group %in% c("Sig. increase", "Sig. decrease"))

    p <- ggplot() +
        geom_sf(data = usa, fill = "grey93", color = "grey70",
                linewidth = 0.12)

    if (!is.null(bounds_df) && nrow(bounds_df) > 0) {
        p <- p +
            geom_sf(data = bounds_df, fill = "grey80", color = "grey45",
                    linewidth = 0.3, inherit.aes = FALSE)
    }

    p <- p +
        geom_point(data = ns_df,
                   aes(x = longitude, y = latitude, fill = trend_group),
                   shape = 21, size = 4.0, stroke = 0.8, color = "white") +
        geom_point(data = sig_df,
                   aes(x = longitude, y = latitude, fill = trend_group),
                   shape = 21, size = 4.0, stroke = 0.8, color = "white") +
        geom_text_repel(
            data          = sig_df,
            aes(x = longitude, y = latitude,
                label = site_code, color = trend_group),
            size          = 3.0,   fontface = "bold",
            box.padding   = 0.45,  point.padding = 0.3,
            segment.size  = 0.25,  segment.color = "grey30",
            max.overlaps  = 25,    show.legend = FALSE,
            seed = 42,             bg.color = "white", bg.r = 0.15
        ) +
        annotation_custom(
            grob = grid::textGrob(
                label = cfg$label,
                x     = unit(0.04, "npc"),
                y     = unit(0.96, "npc"),
                hjust = 0, vjust = 1,
                gp    = grid::gpar(fontsize  = 10,
                                   fontface  = "bold",
                                   col       = "black",
                                   fontfamily = "sans")
            )
        ) +
        # Scale bar — real distance at this location (metric).
        # width_hint keeps the bar short relative to panel width so it
        # doesn't compete with the domain label or site labels.
        annotation_scale(
            location   = if (!is.null(cfg$scale_loc)) cfg$scale_loc else "br",
            width_hint = 0.3,
            height     = unit(0.12, "cm"),
            text_cex   = 0.7,
            text_face  = "bold",
            line_width = 0.6,
            pad_x      = unit(0.12, "cm"),
            pad_y      = unit(0.12, "cm"),
            bar_cols   = c("black", "white")
        ) +
        scale_fill_manual(values  = group_colors, guide = "none") +
        scale_color_manual(values = group_colors, guide = "none") +
        coord_sf(xlim   = cfg$geo_xlim,
                 ylim   = cfg$geo_ylim,
                 expand = FALSE) +
        labs(x = NULL, y = NULL) +
        theme_void() +
        theme(
            panel.background = element_rect(fill  = "grey96", color = NA),
            panel.border     = element_rect(color = "grey35",
                                            linewidth = 0.5, fill = NA),
            plot.background  = element_rect(fill  = "white", color = NA),
            plot.margin      = margin(0, 0, 0, 0)
        )
    p
}
p_hbef     <- make_inset(inset_cfg$hbef)
p_sleepers <- make_inset(inset_cfg$sleepers)

p_niwot    <- make_inset(inset_cfg$niwot)
p_santee   <- make_inset(inset_cfg$santee)
p_konza    <- make_inset(inset_cfg$konza)

cat("Inset panels built.\n")

# ============================================================
# MAIN MAP
# Full canvas, no panel border (bleeds into figure).
# Leader lines as geom_segment() in geographic coords.
# Legend positioned in the open centre of the map.
# ============================================================

p_map_inset <- ggplot() +

    geom_raster(
        data = so4_df_plot,
        aes(x = x, y = y, fill = so4_capped),
        interpolate = TRUE
    ) +
    scale_fill_gradientn(
        colours  = so4_colors,
        values   = so4_values,
        limits   = c(0, so4_cap),
        na.value = NA,
        name     = "SO\u2084 dep.\n(kg ha\u207B\u00B9 yr\u207B\u00B9)",
        breaks   = c(0, 10, 20, 30),
        labels   = c("0", "10", "20", "\u226530"),
        guide    = guide_colorbar(
            title.position  = "top",
            title.hjust     = 0,
            barwidth        = unit(0.35, "cm"),
            barheight       = unit(1.8, "cm"),
            ticks.colour    = "grey30",
            ticks.linewidth = 0.4,
            frame.colour    = "grey30",
            frame.linewidth = 0.35,
            order           = 2
        )
    ) +

    geom_sf(data = usa, fill = NA, color = "grey50", linewidth = 0.12) +

    new_scale_fill() +



    # Site points — all same size, all white stroke for consistency
    geom_point(
        data  = conus_df %>% filter(trend_group == "Insufficient data"),
        aes(x = longitude, y = latitude, fill = trend_group),
        shape = 21, size = 4.0, stroke = 0.8, color = "white"
    ) +
    geom_point(
        data  = conus_df %>% filter(trend_group == "Non-significant"),
        aes(x = longitude, y = latitude, fill = trend_group),
        shape = 21, size = 4.0, stroke = 0.8, color = "white"
    ) +
    geom_point(
        data  = conus_df %>%
            filter(trend_group %in% c("Sig. increase", "Sig. decrease")),
        aes(x = longitude, y = latitude, fill = trend_group),
        shape = 21, size = 4.0, stroke = 0.8, color = "white"
    ) +

    scale_fill_manual(
        values = group_colors,
        labels = group_labels,
        name   = "DOC trend",
        breaks = c("Sig. increase", "Sig. decrease",
                   "Non-significant", "Insufficient data"),
        guide  = guide_legend(
            title.position = "top",
            title.hjust    = 0,
            keywidth       = unit(0.42, "cm"),
            keyheight      = unit(0.42, "cm"),
            order          = 1,
            override.aes   = list(
                shape  = 21,
                size   = c(4.0, 4.0, 4.0, 4.0),
                stroke = c(0.8, 0.8, 0.8, 0.8),
                color  = c("white", "white", "white", "white")
            )
        )
    ) +
    scale_color_manual(values = group_colors, guide = "none") +

    annotate("text",
             x = xlim[1] + 0.5, y = ylim[1] + 0,
             label = "Background: mean SO₄ wet deposition 1985–1990 (NADP NTN)",
             hjust = 0, vjust = 2, size = 2.2,
             color = "grey25", fontface = "italic") +

    coord_sf(xlim = xlim, ylim = ylim, expand = FALSE) +
    labs(x = NULL, y = NULL) +

    theme_bw(base_size = 10) +
    theme(
        panel.background  = element_rect(fill = "white", color = NA),
        panel.border      = element_blank(),
        panel.grid        = element_blank(),
        axis.text         = element_blank(),
        axis.ticks        = element_blank(),
        legend.position      = c(0.52, -0.15),
        legend.justification = c(0.5, 0),
        legend.box           = "horizontal",
        legend.box.just      = "center",
        legend.title         = element_text(size = 8, face = "bold",
                                            color = "grey10"),
        legend.text          = element_text(size = 7.5, color = "grey15"),
        legend.key           = element_rect(fill = NA, color = NA),
        legend.key.size      = unit(0.42, "cm"),
        legend.spacing.x     = unit(0.5, "cm"),    # was 0.3
        legend.spacing.y     = unit(0.1, "cm"),    # new line
        legend.margin        = margin(5, 8, 5, 8), # was margin(4, 6, 4, 6)
        legend.box.spacing   = unit(0.5, "cm"),    # was 0.3
        legend.background    = element_blank(),    # was element_rect(fill=..., color=NA)
        legend.box.background = element_rect(fill      = alpha("white", 0.92),
                                             color     = "grey40",
                                             linewidth = 0.4),
        plot.margin          = margin(0, 0, 0, 0)
    )

# ============================================================
# COMPOSE
# Main map shrunk to right 78% of canvas so left insets sit
# beside — not on top of — the map.
# Left insets:  x starts at 0.00, width 0.21
# Right insets: x starts at 0.78, width 0.22
# Map:          x = 0.19, width = 0.81 (slight overlap with left
#               insets at the edge is fine and looks natural)
# ============================================================

# Recompute inset npc positions to match new map offset
# Left column (Niwot, Konza): x = 0.00
# Right column (Sleepers, HBEF, Santee): x = 0.78
fig3b <- ggdraw() +
    draw_plot(p_map_inset, x = 0.18, y = -0.03, width = 0.68, height = 1.00) +
    # Vertical stacking (y, height) restored to the original values —
    # 0.67/0.34/0.02 with h=0.31 already gave clean, non-overlapping gaps
    # (~0.02) between Sleepers/HBEF/Santee.
    # Sleepers moved left to sit over the Great Lakes (open water, mostly
    # site-free) instead of the Atlantic coast, where it was clipping the
    # dense New England cluster. Still clears Niwot's right edge (0.47)
    # and HBEF's left edge (0.78) with comfortable margin.
    draw_plot(p_sleepers,  x = 0.50, y = 0.67, width = 0.27, height = 0.31) +
    draw_plot(p_hbef,      x = 0.78, y = 0.34, width = 0.27, height = 0.31) +
    draw_plot(p_santee,    x = 0.68, y = 0.02, width = 0.27, height = 0.31) +
    draw_plot(p_niwot,     x = 0.27, y = 0.64, width = 0.20, height = 0.40) +
    draw_plot(p_konza,     x = 0.2, y = 0.00, width = 0.20, height = 0.40)

# ============================================================
# SAVE
# ============================================================

ggsave(
    file.path(OUT_DIR, "fig3b_map_insets.png"),
    fig3b,
    width  = FIG_W,
    height = FIG_H,
    dpi    = 300,
    bg     = "white"
)
cat("Saved: figures/paper/fig3b_map_insets.png\n")


p_niwot +
    geom_hline(yintercept = 40.068 - 0.05 * 0.15, color = "red")

p_niwot


##############################
ms_load_sites() %>%
    filter(domain %in% c("sleepers", "niwot", "hbef", "santee", "konza")) %>%
    select(site_code, domain) %>%
    inner_join(conus_df, by = "site_code") %>%
    select(site_code, domain, trend_group) %>%
    arrange(domain, site_code) %>%
    print(n = 50)


for(sc in c("como", "GREEN5", "W-3")) {
    dom <- ms_load_sites() %>% filter(site_code == sc) %>% pull(domain)
    shp <- here("data_raw","ms","v2",dom,"ws_boundary",sc,paste0(sc,".shp"))
    if(file.exists(shp)) {
        bb <- st_bbox(read_sf(shp))
        cat(sc, round(bb, 5), "\n")
    } else cat(sc, "- no shapefile\n")
}

ms_load_sites() %>%
    filter(site_code %in% c("como","GREEN5","W-3")) %>%
    select(site_code, latitude, longitude)

p_niwot

