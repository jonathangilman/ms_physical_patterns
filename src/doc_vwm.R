# DOC data read-in script

#### README ####
# The following script will read in and prepare
# the DOC data for trend analyses. Primarily,
# it will convert concentrations to volume-weighted
# means. It will also make selections/combinations
# of the appropriate analytes wherever duplicates
# are present.

#### Load packages ####
library(here)
source(here('src', 'setup.R'))

#### Load data ####
# Stream Chemistry
chem_data <- ms_load_product(
    macrosheds_root = here(my_ms_dir),
    prodname = "stream_chemistry",
    warn = F
)

# Discharge
q_data <- ms_load_product(
    macrosheds_root = here(my_ms_dir),
    prodname = "discharge",
    warn = F
)


#### Tidy ####

# Step 1 - create baseline doc only dataset
doc_data <- chem_data %>%
    # select for variables of interest
    filter(var %in% c("DOC")) %>%
    # remove NAs
    drop_na(val) %>%
    # and remove interpolated values
    filter(ms_interp == 0)

# Step 2 - aggregate values by day

doc_daily <- doc_data %>%
    group_by(site_code, var, date) %>%
    summarize(val_mean = mean(val, na.rm = TRUE)) %>%
    ungroup()

# no duplicates


#saveRDS(n_data_trim, "data_working/nitrogen_data_trim_raw.rds")

#### Volume Weighted Means ####

# Tidy discharge data accordingly.
# For normalization by watershed area.
# Normalize by watershed area.
area <- ms_site_data %>%
    select(site_code, ws_area_ha)

# Makes sure all records are distinct.
q_data_tidy <- dplyr::distinct(q_data, site_code, date, .keep_all = TRUE) %>%
    # Removes any interpolated values.
    filter(ms_interp == 0) %>%
    # Adds column in L/s*ha
    left_join(area, by = c("site_code")) %>%
    mutate(val_Lsecha = val/ws_area_ha)
# Leaving in Liters per second per hectare since all nitrogen
# values are expressed in milligrams per Liter.

# Join DOC and Q data
doc_q_data_join <- left_join(doc_data, q_data_tidy,
                           by = c("site_code", "date"))
# A quick investigation shows 203 sites at which
# we have DOC data, but only 158 at which we have discharge.


# Calculate monthly VWMs for remaining sites.
doc_monthly_vwm <- doc_q_data_join %>%
    # Create temporal columns for later grouping.
    mutate(year = year(date),
           month = month(date),
           day = day(date)) %>%
    # Calculate instantaneous C*Q.
    mutate(c_q_instant = val.x*val_Lsecha) %>%
    # And drop non-existent values.
    drop_na(c_q_instant) %>%
    # Now impose groupings.
    group_by(site_code, year, month) %>%
    # Calculate mean monthly volume weighted concentrations.
    summarize(monthly_DOC_vwm_mgL = (sum(c_q_instant))/(sum(val_Lsecha)),
              n_obs = n()) %>%
    ungroup()

# Export data.
#saveRDS(doc_monthly_vwm, "data_working/doc_monthly_VWM.rds")

# Calculate annual VWMs for remaining sites.
doc_annual_vwm <- doc_q_data_join %>%
    # Create temporal columns for later grouping.
    mutate(year = year(date),
           month = month(date),
           day = day(date)) %>%
    mutate(water_year = case_when(month %in% c(10, 11, 12) ~ year+1,
                                  TRUE ~ year)) %>%
    # Calculate instantaneous C*Q.
    mutate(c_q_instant = val.x*val_Lsecha) %>%
    # And drop non-existent values.
    drop_na(c_q_instant) %>%
    # Now impose groupings.
    group_by(site_code, water_year) %>%
    # Calculate mean annual volume weighted concentrations.
    summarize(annual_DOC_vwm_mgL = (sum(c_q_instant))/(sum(val_Lsecha)),
              n_obs = n(),
              n_mos = length(unique(month))) %>%
    ungroup()

# Export data.
#saveRDS(doc_annual_vwm, "data_working/doc_annual_VWM.rds")


# End of script.