#=====================================================
# LOAD EMEP SITE-LEVEL POLLEN DATA
#=====================================================
library(readxl)
library(sf)
library(tidyverse)

project_dir <- "P:/09092_NCUK_Pollen_modelling"

emep_dir <- file.path(
  project_dir,
  "Data",
  "Processed",
  "EMEP",
  "HI_output"
)

load_emep_sites <- function(species){
  
  folder <- file.path(
    emep_dir,
    paste0(species, "_csv")
  )
  
  files <- list.files(
    folder,
    pattern = "\\.csv$",
    full.names = TRUE
  )
  
  bind_rows(
    lapply(files, function(f){
      
      read_csv(
        f,
        show_col_types = FALSE
      ) %>%
        mutate(
          date = as.Date(date),
          Species = species
        )
      
    })
  )
  
}

pine_emep_sites <- load_emep_sites("pine")
oak_emep_sites <- load_emep_sites("oak")

#=====================================================
# LOAD TREE ABUNDANCE
#=====================================================

project_dir <- "P:/09092_NCUK_Pollen_modelling"

tree_grid <- read_csv(
  file.path(
    project_dir,
    "Data/Processed/Tree_cover/trees_uk_grid.csv"
  ),
  show_col_types = FALSE
)

tree_grid <- tree_grid %>%
  dplyr::select(
    LONG,
    LAT,
    pine_uk,
    oak_uk
  )

#=====================================================
# LOAD FOCAL SITE COORDINATES
#=====================================================

site_lookup <- read_excel(
  file.path(
    project_dir,
    "Data",
    "Reference",
    "Source_Lookups",
    "Source_Sites_&_data.xlsx"
  )
) %>%
  transmute(
    station = str_trim(`Site name`),
    SiteType = `Site type`,
    Species = case_when(
      str_detect(
        str_to_lower(str_trim(Species)),
        "pine"
      ) ~ "Pine",
      
      str_detect(
        str_to_lower(str_trim(Species)),
        "oak"
      ) ~ "Oak",
      
      TRUE ~ NA_character_
    ),
    Latitude = as.numeric(Lat),
    Longitude = as.numeric(Long)
  )

#=====================================================
# MATCH EMEP STATIONS TO SITE COORDINATES
#=====================================================

pine_sites <- pine_emep_sites %>%
  distinct(station) %>%
  mutate(Species = "Pine")

oak_sites <- oak_emep_sites %>%
  distinct(station) %>%
  mutate(Species = "Oak")

focal_sites <- bind_rows(
  pine_sites,
  oak_sites
) %>%
  left_join(
    site_lookup,
    by = c("station", "Species")
  )

#=====================================================
# EXTRACT TREE ABUNDANCE AT FOCAL SITES
#=====================================================

tree_sf <- st_as_sf(
  tree_grid,
  coords = c("LONG", "LAT"),
  crs = 4326
)

site_sf <- st_as_sf(
  focal_sites,
  coords = c("Longitude", "Latitude"),
  crs = 4326
)

nearest <- st_nearest_feature(
  site_sf,
  tree_sf
)

focal_sites <- focal_sites %>%
  mutate(
    GridLongitude = tree_grid$LONG[nearest],
    GridLatitude = tree_grid$LAT[nearest],
    
    TreesPerCell = case_when(
      Species == "Pine" ~ tree_grid$pine_uk[nearest],
      Species == "Oak" ~ tree_grid$oak_uk[nearest]
    ),
    
    EstimateType = "Nearest tree-cover grid"
  )

#=====================================================
# SAVE FOCAL SITE TREE ABUNDANCE
#=====================================================

write_csv(
  focal_sites,
  file.path(
    project_dir,
    "Data",
    "Processed",
    "Tree_cover",
    "focal_site_tree_abundance.csv"
  )
)

focal_sites %>%
  dplyr::select(
    station,
    Species,
    SiteType,
    Latitude,
    Longitude,
    GridLongitude,
    GridLatitude,
    TreesPerCell
  ) %>%
  print(n = Inf)

#=====================================================
# LOAD PHENOLOGY MODELS AND ERA5 GDD
#=====================================================

library(terra)
library(MASS)
library(tidyverse)

model_dir <- file.path(
  project_dir,
  "Outputs",
  "Models"
)

pine_male_model <- readRDS(
  file.path(
    model_dir,
    "Europe_pine_male_ordinal_model.rds"
  )
)

oak_male_model <- readRDS(
  file.path(
    model_dir,
    "Europe_oak_male_ordinal_model.rds"
  )
)

all_gdd_cum <- rast(
  file.path(
    project_dir,
    "Data",
    "Processed",
    "Climate",
    "Europe_ERA5_Cumulative_GDD_2026.tif"
  )
)

gdd_dates <- seq(
  as.Date("2026-01-01"),
  by = "day",
  length.out = nlyr(all_gdd_cum)
)

#=====================================================
# EXTRACT DAILY GDD AT FOCAL SITES
#=====================================================

site_points <- terra::vect(
  focal_sites,
  geom = c("Longitude", "Latitude"),
  crs = "EPSG:4326"
)

site_points <- terra::project(
  site_points,
  terra::crs(all_gdd_cum)
)

site_gdd <- terra::extract(
  all_gdd_cum,
  site_points
)

#=====================================================
# CONVERT EXTRACTED GDD TO LONG FORMAT
#=====================================================

# Remove the ID column and retain GDD values
gdd_values <- as.data.frame(
  site_gdd[, -1, drop = FALSE]
)

# Assign unique date-based column names
stopifnot(ncol(gdd_values) == length(gdd_dates))

names(gdd_values) <- as.character(gdd_dates)

# Add site identifiers
gdd_values$SiteID <- site_gdd$ID

# Convert to long format
site_gdd_long <- gdd_values %>%
  tidyr::pivot_longer(
    cols = -SiteID,
    names_to = "Date",
    values_to = "CumGDD"
  ) %>%
  mutate(
    Date = as.Date(Date)
  )

# Join site information
site_info <- focal_sites %>%
  mutate(
    SiteID = row_number()
  )

site_gdd_long <- site_gdd_long %>%
  left_join(
    site_info,
    by = "SiteID"
  )

#=====================================================
# PREDICT DAILY POLLEN RELEASE
#=====================================================

predict_release <- function(gdd, model, stage){
  
  out <- rep(NA_real_, length(gdd))
  
  keep <- !is.na(gdd) & is.finite(gdd)
  
  if(any(keep)){
    
    probs <- predict(
      model,
      newdata = data.frame(
        CumGDD = gdd[keep]
      ),
      type = "probs"
    )
    
    out[keep] <- probs[, as.character(stage)]
  }
  
  out
}

site_gdd_long <- site_gdd_long %>%
  group_by(Species) %>%
  mutate(
    ReleaseProbability = if(
      first(Species) == "Pine"
    ){
      predict_release(CumGDD, pine_male_model, 3)
    } else {
      predict_release(CumGDD, oak_male_model, 4)
    }
  ) %>%
  ungroup()

site_gdd_long %>%
  group_by(station, Species) %>%
  summarise(
    PeakProbability = max(
      ReleaseProbability,
      na.rm = TRUE
    ),
    PeakDate = Date[
      which.max(ReleaseProbability)
    ],
    .groups = "drop"
  ) %>%
  print(n = Inf)

#=====================================================
# LOCAL POLLEN EMISSION PARAMETERS
#=====================================================

emission_params <- tibble(
  Species = c("Pine", "Oak"),
  PollenPerTree = c(2e9, 1.76e11)
)

#=====================================================
# CALCULATE DAILY LOCAL POLLEN EMISSIONS
#=====================================================

site_emissions <- site_gdd_long %>%
  left_join(
    emission_params,
    by = "Species"
  ) %>%
  group_by(
    station,
    Species
  ) %>%
  arrange(
    Date,
    .by_group = TRUE
  ) %>%
  mutate(
    # Total probability across the season
    TotalReleaseWeight = sum(
      ReleaseProbability,
      na.rm = TRUE
    ),
    
    # Proportion of seasonal pollen released each day
    DailyReleaseFraction = if_else(
      TotalReleaseWeight > 0,
      ReleaseProbability / TotalReleaseWeight,
      0
    ),
    
    # Total pollen released within the grid cell each day
    DailyPollenGrains =
      TreesPerCell *
      PollenPerTree *
      DailyReleaseFraction,
    
    # Convert to emission flux (grains m-2 s-1)
    Emission_grains_m2_s =
      DailyPollenGrains /
      (9000000 * 86400)
  ) %>%
  ungroup()

site_emissions %>%
  dplyr::select(
    station,
    Species,
    Date,
    TreesPerCell,
    ReleaseProbability,
    DailyReleaseFraction,
    Emission_grains_m2_s
  ) %>%
  head(20)

#=====================================================
# EMISSION SUMMARY
#=====================================================

emission_summary <- site_emissions %>%
  group_by(
    station,
    Species
  ) %>%
  summarise(
    TreesPerCell = first(TreesPerCell),
    
    PeakEmission = max(
      Emission_grains_m2_s,
      na.rm = TRUE
    ),
    
    PeakDate = Date[
      which.max(Emission_grains_m2_s)
    ],
    
    SeasonalPollenGrains = sum(
      DailyPollenGrains,
      na.rm = TRUE
    ),
    
    .groups = "drop"
  )

print(
  emission_summary,
  n = Inf
)

#=====================================================
# PLOT LOCAL POLLEN EMISSIONS
#=====================================================

plot_emissions <- function(species_name){
  
  ggplot(
    site_emissions %>%
      filter(Species == species_name),
    aes(
      x = Date,
      y = Emission_grains_m2_s
    )
  ) +
    geom_line(
      colour = "#D95F02",
      linewidth = 0.8
    ) +
    facet_wrap(
      ~station,
      scales = "free_y",
      ncol = 3
    ) +
    theme_classic(
      base_size = 12
    ) +
    labs(
      title = paste(
        "Modelled Local Pollen Emissions:",
        species_name
      ),
      x = "Date",
      y = expression(
        "Pollen emission (grains m"^-2 *
          " s"^-1 * ")"
      )
    )
}

pine_emission_plot <- plot_emissions("Pine")
oak_emission_plot <- plot_emissions("Oak")

pine_emission_plot
oak_emission_plot

#=====================================================
# SAVE LOCAL EMISSION OUTPUTS
#=====================================================

emission_dir <- file.path(
  project_dir,
  "Data",
  "Processed",
  "Emissions"
)

dir.create(
  emission_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

write_csv(
  site_emissions,
  file.path(
    emission_dir,
    "Focal_Site_Daily_Emissions_2026.csv"
  )
)

write_csv(
  emission_summary,
  file.path(
    emission_dir,
    "Focal_Site_Emission_Summary_2026.csv"
  )
)

ggsave(
  file.path(
    emission_dir,
    "Pine_Local_Emissions.png"
  ),
  pine_emission_plot,
  width = 12,
  height = 12,
  dpi = 300
)

ggsave(
  file.path(
    emission_dir,
    "Oak_Local_Emissions.png"
  ),
  oak_emission_plot,
  width = 12,
  height = 8,
  dpi = 300
)

#=====================================================
# MODEL FEMALE RECEPTIVITY AT FOCAL SITES
#=====================================================

pine_female_model <- readRDS(
  file.path(
    model_dir,
    "Europe_pine_female_ordinal_model.rds"
  )
)

predict_female_receptivity <- function(gdd){
  
  out <- rep(NA_real_, length(gdd))
  
  keep <- !is.na(gdd) & is.finite(gdd)
  
  if(any(keep)){
    
    probs <- predict(
      pine_female_model,
      newdata = data.frame(
        CumGDD = gdd[keep]
      ),
      type = "probs"
    )
    
    out[keep] <- probs[, "3"]
  }
  
  out
}

site_emissions$FemaleReceptivity <- NA_real_

pine_rows <- site_emissions$Species == "Pine"

site_emissions$FemaleReceptivity[pine_rows] <-
  predict_female_receptivity(
    site_emissions$CumGDD[pine_rows]
  )

#=====================================================
# PREPARE SPECIES-SPECIFIC EMEP POLLEN
#=====================================================

pine_incoming <- pine_emep_sites %>%
  mutate(
    Species = "Pine",
    Date = as.Date(date)
  ) %>%
  tidyr::pivot_longer(
    cols = any_of(c(
      "LF_poll_g_m3_Bush",
      "LF_poll_g_m3_Tarn",
      "LF_poll_g_m3_Yair"
    )),
    names_to = "PollenSource",
    values_to = "Concentration"
  ) %>%
  mutate(
    PollenSource = str_remove(
      PollenSource,
      "LF_poll_g_m3_"
    )
  ) %>%
  dplyr::select(
    station,
    Species,
    Date,
    PollenSource,
    Concentration
  )

oak_incoming <- oak_emep_sites %>%
  mutate(
    Species = "Oak",
    Date = as.Date(date)
  ) %>%
  tidyr::pivot_longer(
    cols = any_of(c(
      "LF_poll_g_m3_Bush",
      "LF_poll_g_m3_Fellside",
      "LF_poll_g_m3_Yair"
    )),
    names_to = "PollenSource",
    values_to = "Concentration"
  ) %>%
  mutate(
    PollenSource = str_remove(
      PollenSource,
      "LF_poll_g_m3_"
    )
  ) %>%
  dplyr::select(
    station,
    Species,
    Date,
    PollenSource,
    Concentration
  )

emep_incoming <- bind_rows(
  pine_incoming,
  oak_incoming
)

#=====================================================
# SITE POLLEN OVERLAP PLOT
#=====================================================

library(patchwork)

plot_site_pollen <- function(site_name, species_name){
  
  local <- site_emissions %>%
    filter(
      station == site_name,
      Species == species_name
    )
  
  incoming <- emep_incoming %>%
    filter(
      station == site_name,
      Species == species_name
    )
  #----------------------------------
  # COMMON DATE RANGE
  #----------------------------------
  
  date_limits <- range(
    incoming$Date,
    na.rm = TRUE
  )
  
  #----------------------------------
  # PANEL A: LOCAL EMISSIONS
  #----------------------------------
  
  p1 <- ggplot(
    local,
    aes(
      x = Date,
      y = Emission_grains_m2_s
    )
  ) +
    geom_line(
      colour = "#D95F02",
      linewidth = 0.9
    ) + scale_x_date(
      limits = date_limits,
      date_breaks = "1 week",
      date_labels = "%d %b"
    ) +
    theme_classic() +
    labs(
      title = "Local pollen emissions",
      x = NULL,
      y = expression(
        "grains m"^-2 * " s"^-1
      )
    )
  
  #----------------------------------
# PANEL B: INCOMING EMEP POLLEN
#----------------------------------

p2 <- ggplot(
 incoming,
 aes(
  x = Date,
  y = Concentration,
  colour = PollenSource
 )
) +
 geom_line(
  linewidth = 0.8
 ) +
 scale_y_continuous(
  trans = scales::pseudo_log_trans(
   sigma = 1e-8
  ),
  labels = scales::label_scientific(
   digits = 2
  )
 ) +
 scale_x_date(
  limits = date_limits,
  date_breaks = "1 week",
  date_labels = "%d %b"
 ) +
 theme_classic() +
 labs(
  title = "EMEP airborne pollen",
  x = NULL,
  y = "Concentration (g/m³, pseudo-log)",
  colour = "Source"
 )
  
  #----------------------------------
  # PANEL C: FEMALE RECEPTIVITY
  #----------------------------------
  
  if(species_name == "Pine"){
    
    p3 <- ggplot(
      local,
      aes(
        x = Date,
        y = FemaleReceptivity
      )
    ) +
      geom_line(
        colour = "#238B45",
        linewidth = 0.9
      ) +
      scale_y_continuous(
        limits = c(0, 1)
      ) +
      scale_x_date(
        limits = date_limits,
        date_breaks = "1 week",
        date_labels = "%d %b"
      ) +
      theme_classic() +
      labs(
        title = "Female receptivity",
        x = "Date",
        y = "Probability"
      )
    
    combined <- p1 / p2 / p3
    
  } else {
    
    combined <- p1 / p2
    
  }
  
  combined +
    plot_annotation(
      title = paste(
        site_name,
        "(",
        species_name,
        ")"
      )
    )
}

#=====================================================
# GENERATE SITE FIGURES
#=====================================================

site_plot_dir <- file.path(
  project_dir,
  "Outputs",
  "Figures",
  "Site_Pollen_Overlap"
)

dir.create(
  site_plot_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

for(i in seq_len(nrow(focal_sites))){
  
  site_name <- focal_sites$station[i]
  species_name <- focal_sites$Species[i]
  
  p <- plot_site_pollen(
    site_name,
    species_name
  )
  
  filename <- paste0(
    gsub("[^A-Za-z0-9]+", "_", site_name),
    "_",
    species_name,
    "_Pollen_Overlap.png"
  )
  
  ggsave(
    file.path(
      site_plot_dir,
      filename
    ),
    p,
    width = 10,
    height = if(species_name == "Pine") 9 else 7,
    dpi = 300
  )
  
}

#=====================================================
# ESTIMATE LOCAL AIRBORNE POLLEN CONCENTRATION
# Steady-state box model with deposition
#=====================================================

box_params <- tibble(
  Species = c("Pine", "Oak"),
  
  # Effective deposition velocity (m/s)
  DepositionVelocity = c(
    0.0432,
    0.0368
  ),
  
  # Effective pollen grain mass (g)
  GrainMass = c(
    7.36e-9,
    5.79e-9
  )
)

# Initial assumptions
source_length <- 3000
mixing_depth <- 50
wind_speed <- 3

site_emissions <- site_emissions %>%
  dplyr::mutate(
    LocalConcentration_grains_m3 =
      (
        source_length *
          Emission_grains_m2_s
      ) /
      (
        mixing_depth * wind_speed +
          DepositionVelocity * source_length
      ),
    
    LocalConcentration_g_m3 =
      LocalConcentration_grains_m3 *
      GrainMass
  )
#=====================================================
# BOX MODEL OUTPUT DIRECTORY
#=====================================================

box_plot_dir <- file.path(
  project_dir,
  "Outputs",
  "Figures",
  "Site_Pollen_Overlap_BoxModel"
)

dir.create(
  box_plot_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

#=====================================================
# PLOT FUNCTION
#=====================================================

plot_site_pollen_box <- function(site_name, species_name){
  
  local <- site_emissions %>%
    filter(
      station == site_name,
      Species == species_name
    )
  
  incoming <- emep_incoming %>%
    filter(
      station == site_name,
      Species == species_name
    )
  #----------------------------------
  # COMMON DATE RANGE
  #----------------------------------
  
  date_limits <- range(
    incoming$Date,
    na.rm = TRUE
  )
  
  #----------------------------------
  # PANEL A: ESTIMATED LOCAL AIRBORNE POLLEN
  #----------------------------------
  
  p1 <- ggplot(
    local,
    aes(
      x = Date,
      y = LocalConcentration_g_m3
    )
  ) +
    geom_line(
      colour = "#D95F02",
      linewidth = 0.9
    ) +
    scale_y_continuous(
      trans = scales::pseudo_log_trans(
        sigma = 1e-8
      ),
      labels = scales::label_scientific(
        digits = 2
      )
    ) +
    scale_x_date(
      limits = date_limits,
      date_breaks = "2 weeks",
      date_labels = "%d %b"
    ) +
    theme_classic() +
    labs(
      title = "Estimated local airborne pollen (box model)",
      x = NULL,
      y = "Concentration (g/m³, pseudo-log)"
    )
  
  #----------------------------------
  # PANEL B: INCOMING EMEP POLLEN
  #----------------------------------
  
  p2 <- ggplot(
    incoming,
    aes(
      x = Date,
      y = Concentration,
      colour = PollenSource
    )
  ) +
    geom_line(
      linewidth = 0.8
    ) +
    scale_y_continuous(
      trans = scales::pseudo_log_trans(
        sigma = 1e-8
      ),
      labels = scales::label_scientific(
        digits = 2
      )
    ) +
    scale_x_date(
      limits = date_limits,
      date_breaks = "1 week",
      date_labels = "%d %b"
    ) +
    theme_classic() +
    labs(
      title = "EMEP airborne pollen",
      x = NULL,
      y = "Concentration (g/m³, pseudo-log)",
      colour = "Source"
    )
  
  #----------------------------------
  # PANEL C: FEMALE RECEPTIVITY
  #----------------------------------
  
  if(species_name == "Pine"){
    
    p3 <- ggplot(
      local,
      aes(
        x = Date,
        y = FemaleReceptivity
      )
    ) +
      geom_line(
        colour = "#238B45",
        linewidth = 0.9
      ) +
      scale_y_continuous(
        limits = c(0, 1)
      ) +
      scale_x_date(
        limits = date_limits,
        date_breaks = "1 week",
        date_labels = "%d %b"
      ) +
      theme_classic() +
      labs(
        title = "Female receptivity",
        x = "Date",
        y = "Probability"
      )
    
    combined <- p1 / p2 / p3
    
  } else {
    
    combined <- p1 / p2
    
  }
  
  combined +
    plot_annotation(
      title = paste(
        site_name,
        "(",
        species_name,
        ")"
      )
    )
}

#=====================================================
# GENERATE BOX MODEL SITE FIGURES
#=====================================================

for(i in seq_len(nrow(focal_sites))){
  
  site_name <- focal_sites$station[i]
  species_name <- focal_sites$Species[i]
  
  p <- plot_site_pollen_box(
    site_name,
    species_name
  )
  
  filename <- paste0(
    gsub("[^A-Za-z0-9]+", "_", site_name),
    "_",
    species_name,
    "_BoxModel_Pollen_Overlap.png"
  )
  
  ggsave(
    file.path(
      box_plot_dir,
      filename
    ),
    p,
    width = 10,
    height = if(species_name == "Pine") 9 else 7,
    dpi = 300
  )
  
}

#=====================================================
# GENERATE BOX MODEL SITE FIGURES
#=====================================================

for(i in seq_len(nrow(focal_sites))){
  
  site_name <- focal_sites$station[i]
  species_name <- focal_sites$Species[i]
  
  p <- plot_site_pollen_box(
    site_name,
    species_name
  )
  
  filename <- paste0(
    gsub("[^A-Za-z0-9]+", "_", site_name),
    "_",
    species_name,
    "_BoxModel_Pollen_Overlap.png"
  )
  
  ggsave(
    file.path(
      box_plot_dir,
      filename
    ),
    p,
    width = 10,
    height = if(species_name == "Pine") 9 else 7,
    dpi = 300
  )
  
}