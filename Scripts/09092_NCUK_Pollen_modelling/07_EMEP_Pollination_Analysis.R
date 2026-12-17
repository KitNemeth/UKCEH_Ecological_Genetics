#=====================================================
# NCUK POLLEN MODELLING
# 07_Pollination_Likelihood.R
#
# Purpose:
# Quantify potential Scots pine pollination across
# the UK by combining modelled female receptivity
# with EMEP atmospheric pollen transport simulations
# from Bush, Tarn and Yair source populations.
#
# Inputs:
#   pine_female_ordinal_model.rds
#   ERA5_Cumulative_GDD_2026.tif
#   EMEP4UK_pollen_HI_scpine.nc
#
# Outputs:
#   Female receptivity probability maps
#   Bush pollination potential maps
#   Tarn pollination potential maps
#   Yair pollination potential maps
#   Cumulative pollination maps
#
#=====================================================

library(terra)
library(ncdf4)
library(tidyverse)
library(MASS)
library(gganimate)
library(gifski)
library(rnaturalearth)
library(sf)
library(maptiles)
library(ggspatial)
library(patchwork)
library(dplyr)

#=====================================================
# PROJECT PATHS
#=====================================================

project_dir <- "P:/09092_NCUK_Pollen_modelling"

processed_dir <- file.path(
  project_dir,
  "Data",
  "Processed"
)

output_dir <- file.path(
  project_dir,
  "Outputs",
  "Maps"
)

model_dir <- file.path(
  project_dir,
  "Outputs",
  "Models"
)

table_dir <- file.path(
  project_dir,
  "Outputs",
  "Tables"
)

pollination_dir <- file.path(
  project_dir,
  "Outputs",
  "Maps",
  "Pollination_Potential"
)

pollination_processed_dir <- file.path(
  project_dir,
  "Outputs",
  "Pollination_Potential"
)


dir.create(
  pollination_processed_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  pollination_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  table_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

#=====================================================
# LOAD ERA5 CUMULATIVE GDD
#=====================================================

all_gdd_cum <- rast(
  file.path(
    processed_dir,
    "Climate",
    "Europe_ERA5_Cumulative_GDD_2026.tif"
  )
)



#=====================================================
# LOAD EMEP POLLEN
#=====================================================

emep_file <- file.path(
  processed_dir,
  "EMEP",
  "HI_output",
  "pine_nc",
  "EMEP4UK_pollen_HI_scpine.nc"
)

nc <- nc_open(emep_file)

time <- ncvar_get(
  nc,
  "time"
)

emep_dates <- as.Date(
  time,
  origin = "1900-01-01"
)

nc_close(nc)

emep_bush <- rast(
  emep_file,
  subds = "pollen_scpine_Bush"
)

emep_tarn <- rast(
  emep_file,
  subds = "pollen_scpine_Tarn"
)

emep_yair <- rast(
  emep_file,
  subds = "pollen_scpine_Yair"
)

#=====================================================
# LOAD FEMALE PHENOLOGY MODEL
#=====================================================

pine_female_model <- readRDS(
  file.path(
    model_dir,
    "pine_female_ordinal_model.rds"
  )
)

#=====================================================
# LOAD TREE ABUNDANCE
#=====================================================

tree_grid <- read_csv(
  "P:/09092_NCUK_Pollen_modelling/Data/Processed/Tree_cover/trees_uk_grid.csv",
  show_col_types = FALSE
)

pine_points <- vect(
  tree_grid,
  geom = c("LONG", "LAT"),
  crs = "EPSG:4326"
)

pine_abundance <- rasterize(
  pine_points,
  emep_bush[[1]],
  field = "pine_uk"
)

pine_abundance_scaled <-
  sqrt(pine_abundance)

pine_abundance_scaled <-
  pine_abundance_scaled /
  global(
    pine_abundance_scaled,
    "max",
    na.rm = TRUE
  )[1,1]

#=====================================================
# Create land mask
#=====================================================

uk_land <- ne_countries(
  scale = "large",
  returnclass = "sf"
)

uk_land_vect <- vect(uk_land)

uk_land_vect <- project(
  uk_land_vect,
  crs(emep_bush)
)

uk_bbox <- st_bbox(
  c(
    xmin = -11,
    xmax = 3,
    ymin = 49,
    ymax = 61
  ),
  crs = st_crs(4326)
)

relief <- get_tiles(
  st_as_sfc(uk_bbox),
  provider = "Esri.WorldShadedRelief",
  zoom = 6,
  crop = TRUE
)

add_basemap <- function() {
  list(
    layer_spatial(relief),
    coord_sf(
      xlim = c(-11, 3),
      ylim = c(49, 61),
      expand = FALSE
    )
  )
}

#=====================================================
# FEMALE RECEPTIVITY PROBABILITY
#=====================================================

predict_female_receptive_prob <- function(x){
  
  out <- rep(
    NA_real_,
    length(x)
  )
  
  keep <- !is.na(x)
  
  if(any(keep)){
    
    probs <- predict(
      pine_female_model,
      newdata = data.frame(
        CumGDD = x[keep]
      ),
      type = "probs"
    )
    
    out[keep] <- probs[, "3"]
    
  }
  
  out
  
}

female_receptive_maps <- rast(
  lapply(
    seq_len(nlyr(all_gdd_cum)),
    function(i){
      
      app(
        all_gdd_cum[[i]],
        predict_female_receptive_prob
      )
      
    }
  )
)

#=====================================================
# MATCH PHENOLOGY AND EMEP DATES
#=====================================================

phenology_dates <- seq(
  as.Date("2026-01-01"),
  by = "day",
  length.out = nlyr(all_gdd_cum)
)

match_idx <- match(
  emep_dates,
  phenology_dates
)

#=====================================================
# RESAMPLE TO EMEP GRID
#=====================================================

female_receptive_emep <- rast(
  lapply(
    seq_len(nlyr(female_receptive_maps)),
    function(i){
      
      resample(
        female_receptive_maps[[i]],
        emep_bush[[1]],
        method = "bilinear"
      )
      
    }
  )
)
female_receptive_emep <-
  female_receptive_emep *
  pine_abundance_scaled

#=====================================================
# POLLINATION POTENTIAL
#
# Female receptivity × pine abundance × airborne pollen
#=====================================================

calculate_pollination <- function(
    pollen_stack
){
  
  rast(
    lapply(
      seq_along(emep_dates),
      function(i){
        
        female <-
          female_receptive_emep[[match_idx[i]]]
        
        female *
          pollen_stack[[i]]
      }
    )
  )
  
}

pollination_bush <- calculate_pollination(
  emep_bush
)

pollination_tarn <- calculate_pollination(
  emep_tarn
)

pollination_yair <- calculate_pollination(
  emep_yair
)

#=====================================================
# CUMULATIVE POLLINATION POTENTIAL
#=====================================================

bush_total <- app(
  pollination_bush,
  sum,
  na.rm = TRUE
)

tarn_total <- app(
  pollination_tarn,
  sum,
  na.rm = TRUE
)

yair_total <- app(
  pollination_yair,
  sum,
  na.rm = TRUE
)

bush_total_df <- as.data.frame(
  bush_total,
  xy = TRUE,
  na.rm = TRUE
)

names(bush_total_df)[3] <- "Potential"

yair_total_df <- as.data.frame(
  yair_total,
  xy = TRUE,
  na.rm = TRUE
)

names(yair_total_df)[3] <- "Potential"

tarn_total_df <- as.data.frame(
  tarn_total,
  xy = TRUE,
  na.rm = TRUE
)

names(tarn_total_df)[3] <- "Potential"

prepare_pollination_df <- function(df){
  
  df <- df %>%
    filter(Potential > 1e-10) %>%
    mutate(
      LogPotential =
        log10(Potential + 1e-12)
    )
  
  rng <- range(
    df$LogPotential,
    na.rm = TRUE
  )
  
  df %>%
    mutate(
      RelativePotential =
        (LogPotential - rng[1]) /
        (rng[2] - rng[1])
    )
  
}

bush_total_df <- prepare_pollination_df(bush_total_df)
tarn_total_df <- prepare_pollination_df(tarn_total_df)
yair_total_df <- prepare_pollination_df(yair_total_df)

#=====================================================
# PLOT CUMULATIVE POLLINATION POTENTIAL
#=====================================================

plot_pollination <- function(df, title_text){
  
  ggplot() +
    
    add_basemap() +
    
    geom_raster(
      data = df,
      aes(
        x = x,
        y = y,
        fill = RelativePotential
      ),
      alpha = 0.8
    ) +
    
    scale_fill_gradientn(
      colours = c(
        "#fff7bc",
        "#fec44f",
        "#fe9929",
        "#ec7014",
        "#cc4c02",
        "#993404"
      ),
      limits = c(0, 1),
      breaks = c(0, 0.25, 0.5, 0.75, 1),
      labels = c(
        "Very low",
        "Low",
        "Moderate",
        "High",
        "Very high"
      ),
      name = "Relative\npollination\npotential"
    ) +
    
    labs(
      title = title_text
    ) +
    
    theme_minimal() +
    
    theme(
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      panel.grid = element_blank(),
      
      plot.title = element_text(
        face = "bold",
        size = 18,
        hjust = 0.5
      ),
      
      legend.title = element_text(
        face = "bold",
        size = 12
      ),
      
      legend.text = element_text(
        size = 11
      )
    )
  
}

#=====================================================
# VISUALISATION
#
# Log-transform for display only
#=====================================================



p_bush <- plot_pollination(
  bush_total_df,
  "Bush"
)

p_tarn <- plot_pollination(
  tarn_total_df,
  "Tarn"
)

p_yair <- plot_pollination(
  yair_total_df,
  "Yair"
)

ggsave(
  file.path(
    pollination_dir,
    "Bush_Cumulative_Pollination_Potential.png"
  ),
  p_bush,
  width = 8,
  height = 8,
  dpi = 300
)

ggsave(
  file.path(
    pollination_dir,
    "Tarn_Cumulative_Pollination_Potential.png"
  ),
  p_tarn,
  width = 8,
  height = 8,
  dpi = 300
)

ggsave(
  file.path(
    pollination_dir,
    "Yair_Cumulative_Pollination_Potential.png"
  ),
  p_yair,
  width = 8,
  height = 8,
  dpi = 300
)

combined_pollination <-
  
  p_bush +
  p_tarn +
  p_yair +
  
  plot_layout(
    ncol = 3
  ) +
  
  plot_annotation(
    title = "Relative Pollination Potential from High-Intensity Sites"
  )

ggsave(
  file.path(
    pollination_dir,
    "Pollination_Potential_Comparison.png"
  ),
  combined_pollination,
  width = 18,
  height = 7,
  dpi = 300
)
#=====================================================
# RASTER TO DATAFRAME
#=====================================================

raster_to_df <- function(
    raster_stack,
    value_name,
    dates
){
  
  bind_rows(
    
    lapply(
      seq_len(nlyr(raster_stack)),
      function(i){
        
        tmp <- as.data.frame(
          raster_stack[[i]],
          xy = TRUE,
          na.rm = TRUE
        )
        
        names(tmp)[3] <- value_name
        
        tmp$Date <- dates[i]
        
        tmp
        
      }
    )
    
  )
  
}

prepare_pollination_animation_df <- function(df){
  
  df <- df %>%
    filter(Potential > 1e-10)
  
  rng <- range(
    log10(df$Potential + 1e-12),
    na.rm = TRUE
  )
  
  df %>%
    mutate(
      RelativePotential =
        (
          log10(Potential + 1e-12) -
            rng[1]
        ) /
        (
          rng[2] - rng[1]
        )
    )
  
}

pollination_summary <- tibble(
  
  Source = c(
    "Bush",
    "Tarn",
    "Yair"
  ),
  
  MaxPotential = c(
    global(bush_total, "max", na.rm = TRUE)[1,1],
    global(tarn_total, "max", na.rm = TRUE)[1,1],
    global(yair_total, "max", na.rm = TRUE)[1,1]
  ),
  
  MeanPotential = c(
    global(bush_total, "mean", na.rm = TRUE)[1,1],
    global(tarn_total, "mean", na.rm = TRUE)[1,1],
    global(yair_total, "mean", na.rm = TRUE)[1,1]
  ),
  
  TotalPotential = c(
    global(bush_total, "sum", na.rm = TRUE)[1,1],
    global(tarn_total, "sum", na.rm = TRUE)[1,1],
    global(yair_total, "sum", na.rm = TRUE)[1,1]
  )
  
)

write_csv(
  pollination_summary,
  file.path(
    table_dir,
    "Pollination_Potential_Summary.csv"
  )
)

#=====================================================
# POLLINATION GIFS - STATIC FRAMES
#=====================================================

create_pollination_gif <- function(
    df,
    site_name
){
  
  frame_dir <- file.path(
    pollination_dir,
    paste0(site_name, "_frames")
  )
  
  dir.create(
    frame_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  dates <- sort(unique(df$Date))
  
  # Remove old frames
  old_frames <- list.files(
    frame_dir,
    pattern = "^frame_[0-9]+\\.png$",
    full.names = TRUE
  )
  
  if(length(old_frames) > 0){
    file.remove(old_frames)
  }
  
  for(i in seq_along(dates)){
    
    this_date <- dates[i]
    
    this_df <- df %>%
      filter(Date == this_date)
    
    p <- ggplot() +
      
      add_basemap() +
      
      geom_raster(
        data = this_df,
        aes(
          x = x,
          y = y,
          fill = RelativePotential
        ),
        alpha = 0.8
      ) +
      
      scale_fill_gradientn(
        colours = c(
          "#fff7bc",
          "#fec44f",
          "#fe9929",
          "#ec7014",
          "#cc4c02",
          "#993404"
        ),
        limits = c(0,1),
        breaks = c(0, 0.25, 0.5, 0.75, 1),
        labels = c(
          "Very low",
          "Low",
          "Moderate",
          "High",
          "Very high"
        ),
        name = "Relative\npollination\npotential"
      ) +
      
      labs(
        title = paste(
          "Pollination Potential from",
          site_name
        ),
        subtitle = format(
          this_date,
          "%d %b %Y"
        )
      ) +
      
      theme_minimal() +
      
      theme(
        axis.title = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        panel.grid = element_blank(),
        
        plot.title = element_text(
          face = "bold",
          size = 18,
          hjust = 0.5
        ),
        
        plot.subtitle = element_text(
          size = 15,
          hjust = 0.5
        ),
        
        legend.title = element_text(
          face = "bold",
          size = 12
        ),
        
        legend.text = element_text(
          size = 11
        )
      )
    
    ggsave(
      file.path(
        frame_dir,
        sprintf("frame_%03d.png", i)
      ),
      p,
      width = 12,
      height = 9,
      dpi = 100
    )
    
    message(
      site_name,
      ": ",
      i,
      "/",
      length(dates)
    )
    
  }
  
  frames <- list.files(
    frame_dir,
    pattern = "^frame_[0-9]+\\.png$",
    full.names = TRUE
  )
  
  frames <- sort(frames)
  
  gifski::gifski(
    png_files = frames,
    gif_file = file.path(
      pollination_dir,
      paste0(
        site_name,
        "_Pollination_Potential.gif"
      )
    ),
    width = 1200,
    height = 900,
    delay = 0.2,
    loop = TRUE
  )
  
}

#=====================================================
# PREPARE GIF DATA
#=====================================================

bush_df <- prepare_pollination_animation_df(
  raster_to_df(
    pollination_bush,
    "Potential",
    emep_dates
  )
)

tarn_df <- prepare_pollination_animation_df(
  raster_to_df(
    pollination_tarn,
    "Potential",
    emep_dates
  )
)

yair_df <- prepare_pollination_animation_df(
  raster_to_df(
    pollination_yair,
    "Potential",
    emep_dates
  )
)

create_pollination_gif(
  bush_df,
  "Bush"
)

create_pollination_gif(
  tarn_df,
  "Tarn"
)

create_pollination_gif(
  yair_df,
  "Yair"
)
