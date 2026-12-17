#=====================================================
# NCUK POLLEN MODELLING
# 06_Phenology_Mapping.R
#
# Purpose:
# Generate modelled UK phenology maps and GIFs
# using fitted ordinal models and ERA5 GDD.
#
# Inputs:
#   pine_combined_gdd.csv
#   oak_combined_gdd.csv
#   pine_male_ordinal_model.rds
#   oak_male_ordinal_model.rds
#   pine_bud_ordinal_model.rds
#   oak_bud_ordinal_model.rds
#   pine_female_ordinal_model.rds
#   ERA5_Cumulative_GDD_2026.tif
#
# Outputs:
#   Male phenology maps
#   Budburst maps
#   Female phenology maps
#   Pollen release maps
#   Combined GIFs
#=====================================================

library(tidyverse)
library(terra)
library(MASS)
library(ggplot2)
library(gganimate)
library(gifski)
library(patchwork)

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

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

model_dir <- file.path(
  processed_dir,
  "Models"
)

prediction_dir <- file.path(
  processed_dir,
  "Predictions"
)

dir.create(
  prediction_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

#=====================================================
# LOAD PROCESSED DATA
#=====================================================

pine_combined <- read_csv(
  file.path(
    processed_dir,
    "Phenology",
    "pine_combined_gdd.csv"
  ),
  show_col_types = FALSE
)

oak_combined <- read_csv(
  file.path(
    processed_dir,
    "Phenology",
    "oak_combined_gdd.csv"
  ),
  show_col_types = FALSE
)

#=====================================================
# LOAD FITTED MODELS
#=====================================================

pine_ord_model <- readRDS(
  file.path(
    model_dir,
    "pine_male_ordinal_model.rds"
  )
)

oak_ord_model <- readRDS(
  file.path(
    model_dir,
    "oak_male_ordinal_model.rds"
  )
)

pine_bud_model <- readRDS(
  file.path(
    model_dir,
    "pine_bud_ordinal_model.rds"
  )
)

oak_bud_model <- readRDS(
  file.path(
    model_dir,
    "oak_bud_ordinal_model.rds"
  )
)

pine_female_model <- readRDS(
  file.path(
    model_dir,
    "pine_female_ordinal_model.rds"
  )
)

#=====================================================
# LOAD ERA5 CUMULATIVE GDD
#=====================================================

all_gdd_cum <- rast(
  file.path(
    processed_dir,
    "Climate",
    "ERA5_Cumulative_GDD_2026.tif"
  )
)

#-----------------------------------------------------
# PREDICTION FUNCTION
#-----------------------------------------------------

predict_stage <- function(x, model){
  
  out <- rep(NA_real_, length(x))
  
  keep <- !is.na(x)
  
  if(any(keep)){
    
    probs <- predict(
      model,
      newdata = data.frame(
        CumGDD = x[keep]
      ),
      type = "probs"
    )
    
    stage_levels <- as.numeric(
      colnames(probs)
    )
    
    out[keep] <- stage_levels[
      apply(
        probs,
        1,
        which.max
      )
    ]
    
  }
  
  out
  
}

#-----------------------------------------------------
# PREDICT UK PHENOLOGY
#-----------------------------------------------------

pine_stage_maps <- rast(
  lapply(
    seq_len(nlyr(all_gdd_cum)),
    function(i){
      
      app(
        all_gdd_cum[[i]],
        function(x){
          predict_stage(
            x,
            pine_ord_model
          )
        }
      )
      
    }
  )
)

oak_stage_maps <- rast(
  lapply(
    seq_len(nlyr(all_gdd_cum)),
    function(i){
      
      app(
        all_gdd_cum[[i]],
        function(x){
          predict_stage(
            x,
            oak_ord_model
          )
        }
      )
      
    }
  )
)

#-----------------------------------------------------
# REMOVE CELLS THAT NEVER PROGRESS
#-----------------------------------------------------

pine_max_stage <- app(
  pine_stage_maps,
  max,
  na.rm = TRUE
)

oak_max_stage <- app(
  oak_stage_maps,
  max,
  na.rm = TRUE
)

pine_stage_maps <- ifel(
  pine_max_stage > 1,
  pine_stage_maps,
  NA
)

oak_stage_maps <- ifel(
  oak_max_stage > 1,
  oak_stage_maps,
  NA
)

#-----------------------------------------------------
# STATIC CHECK MAPS
#-----------------------------------------------------

plot(
  pine_stage_maps[[120]],
  main = "Predicted Scots Pine Stage"
)

plot(
  oak_stage_maps[[120]],
  main = "Predicted Oak Stage"
)

#-----------------------------------------------------
# CONVERT TO DATAFRAME
#-----------------------------------------------------

origin_date <- as.Date(
  "2026-01-01"
)

#-----------------------------------------------------
# RASTER TO DATAFRAME
#-----------------------------------------------------

raster_to_df <- function(
    raster_stack,
    value_name,
    origin_date
){
  
  bind_rows(
    
    lapply(
      seq_len(
        nlyr(raster_stack)
      ),
      function(i){
        
        tmp <- as.data.frame(
          raster_stack[[i]],
          xy = TRUE,
          na.rm = TRUE
        )
        
        names(tmp)[3] <- value_name
        
        tmp$Date <- origin_date + (i - 1)
        
        tmp
        
      }
    )
    
  )
  
}

#-----------------------------------------------------
# MALE PHENOLOGY DATAFRAMES
#-----------------------------------------------------

pine_df <- raster_to_df(
  pine_stage_maps,
  "Stage",
  origin_date
)

oak_df <- raster_to_df(
  oak_stage_maps,
  "Stage",
  origin_date
)

write_csv(
  pine_df,
  file.path(
    prediction_dir,
    "pine_male_predictions.csv"
  )
)

write_csv(
  oak_df,
  file.path(
    prediction_dir,
    "oak_male_predictions.csv"
  )
)

#-----------------------------------------------------
# STAGE COLOURS
#-----------------------------------------------------

pine_cols <- c(
  "1" = "#08306B",
  "2" = "#4DAF4A",
  "3" = "#FFD92F",
  "4" = "#D73027"
)

oak_cols <- c(
  "1" = "#08306B",
  "2" = "#4DAF4A",
  "3" = "#FDAE61",
  "4" = "#FFD92F",
  "5" = "#D73027"
)

pine_labels <- c(
  "1" = "Dormant",
  "2" = "Cone development",
  "3" = "Pollen release",
  "4" = "Post-release"
)

oak_labels <- c(
  "1" = "Dormant",
  "2" = "Catkin initiation",
  "3" = "Catkin expansion",
  "4" = "Flowering",
  "5" = "Post-flowering"
)

#-----------------------------------------------------
# COMMON THEME
#-----------------------------------------------------

phenology_theme <- theme_void() +
  theme(
    panel.background = element_rect(
      fill = "#D9ECF7",
      colour = NA
    ),
    plot.background = element_rect(
      fill = "white",
      colour = NA
    ),
    
    plot.margin = margin(
      t = 20,
      r = 20,
      b = 20,
      l = 20
    ),
    
    plot.title = element_text(
      face = "bold",
      size = 24
    ),
    
    plot.subtitle = element_text(
      size = 20
    ),
    
    legend.position = "right",
    
    legend.title = element_text(
      size = 22,
      face = "bold"
    ),
    
    legend.text = element_text(
      size = 20
    )
  )

#-----------------------------------------------------
# OAK GIF
#-----------------------------------------------------

oak_anim <- ggplot(
  oak_df,
  aes(
    x = x,
    y = y,
    fill = factor(Stage)
  )
) +
  geom_raster() +
  coord_equal(expand = FALSE) +
  phenology_theme +
  scale_fill_manual(
    values = oak_cols,
    labels = oak_labels,
    drop = FALSE,
    na.translate = FALSE,
    name = "Phenology stage"
  ) +
  labs(
    title = "Modelled Oak Male Phenology",
    subtitle = paste(
      "{format(frame_time,'%d %b %Y')}"
    ),
    caption =
      "Ordinal regression model fitted to observed male phenology and cumulative ERA5 GDD"
  ) +
  transition_time(Date)

animate(
  oak_anim,
  fps = 5,
  width = 1800,
  height = 1300,
  renderer = gifski_renderer(
    file.path(
      output_dir,
      "Oak_Phenology_Modelled.gif"
    )
  )
)

#=====================================================
# PROBABILITY OF POLLEN RELEASE MAPS
#=====================================================

# Pine:
# probability of Stage 3 or higher

predict_pine_release_prob <- function(x){
  
  out <- rep(NA_real_, length(x))
  
  keep <- !is.na(x)
  
  if(any(keep)){
    
    probs <- predict(
      pine_ord_model,
      newdata = data.frame(
        CumGDD = x[keep]
      ),
      type = "probs"
    )
    
    if("3" %in% colnames(probs)){
      
      out[keep] <- probs[, "3"]
      
    }
    
    
  }
  
  out
  
}

# Oak:
# probability of Stage 4 or higher

predict_oak_release_prob <- function(x){
  
  out <- rep(NA_real_, length(x))
  
  keep <- !is.na(x)
  
  if(any(keep)){
    
    probs <- predict(
      oak_ord_model,
      newdata = data.frame(
        CumGDD = x[keep]
      ),
      type = "probs"
    )
    
    if("4" %in% colnames(probs)){
      
      out[keep] <- probs[, "4"]
      
    }
    
  }
  
  out
  
}

#-----------------------------------------------------
# Build daily release probability rasters
#-----------------------------------------------------

pine_release_maps <- rast(
  lapply(
    seq_len(nlyr(all_gdd_cum)),
    function(i){
      
      app(
        all_gdd_cum[[i]],
        predict_pine_release_prob
      )
      
    }
  )
)

oak_release_maps <- rast(
  lapply(
    seq_len(nlyr(all_gdd_cum)),
    function(i){
      
      app(
        all_gdd_cum[[i]],
        predict_oak_release_prob
      )
      
    }
  )
)

#-----------------------------------------------------
# REMOVE CELLS WITH NEGLIGIBLE RELEASE PROBABILITY
#-----------------------------------------------------

# Maximum probability reached at each cell
# during the season

pine_max_prob <- app(
  pine_release_maps,
  max,
  na.rm = TRUE
)

oak_max_prob <- app(
  oak_release_maps,
  max,
  na.rm = TRUE
)

# Optional diagnostics

plot(
  pine_max_prob,
  main = "Maximum Pine Release Probability"
)

plot(
  oak_max_prob,
  main = "Maximum Oak Release Probability"
)

# Retain cells that ever exceed 5% probability

pine_release_maps <- ifel(
  pine_max_prob >= 0.05,
  pine_release_maps,
  NA
)

oak_release_maps <- ifel(
  oak_max_prob >= 0.05,
  oak_release_maps,
  NA
)

#-----------------------------------------------------
# CONVERT TO DATAFRAME
#-----------------------------------------------------

pine_release_df <- raster_to_df(
  pine_release_maps,
  "Prob",
  origin_date
)

oak_release_df <- raster_to_df(
  oak_release_maps,
  "Prob",
  origin_date
)

write_csv(
  pine_release_df,
  file.path(
    prediction_dir,
    "pine_release_predictions.csv"
  )
)

write_csv(
  oak_release_df,
  file.path(
    prediction_dir,
    "oak_release_predictions.csv"
  )
)

#-----------------------------------------------------
# RESCALE TO PEAK FLOWERING PROBABILITY
#-----------------------------------------------------

oak_peak_prob <- max(
  oak_release_df$Prob,
  na.rm = TRUE
)

oak_release_df <- oak_release_df %>%
  mutate(
    ProbScaled = Prob / oak_peak_prob
  )

print(
  paste(
    "Maximum oak flowering probability:",
    round(oak_peak_prob, 3)
  )
)

#-----------------------------------------------------
# Pine pollen release GIF
#-----------------------------------------------------

pine_release_anim <- ggplot(
  pine_release_df,
  aes(
    x = x,
    y = y,
    fill = Prob
  )
) +
  geom_raster() +
  coord_equal(expand = FALSE) +
  phenology_theme +
  scale_fill_viridis_c(
    limits = c(0,1),
    option = "magma",
    na.value = "#D9ECF7",
    name = "Probability\nof active\npollen release"
  ) +
  labs(
    title = "Probability of Active Scots Pine Pollen Release",
    subtitle = "{format(frame_time,'%d %b %Y')}",
    caption =
      "Predicted from ordinal phenology model and ERA5 cumulative GDD"
  ) +
  transition_time(Date)

animate(
  pine_release_anim,
  fps = 5,
  width = 1800,
  height = 1300,
  renderer = gifski_renderer(
    file.path(
      output_dir,
      "Pine_Pollen_Release_Probability.gif"
    )
  )
)

#-----------------------------------------------------
# Oak pollen release GIF
#-----------------------------------------------------

oak_release_anim <- ggplot(
  oak_release_df,
  aes(
    x = x,
    y = y,
    fill = ProbScaled
  )
) +
  geom_raster() +
  coord_equal(expand = FALSE) +
  phenology_theme +
  scale_fill_viridis_c(
    limits = c(0, 1),
    option = "magma",
    na.value = NA,
    name = "Relative\nflowering\nintensity"
  ) +
  labs(
    title = "Probability of Active Oak Pollen Release",
    subtitle = "{format(frame_time,'%d %b %Y')}",
    caption =
      "Predicted from ordinal phenology model and ERA5 cumulative GDD"
  ) +
  transition_time(Date)

animate(
  oak_release_anim,
  fps = 5,
  width = 1800,
  height = 1300,
  renderer = gifski_renderer(
    file.path(
      output_dir,
      "Oak_Pollen_Release_Probability.gif"
    )
  )
)

#=====================================================
# MODELLED BUD PHENOLOGY MAPS
#=====================================================

#-----------------------------------------------------
# PREDICT BUD STAGE
#-----------------------------------------------------

predict_bud_stage <- function(x, model){
  
  out <- rep(NA_real_, length(x))
  
  keep <- !is.na(x)
  
  if(any(keep)){
    
    probs <- predict(
      model,
      newdata = data.frame(
        CumGDD = x[keep]
      ),
      type = "probs"
    )
    
    stage_levels <- as.numeric(
      colnames(probs)
    )
    
    out[keep] <- stage_levels[
      apply(
        probs,
        1,
        which.max
      )
    ]
    
  }
  
  out
  
}

#-----------------------------------------------------
# CREATE MAPS
#-----------------------------------------------------

pine_bud_maps <- rast(
  lapply(
    seq_len(nlyr(all_gdd_cum)),
    function(i){
      
      app(
        all_gdd_cum[[i]],
        function(x){
          predict_bud_stage(
            x,
            pine_bud_model
          )
        }
      )
      
    }
  )
)

oak_bud_maps <- rast(
  lapply(
    seq_len(nlyr(all_gdd_cum)),
    function(i){
      
      app(
        all_gdd_cum[[i]],
        function(x){
          predict_bud_stage(
            x,
            oak_bud_model
          )
        }
      )
      
    }
  )
)

#-----------------------------------------------------
# CREATE SEA MASK
#-----------------------------------------------------

pine_bud_max <- app(
  pine_bud_maps,
  max,
  na.rm = TRUE
)

oak_bud_max <- app(
  oak_bud_maps,
  max,
  na.rm = TRUE
)

pine_bud_maps <- ifel(
  pine_bud_max > 1,
  pine_bud_maps,
  NA
)

oak_bud_maps <- ifel(
  oak_bud_max > 1,
  oak_bud_maps,
  NA
)

#-----------------------------------------------------
# DATAFRAME
#-----------------------------------------------------

pine_bud_df <- raster_to_df(
  pine_bud_maps,
  "Stage",
  origin_date
)

oak_bud_df <- raster_to_df(
  oak_bud_maps,
  "Stage",
  origin_date
)

write_csv(
  pine_bud_df,
  file.path(
    prediction_dir,
    "pine_bud_predictions.csv"
  )
)

write_csv(
  oak_bud_df,
  file.path(
    prediction_dir,
    "oak_bud_predictions.csv"
  )
)

#-----------------------------------------------------
# LABELS
#-----------------------------------------------------

bud_cols <- c(
  "1" = "#08306B",  # dormant
  "2" = "#4DAF4A",  # budburst
  "3" = "#FFD92F",  # active expansion
  "4" = "#D73027"   # fully expanded
)

pine_bud_labels <- c(
  "1" = "Dormant buds",
  "2" = "Bud swelling",
  "3" = "Needles emerging",
  "4" = "Needles expanded"
)

oak_bud_labels <- c(
  "1" = "Dormant buds",
  "2" = "Budburst",
  "3" = "Leaves expanding",
  "4" = "Leaves expanded"
)

#-----------------------------------------------------
# PINE BUD GIF
#-----------------------------------------------------

pine_bud_anim <- ggplot(
  pine_bud_df,
  aes(
    x = x,
    y = y,
    fill = factor(Stage)
  )
) +
  geom_raster() +
  coord_equal(expand = FALSE) +
  phenology_theme +
  scale_fill_manual(
    values = bud_cols,
    labels = pine_bud_labels,
    drop = FALSE,
    na.translate = FALSE,
    name = "Bud stage"
  ) +
  labs(
    title = "Modelled Scots Pine Bud Phenology",
    subtitle = "{format(frame_time,'%d %b %Y')}"
  ) +
  transition_time(Date)

animate(
  pine_bud_anim,
  fps = 5,
  width = 1800,
  height = 1300,
  renderer = gifski_renderer(
    file.path(
      output_dir,
      "Pine_Bud_Phenology_Modelled.gif"
    )
  )
)

#-----------------------------------------------------
# OAK BUD GIF
#-----------------------------------------------------

oak_bud_anim <- ggplot(
  oak_bud_df,
  aes(
    x = x,
    y = y,
    fill = factor(Stage)
  )
) +
  geom_raster() +
  coord_equal(expand = FALSE) +
  phenology_theme +
  scale_fill_manual(
    values = bud_cols,
    labels = oak_bud_labels,
    drop = FALSE,
    na.translate = FALSE,
    name = "Bud stage"
  ) +
  labs(
    title = "Modelled Oak Bud Phenology",
    subtitle = "{format(frame_time,'%d %b %Y')}"
  ) +
  transition_time(Date)

animate(
  oak_bud_anim,
  fps = 5,
  width = 1800,
  height = 1300,
  renderer = gifski_renderer(
    file.path(
      output_dir,
      "Oak_Bud_Phenology_Modelled.gif"
    )
  )
)

#=====================================================
# MODELLED FEMALE PHENOLOGY MAPS
#=====================================================


pine_female_maps <- rast(
  lapply(
    seq_len(nlyr(all_gdd_cum)),
    function(i){
      
      app(
        all_gdd_cum[[i]],
        function(x){
          predict_stage(
            x,
            pine_female_model
          )
        }
      )
      
    }
  )
)


pine_female_max <- app(
  pine_female_maps,
  max,
  na.rm = TRUE
)

pine_female_maps <- ifel(
  pine_female_max > 1,
  pine_female_maps,
  NA
)


pine_female_df <- raster_to_df(
  pine_female_maps,
  "Stage",
  origin_date
)

write_csv(
  pine_female_df,
  file.path(
    prediction_dir,
    "pine_female_predictions.csv"
  )
)



female_cols <- c(
  "1" = "#08306B",
  "2" = "#4DAF4A",
  "3" = "#FFD92F",
  "4" = "#D73027"
)

female_labels <- c(
  "1" = "Dormant",
  "2" = "Developing",
  "3" = "Receptive",
  "4" = "Post-receptive"
)
#-----------------------------------------------------
# PINE FEMALE GIF
#-----------------------------------------------------

pine_female_anim <- ggplot(
  pine_female_df,
  aes(
    x = x,
    y = y,
    fill = factor(Stage)
  )
) +
  geom_raster() +
  coord_equal(expand = FALSE) +
  phenology_theme +
  scale_fill_manual(
    values = female_cols,
    drop = FALSE,
    na.translate = FALSE,
    name = "Female stage"
  ) +
  labs(
    title = "Modelled Scots Pine Female Phenology",
    subtitle = "{format(frame_time,'%d %b %Y')}"
  ) +
  transition_time(Date)

animate(
  pine_female_anim,
  fps = 5,
  width = 1800,
  height = 1300,
  renderer = gifski_renderer(
    file.path(
      output_dir,
      "Pine_Female_Phenology_Modelled.gif"
    )
  )
)


#=====================================================
# COMBINED SCOTS PINE PHENOLOGY GIF
#=====================================================

pine_frame_dir <- file.path(
  output_dir,
  "pine_combined_frames"
)

dir.create(
  pine_frame_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dates <- sort(
  unique(pine_df$Date)
)

for(i in seq_along(dates)) {
  
  this_date <- dates[i]
  
  #----------------------------------
  # Bud
  #----------------------------------
  
  p1 <- pine_bud_df %>%
    filter(Date == this_date) %>%
    mutate(
      Stage = factor(
        Stage,
        levels = c(1,2,3,4)
      )
    ) %>%
    ggplot(
      aes(
        x = x,
        y = y,
        fill = Stage
      )
    ) +
    geom_raster() +
    coord_equal(expand = FALSE) +
    scale_fill_manual(
      values = bud_cols,
      labels = c(
        "Dormant buds",
        "Bud swelling",
        "Needles emerging",
        "Needles expanded"
      ),
      breaks = c("1","2","3","4"),
      limits = c("1","2","3","4"),
      drop = FALSE,
      name = "Bud stage"
    ) +
    labs(
      title = "Bud phenology"
    ) +
    phenology_theme +
    theme(
      plot.title = element_text(
        size = 18,
        face = "bold"
      ),
      legend.title = element_text(
        size = 14,
        face = "bold"
      ),
      legend.text = element_text(
        size = 12
      )
    )
  
  #----------------------------------
  # Male
  #----------------------------------
  
  p2 <- pine_df %>%
    filter(Date == this_date) %>%
    mutate(
      Stage = factor(
        Stage,
        levels = c(1,2,3,4)
      )
    ) %>%
    ggplot(
      aes(
        x = x,
        y = y,
        fill = Stage
      )
    ) +
    geom_raster() +
    coord_equal(expand = FALSE) +
    scale_fill_manual(
      values = pine_cols,
      labels = pine_labels,
      breaks = c("1","2","3","4"),
      limits = c("1","2","3","4"),
      drop = FALSE,
      name = "Male stage"
    ) +
    labs(
      title = "Male phenology"
    ) +
    phenology_theme +
    theme(
      plot.title = element_text(
        size = 18,
        face = "bold"
      ),
      legend.title = element_text(
        size = 14,
        face = "bold"
      ),
      legend.text = element_text(
        size = 12
      )
    )
  
  #----------------------------------
  # Female
  #----------------------------------
  
  p3 <- pine_female_df %>%
    filter(Date == this_date) %>%
    mutate(
      Stage = factor(
        Stage,
        levels = c(1,2,3,4)
      )
    ) %>%
    ggplot(
      aes(
        x = x,
        y = y,
        fill = Stage
      )
    ) +
    geom_raster() +
    coord_equal(expand = FALSE) +
    scale_fill_manual(
      values = female_cols,
      labels = female_labels,
      breaks = c("1","2","3","4"),
      limits = c("1","2","3","4"),
      drop = FALSE,
      name = "Female stage"
    ) +
    labs(
      title = "Female phenology"
    ) +
    phenology_theme +
    theme(
      plot.title = element_text(
        size = 18,
        face = "bold"
      ),
      legend.title = element_text(
        size = 14,
        face = "bold"
      ),
      legend.text = element_text(
        size = 12
      )
    )
  
  #----------------------------------
  # Combine
  #----------------------------------
  
  combined <-
    
    p1 +
    p2 +
    p3 +
    
    plot_layout(
      ncol = 3
    ) +
    
    plot_annotation(
      title = "Modelled Scots Pine Phenology",
      subtitle = format(
        this_date,
        "%d %b %Y"
      ),
      theme = theme(
        plot.title = element_text(
          size = 20,
          face = "bold"
        ),
        plot.subtitle = element_text(
          size = 14
        )
      )
    )
  
  ggsave(
    file.path(
      pine_frame_dir,
      sprintf(
        "frame_%03d.png",
        i
      )
    ),
    combined,
    width = 18,
    height = 7,
    dpi = 200
  )
  
}

frames <- list.files(
  pine_frame_dir,
  full.names = TRUE,
  pattern = "\\.png$"
)

gifski(
  png_files = frames,
  gif_file = file.path(
    output_dir,
    "Pine_Combined_Phenology.gif"
  ),
  width = 3200,
  height = 1200,
  delay = 0.2
)

#=====================================================
# COMBINED OAK PHENOLOGY GIF
#=====================================================

oak_frame_dir <- file.path(
  output_dir,
  "oak_combined_frames"
)

dir.create(
  oak_frame_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dates <- sort(
  unique(oak_df$Date)
)

for(i in seq_along(dates)) {
  
  this_date <- dates[i]
  
  #----------------------------------
  # Bud
  #----------------------------------
  
  p1 <- oak_bud_df %>%
    filter(Date == this_date) %>%
    mutate(
      Stage = factor(
        Stage,
        levels = c(1,2,3,4)
      )
    ) %>%
    ggplot(
      aes(
        x = x,
        y = y,
        fill = Stage
      )
    ) +
    geom_raster() +
    coord_equal(expand = FALSE) +
    scale_fill_manual(
      values = bud_cols,
      labels = c(
        "Dormant buds",
        "Budburst",
        "Leaves expanding",
        "Leaves expanded"
      ),
      breaks = c("1","2","3","4"),
      limits = c("1","2","3","4"),
      drop = FALSE,
      name = "Bud stage"
    ) +
    labs(
      title = "Bud phenology"
    ) +
    phenology_theme +
    theme(
      plot.title = element_text(
        size = 18,
        face = "bold"
      ),
      legend.title = element_text(
        size = 14,
        face = "bold"
      ),
      legend.text = element_text(
        size = 12
      )
    )
  
  #----------------------------------
  # Male
  #----------------------------------
  
  p2 <- oak_df %>%
    filter(Date == this_date) %>%
    mutate(
      Stage = factor(
        Stage,
        levels = c(1,2,3,4,5)
      )
    ) %>%
    ggplot(
      aes(
        x = x,
        y = y,
        fill = Stage
      )
    ) +
    geom_raster() +
    coord_equal(expand = FALSE) +
    scale_fill_manual(
      values = oak_cols,
      labels = oak_labels,
      breaks = c("1","2","3","4","5"),
      limits = c("1","2","3","4","5"),
      drop = FALSE,
      name = "Male stage"
    ) +
    labs(
      title = "Male phenology"
    ) +
    phenology_theme +
    theme(
      plot.title = element_text(
        size = 18,
        face = "bold"
      ),
      legend.title = element_text(
        size = 14,
        face = "bold"
      ),
      legend.text = element_text(
        size = 12
      )
    )
  
  #----------------------------------
  # Combine
  #----------------------------------
  
  combined <-
    
    p1 +
    p2 +
    
    plot_layout(
      ncol = 2
    ) +
    
    plot_annotation(
      title = "Modelled Oak Phenology",
      subtitle = format(
        this_date,
        "%d %b %Y"
      ),
      theme = theme(
        plot.title = element_text(
          size = 20,
          face = "bold"
        ),
        plot.subtitle = element_text(
          size = 14
        )
      )
    )
  
  ggsave(
    file.path(
      oak_frame_dir,
      sprintf(
        "frame_%03d.png",
        i
      )
    ),
    combined,
    width = 14,
    height = 7,
    dpi = 200
  )
  
}

frames <- list.files(
  oak_frame_dir,
  full.names = TRUE,
  pattern = "\\.png$"
)

gifski(
  png_files = frames,
  gif_file = file.path(
    output_dir,
    "Oak_Combined_Phenology.gif"
  ),
  width = 2600,
  height = 1200,
  delay = 0.2
)