#=====================================================
# NCUK POLLEN MODELLING
# 05_Heatsum_Analysis.R
#
# Purpose:
# Test whether cumulative GDD (heatsum)
# predicts pine and oak phenology.
#
# Outputs:
#   Pine_Heatsum_Summary.csv
#   Oak_Heatsum_Summary.csv
#   Pine_GDD_Distribution.png
#   Oak_GDD_Distribution.png
#=====================================================

library(tidyverse)
library(lubridate)
library(terra)
library(readxl)
library(stars)

#=====================================================
# PROJECT PATHS
#=====================================================

project_dir <- "P:/09092_NCUK_Pollen_modelling"

raw_dir <- file.path(
  project_dir,
  "Data",
  "Raw"
)

processed_dir <- file.path(
  project_dir,
  "Data",
  "Processed"
)

date_stamp <- "05_06_2026"

survey_dir <- file.path(
  raw_dir,
  "Survey123 data",
  "Transect Pollen Phenology Form",
  date_stamp
)

era5_dir <- file.path(
  raw_dir,
  "ERA5",
  "era5_monthly"
)

phenology_dir <- file.path(
  project_dir,
  "Data",
  "Processed",
  "Phenology"
)

#=====================================================
# LOAD PHENOLOGY DATA
#=====================================================

pine <- read_excel(
  file.path(
    phenology_dir,
    "Pine",
    "HI_pine_corrected.xlsx"
  )
)

oak <- read_excel(
  file.path(
    phenology_dir,
    "Oak",
    "HI_oak_corrections.xlsx"
  )
)

pine$Date <- as.Date(
  pine$Date,
  format = "%d/%m/%Y"
)

oak$Date <- as.Date(
  oak$Date,
  format = "%d/%m/%Y"
)



#=====================================================
# TRANSECT COORDINATES
#=====================================================

survey0 <- read_csv(
  file.path(
    survey_dir,
    "survey_0.csv"
  ),
  show_col_types = FALSE
)

coords <- survey0 %>%
  dplyr::select(
    GlobalID,
    Source = `Location name`,
    Longitude = x,
    Latitude = y
  ) %>%
  distinct()

#=====================================================
# LOAD TRANSECT DATA
#=====================================================

pine_transect <- read_csv(
  file.path(
    survey_dir,
    "scots_pine_pinus_sylvestris_1.csv"
  ),
  show_col_types = FALSE
)

pine_transect <- pine_transect %>%
  left_join(
    coords,
    by = c(
      "ParentGlobalID" = "GlobalID"
    )
  )

oak_transect <- read_csv(
  file.path(
    survey_dir,
    "oak_species_quercus_sp_2.csv"
  ),
  show_col_types = FALSE
)

oak_transect <- oak_transect %>%
  filter(
    !str_detect(
      coalesce(Other...15, ""),
      regex(
        "betula",
        ignore_case = TRUE
      )
    )
  ) %>%
  left_join(
    coords,
    by = c(
      "ParentGlobalID" = "GlobalID"
    )
  )

#=====================================================
# COMBINE HIGH-INTENSITY AND TRANSECT DATA
#=====================================================


#----------------------------------
# PINE
#----------------------------------


pine_combined <- bind_rows(
  
  pine %>%
    transmute(
      Dataset = "High intensity",
      Source,
      Date,
      Longitude,
      Latitude,
      TreeID = TreeID_clean,
      BudStage = as.numeric(BudStage),
      MaleStage = as.numeric(MaleStage),
      FemaleStage = as.numeric(FemaleStage)
    ),
  
  pine_transect %>%
    mutate(
      DateTime = parse_date_time(
        CreationDate,
        orders = c(
          "mdY IMS p",
          "mdY HM",
          "dmY HM"
        )
      ),
      Date = as.Date(DateTime)
    ) %>%
    transmute(
      Dataset = "Transect",
      Source,
      Date,
      Longitude,
      Latitude,
      TreeID = GlobalID,
      BudStage = as.numeric(
        str_extract(
          `Budburst stage`,
          "^[0-9]"
        )
      ),
      MaleStage = as.numeric(
        str_extract(
          `Male cone stage`,
          "^[0-9]"
        )
      )
    )
  
)


pine_combined <- pine_combined %>%
  filter(
    !is.na(Longitude),
    !is.na(Latitude)
  )
#----------------------------------
# OAK
#----------------------------------


oak_combined <- bind_rows(
  
  oak %>%
    transmute(
      Dataset = "High intensity",
      Source,
      Date,
      Longitude,
      Latitude,
      TreeID = TreeID_clean,
      BudStage = as.numeric(BudStage),
      MaleStage = as.numeric(MaleStage),
      FemaleStage = as.numeric(FemaleStage)
    ),
  
  oak_transect %>%
    mutate(
      DateTime = parse_date_time(
        CreationDate,
        orders = c(
          "mdY IMS p",
          "mdY HM",
          "dmY HM"
        )
      ),
      Date = as.Date(DateTime)
    ) %>%
    transmute(
      Dataset = "Transect",
      Source,
      Date,
      Longitude,
      Latitude,
      TreeID = GlobalID,
      BudStage = as.numeric(
        str_extract(
          `Budburst stage`,
          "^[0-9]"
        )
      ),
      MaleStage = as.numeric(
        str_extract(
          `Male flower stage`,
          "^[0-9]"
        )
      )
    )
  
)


#----------------------------------
# CHECKS
#----------------------------------


pine_combined %>%
  summarise(
    records = n(),
    coords = sum(!is.na(Longitude))
  )


oak_combined %>%
  summarise(
    records = n(),
    coords = sum(!is.na(Longitude))
  )


oak_combined <- oak_combined %>%
  filter(
    !is.na(Longitude),
    !is.na(Latitude)
  )
#=====================================================
# LOAD ERA5 GDD
#=====================================================

gdd_files <- list(
  
  Jan = sds(
    file.path(
      era5_dir,
      "gdd_uk_2026_Jan_2026.nc"
    )
  )[[1]],
  
  Feb = sds(
    file.path(
      era5_dir,
      "gdd_uk_2026_Feb_2026.nc"
    )
  )[[1]],
  
  Mar = sds(
    file.path(
      era5_dir,
      "gdd_uk_2026_Mar_2026.nc"
    )
  )[[1]],
  
  Apr = sds(
    file.path(
      era5_dir,
      "gdd_uk_2026_Apr_2026.nc"
    )
  )[[1]],
  
  May = sds(
    file.path(
      era5_dir,
      "gdd_uk_2026_May_2026.nc"
    )
  )[[1]],
  
  Jun = sds(
    file.path(
      era5_dir,
      "gdd_uk_2026_June_2026.nc"
    )
  )[[1]]
  
)

all_gdd <- c(
  gdd_files$Jan,
  gdd_files$Feb,
  gdd_files$Mar,
  gdd_files$Apr,
  gdd_files$May,
  gdd_files$Jun
)

all_gdd_cum <- cumsum(all_gdd)
#=====================================================
# FLAG OBSERVATIONS OUTSIDE ERA5 EXTENT
#=====================================================


gdd_ext <- ext(all_gdd)


pine_combined <- pine_combined %>%
  mutate(
    WithinERA5 =
      Longitude >= xmin(gdd_ext) &
      Longitude <= xmax(gdd_ext) &
      Latitude  >= ymin(gdd_ext) &
      Latitude  <= ymax(gdd_ext)
  )


oak_combined <- oak_combined %>%
  mutate(
    WithinERA5 =
      Longitude >= xmin(gdd_ext) &
      Longitude <= xmax(gdd_ext) &
      Latitude  >= ymin(gdd_ext) &
      Latitude  <= ymax(gdd_ext)
  )


#=====================================================
# FUNCTION TO EXTRACT CUMGDD
#=====================================================


add_cumgdd <- function(dat,
                       lon_col = "Longitude",
                       lat_col = "Latitude") {
  
  dat$CumGDD <- NA_real_
  
  origin <- as.Date("2026-01-01")
  
  for(i in seq_len(nrow(dat))) {
    
    if(is.na(dat[[lon_col]][i]) ||
       is.na(dat[[lat_col]][i])) {
      next
    }
    
    day_index <-
      as.numeric(
        dat$Date[i] - origin
      ) + 1
    
    ext <- terra::extract(
      all_gdd_cum[[day_index]],
      matrix(
        c(
          dat[[lon_col]][i],
          dat[[lat_col]][i]
        ),
        ncol = 2
      )
    )
    
    dat$CumGDD[i] <- ext[1,1]
  }
  
  dat
}


#----------------------------------
# Add cumulative GDD
#----------------------------------


pine_combined <- add_cumgdd(pine_combined)


oak_combined <- add_cumgdd(oak_combined)


#----------------------------------
# Define release stages
#----------------------------------
# Pine: MaleStage 3 = pollen shedding
# Oak:  MaleStage 4 = flowering


pine_release_stage <- 3
oak_release_stage  <- 4


#----------------------------------
# Release-stage GDD summaries
#----------------------------------


pine_release_summary <- pine_combined %>%
  filter(MaleStage == pine_release_stage) %>%
  summarise(
    MeanGDD = mean(CumGDD, na.rm = TRUE),
    MedianGDD = median(CumGDD, na.rm = TRUE),
    SDGDD = sd(CumGDD, na.rm = TRUE),
    P05 = quantile(CumGDD, 0.05, na.rm = TRUE),
    P50 = quantile(CumGDD, 0.50, na.rm = TRUE),
    P95 = quantile(CumGDD, 0.95, na.rm = TRUE),
    N = n()
  )


oak_release_summary <- oak_combined %>%
  filter(MaleStage == oak_release_stage) %>%
  summarise(
    MeanGDD = mean(CumGDD, na.rm = TRUE),
    MedianGDD = median(CumGDD, na.rm = TRUE),
    SDGDD = sd(CumGDD, na.rm = TRUE),
    P05 = quantile(CumGDD, 0.05, na.rm = TRUE),
    P50 = quantile(CumGDD, 0.50, na.rm = TRUE),
    P95 = quantile(CumGDD, 0.95, na.rm = TRUE),
    N = n()
  )


pine_release_summary
oak_release_summary


#----------------------------------
# GDD by phenology stage
#----------------------------------


pine_stage_summary <- pine_combined %>%
  filter(!is.na(MaleStage)) %>%
  group_by(MaleStage) %>%
  summarise(
    MeanGDD = mean(CumGDD, na.rm = TRUE),
    MedianGDD = median(CumGDD, na.rm = TRUE),
    SDGDD = sd(CumGDD, na.rm = TRUE),
    N = n(),
    .groups = "drop"
  )


oak_stage_summary <- oak_combined %>%
  filter(!is.na(MaleStage)) %>%
  group_by(MaleStage) %>%
  summarise(
    MeanGDD = mean(CumGDD, na.rm = TRUE),
    MedianGDD = median(CumGDD, na.rm = TRUE),
    SDGDD = sd(CumGDD, na.rm = TRUE),
    N = n(),
    .groups = "drop"
  )


pine_stage_summary
oak_stage_summary


#----------------------------------
# Logistic heatsum threshold models
#----------------------------------


pine_model <- glm(
  I(MaleStage >= pine_release_stage) ~ CumGDD,
  family = binomial,
  data = pine_combined
)


oak_model <- glm(
  I(MaleStage >= oak_release_stage) ~ CumGDD,
  family = binomial,
  data = oak_combined
)


summary(pine_model)
summary(oak_model)


#----------------------------------
# Estimated GDD thresholds
#----------------------------------


get_thresholds <- function(model){
  
  b0 <- coef(model)[1]
  b1 <- coef(model)[2]
  
  tibble(
    Probability = c(0.1, 0.5, 0.9),
    GDD = c(
      (qlogis(0.1) - b0) / b1,
      (qlogis(0.5) - b0) / b1,
      (qlogis(0.9) - b0) / b1
    )
  )
  
}


pine_thresholds <- get_thresholds(pine_model)


oak_thresholds <- get_thresholds(oak_model)


pine_thresholds
oak_thresholds


#----------------------------------
# GDD distribution plots
#----------------------------------


pine_gdd_plot <- ggplot(
  pine_combined %>%
    filter(!is.na(MaleStage)),
  aes(
    factor(MaleStage),
    CumGDD
  )
) +
  geom_boxplot() +
  theme_classic() +
  labs(
    title = "Scots pine phenology and cumulative GDD",
    x = "Male stage",
    y = "Cumulative GDD"
  )


oak_gdd_plot <- ggplot(
  oak_combined %>%
    filter(!is.na(MaleStage)),
  aes(
    factor(MaleStage),
    CumGDD
  )
) +
  geom_boxplot() +
  theme_classic() +
  labs(
    title = "Oak phenology and cumulative GDD",
    x = "Male stage",
    y = "Cumulative GDD"
  )


pine_gdd_plot
oak_gdd_plot


#----------------------------------
# Logistic threshold plots
#----------------------------------


pine_threshold_plot <- ggplot(
  pine_combined,
  aes(
    CumGDD,
    as.numeric(MaleStage >= pine_release_stage)
  )
) +
  geom_jitter(
    height = 0.05,
    alpha = 0.2
  ) +
  stat_smooth(
    method = "glm",
    method.args = list(
      family = binomial
    )
  ) +
  theme_classic() +
  labs(
    title = "Scots pine pollen shedding threshold",
    x = "Cumulative GDD",
    y = "Probability of Stage 3+"
  )


oak_threshold_plot <- ggplot(
  oak_combined,
  aes(
    CumGDD,
    as.numeric(MaleStage >= oak_release_stage)
  )
) +
  geom_jitter(
    height = 0.05,
    alpha = 0.2
  ) +
  stat_smooth(
    method = "glm",
    method.args = list(
      family = binomial
    )
  ) +
  theme_classic() +
  labs(
    title = "Oak pollen shedding threshold",
    x = "Cumulative GDD",
    y = "Probability of Stage 4+"
  )


pine_threshold_plot
oak_threshold_plot

ggsave(
  file.path(
    output_dir,
    "Pine_GDD_Threshold.png"
  ),
  pine_threshold_plot,
  width = 7,
  height = 5,
  dpi = 300
)

ggsave(
  file.path(
    output_dir,
    "Oak_GDD_Threshold.png"
  ),
  oak_threshold_plot,
  width = 7,
  height = 5,
  dpi = 300
)


#=====================================================
# MODELLED UK PHENOLOGY MAPS
#=====================================================

library(MASS)
library(terra)
library(ggplot2)
library(gganimate)
library(gifski)
library(rnaturalearth)
library(sf)

#-----------------------------------------------------
# OUTPUT DIRECTORY
#-----------------------------------------------------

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

#-----------------------------------------------------
# MODEL DATA
#-----------------------------------------------------

pine_model_data <- pine_combined %>%
  filter(
    !is.na(MaleStage),
    !is.na(CumGDD),
    is.finite(CumGDD)
  ) %>%
  mutate(
    MaleStage = ordered(MaleStage)
  )

oak_model_data <- oak_combined %>%
  filter(
    !is.na(MaleStage),
    !is.na(CumGDD),
    is.finite(CumGDD)
  ) %>%
  mutate(
    MaleStage = ordered(MaleStage)
  )

#-----------------------------------------------------
# ORDINAL PHENOLOGY MODELS
#-----------------------------------------------------

pine_ord_model <- polr(
  MaleStage ~ CumGDD,
  data = pine_model_data,
  Hess = TRUE
)

oak_ord_model <- polr(
  MaleStage ~ CumGDD,
  data = oak_model_data,
  Hess = TRUE
)

print(summary(pine_ord_model))
print(summary(oak_ord_model))

#-----------------------------------------------------
# MODEL PERFORMANCE
#-----------------------------------------------------

pine_pred <- predict(
  pine_ord_model,
  type = "class"
)

oak_pred <- predict(
  oak_ord_model,
  type = "class"
)

write.csv(
  table(
    Observed = pine_model_data$MaleStage,
    Predicted = pine_pred
  ),
  file.path(
    output_dir,
    "Pine_Confusion_Matrix.csv"
  )
)

write.csv(
  table(
    Observed = oak_model_data$MaleStage,
    Predicted = oak_pred
  ),
  file.path(
    output_dir,
    "Oak_Confusion_Matrix.csv"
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

pine_df <- bind_rows(
  
  lapply(
    seq_len(nlyr(pine_stage_maps)),
    function(i){
      
      tmp <- as.data.frame(
        pine_stage_maps[[i]],
        xy = TRUE,
        na.rm = TRUE
      )
      
      names(tmp)[3] <- "Stage"
      
      tmp$Date <- origin_date + (i - 1)
      
      tmp
      
    }
  )
  
)

oak_df <- bind_rows(
  
  lapply(
    seq_len(nlyr(oak_stage_maps)),
    function(i){
      
      tmp <- as.data.frame(
        oak_stage_maps[[i]],
        xy = TRUE,
        na.rm = TRUE
      )
      
      names(tmp)[3] <- "Stage"
      
      tmp$Date <- origin_date + (i - 1)
      
      tmp
      
    }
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

pine_release_df <- bind_rows(
  
  lapply(
    seq_len(
      nlyr(pine_release_maps)
    ),
    function(i){
      
      tmp <- as.data.frame(
        pine_release_maps[[i]],
        xy = TRUE,
        na.rm = TRUE
      )
      
      names(tmp)[3] <- "Prob"
      
      tmp$Date <- origin_date + (i - 1)
      
      tmp
      
    }
  )
  
)

#-----------------------------------------------------
# OAK RELEASE DATAFRAME
#-----------------------------------------------------

oak_release_df <- bind_rows(
  
  lapply(
    seq_len(
      nlyr(oak_release_maps)
    ),
    function(i){
      
      tmp <- as.data.frame(
        oak_release_maps[[i]],
        xy = TRUE,
        na.rm = TRUE
      )
      
      names(tmp)[3] <- "Prob"
      
      tmp$Date <- origin_date + (i - 1)
      
      tmp
      
    }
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
# FIT BUDBURST MODELS
#-----------------------------------------------------

pine_bud_model <- polr(
  ordered(BudStage) ~ CumGDD,
  data = pine_combined %>%
    filter(
      !is.na(BudStage),
      !is.na(CumGDD)
    ),
  Hess = TRUE
)

oak_bud_model <- polr(
  ordered(BudStage) ~ CumGDD,
  data = oak_combined %>%
    filter(
      !is.na(BudStage),
      !is.na(CumGDD)
    ),
  Hess = TRUE
)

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

pine_accuracy <- mean(
  pine_pred == pine_model_data$MaleStage
)

oak_accuracy <- mean(
  oak_pred == oak_model_data$MaleStage
)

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

pine_bud_df <- bind_rows(
  
  lapply(
    seq_len(nlyr(pine_bud_maps)),
    function(i){
      
      tmp <- as.data.frame(
        pine_bud_maps[[i]],
        xy = TRUE,
        na.rm = TRUE
      )
      
      names(tmp)[3] <- "Stage"
      
      tmp$Date <- origin_date + (i - 1)
      
      tmp
      
    }
  )
  
)

oak_bud_df <- bind_rows(
  
  lapply(
    seq_len(nlyr(oak_bud_maps)),
    function(i){
      
      tmp <- as.data.frame(
        oak_bud_maps[[i]],
        xy = TRUE,
        na.rm = TRUE
      )
      
      names(tmp)[3] <- "Stage"
      
      tmp$Date <- origin_date + (i - 1)
      
      tmp
      
    }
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

pine_female_model <- polr(
  ordered(FemaleStage) ~ CumGDD,
  data = pine_combined %>%
    filter(
      !is.na(FemaleStage),
      !is.na(CumGDD)
    ),
  Hess = TRUE
)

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


pine_female_df <- bind_rows(
  
  lapply(
    seq_len(nlyr(pine_female_maps)),
    function(i){
      
      tmp <- as.data.frame(
        pine_female_maps[[i]],
        xy = TRUE,
        na.rm = TRUE
      )
      
      names(tmp)[3] <- "Stage"
      
      tmp$Date <- origin_date + (i - 1)
      
      tmp
      
    }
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