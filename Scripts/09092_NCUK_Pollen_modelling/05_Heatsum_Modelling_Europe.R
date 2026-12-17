#=====================================================
# NCUK POLLEN MODELLING
# 05_Heatsum_Modelling.R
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
  "era5_monthly_europe"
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
      "gdd_europe_2026_Jan.nc"
    )
  )[[1]],
  
  Feb = sds(
    file.path(
      era5_dir,
      "gdd_europe_2026_Feb.nc"
    )
  )[[1]],
  
  Mar = sds(
    file.path(
      era5_dir,
      "gdd_europe_2026_Mar.nc"
    )
  )[[1]],
  
  Apr = sds(
    file.path(
      era5_dir,
      "gdd_europe_2026_Apr.nc"
    )
  )[[1]],
  
  May = sds(
    file.path(
      era5_dir,
      "gdd_europe_2026_May.nc"
    )
  )[[1]],
  
  Jun = sds(
    file.path(
      era5_dir,
      "gdd_europe_2026_June.nc"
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

climate_dir <- file.path(
  processed_dir,
  "Climate"
)

dir.create(
  climate_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

writeRaster(
  all_gdd_cum,
  file.path(
    climate_dir,
    "ERA5_Cumulative_GDD_2026.tif"
  ),
  overwrite = TRUE
)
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

oak_combined$Date <- as.Date(oak_combined$Date)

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

pine_bud_data <- pine_combined %>%
  filter(
    !is.na(BudStage),
    !is.na(CumGDD),
    is.finite(CumGDD)
  ) %>%
  mutate(
    BudStage = ordered(BudStage)
  )

oak_bud_data <- oak_combined %>%
  filter(
    !is.na(BudStage),
    !is.na(CumGDD),
    is.finite(CumGDD)
  ) %>%
  mutate(
    BudStage = ordered(BudStage)
  )

pine_female_data <- pine_combined %>%
  filter(
    !is.na(FemaleStage),
    !is.na(CumGDD),
    is.finite(CumGDD)
  ) %>%
  mutate(
    FemaleStage = ordered(FemaleStage)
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

pine_bud_model <- polr(
  BudStage ~ CumGDD,
  data = pine_bud_data,
  Hess = TRUE
)

oak_bud_model <- polr(
  BudStage ~ CumGDD,
  data = oak_bud_data,
  Hess = TRUE
)

pine_female_model <- polr(
  FemaleStage ~ CumGDD,
  data = pine_female_data,
  Hess = TRUE
)

print(summary(pine_ord_model))
print(summary(oak_ord_model))
print(summary(pine_bud_model))
print(summary(oak_bud_model))
print(summary(pine_female_model))

#-----------------------------------------------------
# MODEL PERFORMANCE
#-----------------------------------------------------

model_dir <- file.path(
  processed_dir,
  "Models"
)

dir.create(
  model_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

#----------------------------------
# Confusion matrices
#----------------------------------

pine_pred <- predict(
  pine_ord_model,
  type = "class"
)

oak_pred <- predict(
  oak_ord_model,
  type = "class"
)

pine_bud_pred <- predict(
  pine_bud_model,
  type = "class"
)

oak_bud_pred <- predict(
  oak_bud_model,
  type = "class"
)

pine_female_pred <- predict(
  pine_female_model,
  type = "class"
)

write.csv(
  table(
    Observed = pine_model_data$MaleStage,
    Predicted = pine_pred
  ),
  file.path(
    output_dir,
    "Europe_Pine_Confusion_Matrix.csv"
  ),
  row.names = TRUE
)

write.csv(
  table(
    Observed = oak_model_data$MaleStage,
    Predicted = oak_pred
  ),
  file.path(
    output_dir,
    "Europe_Oak_Confusion_Matrix.csv"
  ),
  row.names = TRUE
)

write.csv(
  table(
    Observed = pine_bud_data$BudStage,
    Predicted = pine_bud_pred
  ),
  file.path(
    output_dir,
    "Europe_Pine_Bud_Confusion_Matrix.csv"
  ),
  row.names = TRUE
)

write.csv(
  table(
    Observed = oak_bud_data$BudStage,
    Predicted = oak_bud_pred
  ),
  file.path(
    output_dir,
    "Europe_Oak_Bud_Confusion_Matrix.csv"
  ),
  row.names = TRUE
)

write.csv(
  table(
    Observed = pine_female_data$FemaleStage,
    Predicted = pine_female_pred
  ),
  file.path(
    output_dir,
    "Europe_Pine_Female_Confusion_Matrix.csv"
  ),
  row.names = TRUE
)

#----------------------------------
# Save fitted models
#----------------------------------

saveRDS(
  pine_ord_model,
  file.path(
    model_dir,
    "Europe_pine_male_ordinal_model.rds"
  )
)

saveRDS(
  oak_ord_model,
  file.path(
    model_dir,
    "Europe_oak_male_ordinal_model.rds"
  )
)

saveRDS(
  pine_bud_model,
  file.path(
    model_dir,
    "Europe_pine_bud_ordinal_model.rds"
  )
)

saveRDS(
  oak_bud_model,
  file.path(
    model_dir,
    "Europe_oak_bud_ordinal_model.rds"
  )
)

saveRDS(
  pine_female_model,
  file.path(
    model_dir,
    "Europe_pine_female_ordinal_model.rds"
  )
)
#----------------------------------
# Save processed datasets
#----------------------------------

write_csv(
  pine_combined,
  file.path(
    processed_dir,
    "Phenology",
    "pine_combined_gdd.csv"
  )
)

write_csv(
  oak_combined,
  file.path(
    processed_dir,
    "Phenology",
    "oak_combined_gdd.csv"
  )
)

#----------------------------------
# Save model summaries
#----------------------------------

write_csv(
  pine_stage_summary,
  file.path(
    output_dir,
    "Europe_Pine_Stage_GDD_Summary.csv"
  )
)

write_csv(
  oak_stage_summary,
  file.path(
    output_dir,
    "Europe_Oak_Stage_GDD_Summary.csv"
  )
)

write_csv(
  pine_thresholds,
  file.path(
    output_dir,
    "Europe_Pine_GDD_Thresholds.csv"
  )
)

write_csv(
  oak_thresholds,
  file.path(
    output_dir,
    "Europe_Oak_GDD_Thresholds.csv"
  )
)

message("Model fitting and outputs completed.")

ggsave(
  file.path(output_dir, "Europe_Pine_GDD_Distribution.png"),
  pine_gdd_plot,
  width = 8,
  height = 6,
  dpi = 300
)

ggsave(
  file.path(output_dir, "Europe_Oak_GDD_Distribution.png"),
  oak_gdd_plot,
  width = 8,
  height = 6,
  dpi = 300
)

ggsave(
  file.path(output_dir, "Europe_Pine_GDD_Threshold.png"),
  pine_threshold_plot,
  width = 8,
  height = 6,
  dpi = 300
)

ggsave(
  file.path(output_dir, "Europe_Oak_GDD_Threshold.png"),
  oak_threshold_plot,
  width = 8,
  height = 6,
  dpi = 300
)