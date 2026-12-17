#=====================================================
# 08_Pollen_Validation.R
#=====================================================

library(terra)
library(tidyverse)
library(MASS)
library(readxl)

#=====================================================
# PATHS
#=====================================================

project_dir <- "P:/09092_NCUK_Pollen_modelling"

era5_dir <- file.path(
  project_dir,
  "Data",
  "Raw",
  "ERA5",
  "era5_pollen_validation"
)

model_dir <- file.path(
  project_dir,
  "Data",
  "Processed",
  "Models"
)

output_dir <- file.path(
  project_dir,
  "Outputs",
  "Validation"
)

phenology_plot_dir <- file.path(
  output_dir,
  "Phenology_Curves"
)

dir.create(
  phenology_plot_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


#=====================================================
# OBSERVED POLLEN DATA
#=====================================================

pollen_file <- file.path(
  project_dir,
  "Data",
  "Raw",
  "Whittet_data",
  "Pollen_phenology_&_characrteristics.xlsx"
)

observed <- read_excel(
  pollen_file,
  sheet = 1
)

names(observed) <- c(
  "Pop",
  "Lat",
  "Lon",
  "Year",
  "Peak",
  "End"
)

observed <- observed %>%
  mutate(
    Year = as.integer(Year),
    Peak = as.numeric(Peak),
    End = as.numeric(End)
  )

#=====================================================
# LOAD MODEL
#=====================================================

pine_ord_model <- readRDS(
  file.path(
    model_dir,
    "pine_male_ordinal_model.rds"
  )
)

#=====================================================
# SETTINGS
#=====================================================

TBASE <- 3.5

#=====================================================
# EXTRACT ERA5
#=====================================================

for(y in c(2014, 2015, 2016)){
  
  extract_dir <- file.path(
    era5_dir,
    paste0(y, "_extract")
  )
  
  dir.create(
    extract_dir,
    showWarnings = FALSE
  )
  
  unzip(
    zipfile = file.path(
      era5_dir,
      paste0(
        "ERA5_PollenSites_",
        y,
        ".nc"
      )
    ),
    exdir = extract_dir
  )
  
}


all_validation <- list()

years <- c(
  2014,
  2015,
  2016
)

for(year in years){
  
  message(
    paste(
      "Processing",
      year
    )
  )
  
  nc_file <- list.files(
    file.path(
      era5_dir,
      paste0(
        year,
        "_extract"
      )
    ),
    pattern = "\\.nc$",
    recursive = TRUE,
    full.names = TRUE
  )[1]
  
  r <- rast(nc_file)
  
  t2m <- r - 273.15
  
  dates <- as.Date(
    time(t2m)
  )
  
  for(i in 1:nrow(observed)){
    
    if(observed$Year[i] != year)
      next
    
    site <- observed[i, ]
    
    vals <- terra::extract(
      t2m,
      cbind(
        site$Lon,
        site$Lat
      )
    )
    
    temp <- as.numeric(
      vals[1, ]
    )
    
    df <- tibble(
      Pop = site$Pop,
      Lat = site$Lat,
      Lon = site$Lon,
      Year = year,
      Date = dates,
      Temp = temp
    )
    
    all_validation[[length(all_validation)+1]] <- df
    
  }
  
}

validation <- bind_rows(
  all_validation
)

#=====================================================
# DAILY GDD
#=====================================================

validation_daily <- validation %>%
  
  mutate(
    
    HourlyGDD = pmax(
      Temp - TBASE,
      0
    ),
    
    Date = as.Date(Date)
    
  ) %>%
  
  group_by(
    Pop,
    Year,
    Date
  ) %>%
  
  summarise(
    
    GDD = mean(HourlyGDD),
    
    Temp = mean(Temp),
    
    .groups = "drop"
    
  ) %>%
  
  mutate(
    DOY = lubridate::yday(Date)
  ) %>%
  
  arrange(
    Pop,
    Year,
    Date
  ) %>%
  
  group_by(
    Pop,
    Year
  ) %>%
  
  mutate(
    CumGDD = cumsum(GDD)
  ) %>%
  
  ungroup()

#=====================================================
# PREDICT STAGE PROBABILITIES
#=====================================================

probs <- predict(
  pine_ord_model,
  newdata = data.frame(
    CumGDD = validation_daily$CumGDD
  ),
  type = "probs"
)

validation_daily <- bind_cols(
  validation_daily,
  as.data.frame(probs)
)

#=====================================================
# IDENTIFY PEAK POLLEN RELEASE
#=====================================================

results <- validation_daily %>%
  group_by(
    Pop,
    Year
  ) %>%
  summarise(
    
    PredictedPeak = DOY[
      which.max(`3`)
    ],
    
    MaxProb = max(
      `3`,
      na.rm = TRUE
    ),
    
    .groups = "drop"
  )

#=====================================================
# COMPARE TO OBSERVED
#=====================================================

results <- results %>%
  left_join(
    observed,
    by = c(
      "Pop",
      "Year"
    )
  ) %>%
  mutate(
    
    Error =
      PredictedPeak - Peak,
    
    AbsError =
      abs(Error)
    
  )

#=====================================================
# VALIDATION METRICS
#=====================================================

MAE <- mean(
  results$AbsError,
  na.rm = TRUE
)

RMSE <- sqrt(
  mean(
    results$Error^2,
    na.rm = TRUE
  )
)

Bias <- mean(
  results$Error,
  na.rm = TRUE
)

Correlation <- cor(
  results$Peak,
  results$PredictedPeak,
  use = "complete.obs"
)

validation_metrics <- tibble(
  Metric = c(
    "MAE",
    "RMSE",
    "Bias",
    "Correlation"
  ),
  Value = c(
    MAE,
    RMSE,
    Bias,
    Correlation
  )
)

write_csv(
  validation_metrics,
  file.path(
    output_dir,
    "Validation_Metrics.csv"
  )
)

site_summary <- results %>%
  group_by(Pop) %>%
  summarise(
    MeanError = mean(Error),
    MAE = mean(abs(Error)),
    N = n(),
    .groups = "drop"
  )

write_csv(
  site_summary,
  file.path(
    output_dir,
    "Site_Validation_Summary.csv"
  )
)

#=====================================================
# OBSERVED VS PREDICTED
#=====================================================

p_validation <- ggplot(
  results,
  aes(
    x = Peak,
    y = PredictedPeak,
    colour = factor(Year)
  )
) +
  
  geom_point(
    size = 4
  ) +
  
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = 2,
    colour = "black"
  ) +
  
  geom_smooth(
    method = "lm",
    se = FALSE,
    colour = "grey30"
  ) +
  
  coord_equal() +
  
  theme_bw(
    base_size = 14
  ) +
  
  labs(
    title = "Scots Pine Pollen Validation",
    
    subtitle = paste(
      "r =",
      round(Correlation, 2),
      "| MAE =",
      round(MAE, 1),
      "days | Bias =",
      round(Bias, 1),
      "days"
    ),
    
    x = "Observed Peak Pollen Day (DOY)",
    y = "Predicted Peak Pollen Day (DOY)",
    colour = "Year"
  )

ggsave(
  file.path(
    output_dir,
    "Observed_vs_Predicted_PollenPeak.png"
  ),
  p_validation,
  width = 7,
  height = 7,
  dpi = 300
)
#=====================================================
# SAVE RESULTS
#=====================================================

write_csv(
  results,
  file.path(
    output_dir,
    "Pine_Pollen_Validation.csv"
  )
)

#=====================================================
# SUMMARY
#=====================================================

cat("\n")
cat("==============================\n")
cat("PINE POLLEN VALIDATION\n")
cat("==============================\n")
cat("MAE:", round(MAE,2), "days\n")
cat("RMSE:", round(RMSE,2), "days\n")
cat("Bias:", round(Bias,2), "days\n")
cat("Correlation:", round(Correlation,3), "\n")
cat("==============================\n")

for(i in 1:nrow(observed)){
  
  site <- observed$Pop[i]
  year <- observed$Year[i]
  
  peak_obs <- observed$Peak[i]
  
  plot_df <- validation_daily %>%
    filter(
      Pop == site,
      Year == year
    )
  
  peak_row <- which.max(
    plot_df$`3`
  )
  
  pred_peak <- plot_df$DOY[
    peak_row
  ]
  
  peak_prob <- round(
    plot_df$`3`[peak_row],
    2
  )
  
  end_obs <- observed$End[i]
  
  p <- ggplot(
    plot_df,
    aes(
      DOY,
      `3`
    )
  ) +
    
    geom_line(
      colour = "darkgreen",
      linewidth = 1.2
    ) +
    
    geom_vline(
      xintercept = peak_obs,
      colour = "red",
      linewidth = 1,
      linetype = 2
    ) +
    
    geom_vline(
      xintercept = pred_peak,
      colour = "blue",
      linewidth = 1,
      linetype = 2
    ) +
    
    annotate(
      "label",
      x = peak_obs,
      y = 0.95,
      label = paste0(
        "Obs\n",
        peak_obs
      ),
      colour = "red",
      fill = "white",
      size = 3
    ) +
    
    annotate(
      "label",
      x = pred_peak,
      y = 0.75,
      label = paste0(
        "Pred\n",
        pred_peak
      ),
      colour = "blue",
      fill = "white",
      size = 3
    ) +
    
    labs(
      title = paste(
        site,
        year
      ),
      
      subtitle = paste(
        "Observed peak:",
        peak_obs,
        "| Predicted peak:",
        pred_peak,
        "| Error:",
        pred_peak - peak_obs,
        "days"
      ),
      
      x = "Day of Year",
      y = "Stage 3 Probability"
    ) +
    
    theme_bw(base_size = 14)
  
  ggsave(
    file.path(
      phenology_plot_dir,
      paste0(
        gsub(" ", "_", site),
        "_",
        year,
        ".png"
      )
    ),
    p,
    width = 8,
    height = 5,
    dpi = 300
  )
  
}

p_all <- ggplot(
  validation_daily,
  aes(
    DOY,
    `3`
  )
) +
  
  geom_line(
    colour = "darkgreen",
    linewidth = 1
  ) +
  
  geom_vline(
    data = observed,
    aes(
      xintercept = Peak
    ),
    colour = "red",
    linetype = 2
  ) +
  
  facet_grid(
    Year ~ Pop
  ) +
  
  theme_bw(
    base_size = 12
  ) +
  
  labs(
    title = "Scots Pine Pollen Validation",
    subtitle = "Green curve = predicted Stage 3 probability; Red dashed line = observed pollen peak",
    x = "Day of Year",
    y = "Probability of Stage 3"
  )

ggsave(
  file.path(
    output_dir,
    "All_Sites_Pollen_Validation.png"
  ),
  p_all,
  width = 14,
  height = 8,
  dpi = 300
)
