#=====================================================
# NCUK POLLEN MODELLING
# 04_Emission_Estimates.R
#
# Inputs:
#   Merged_Pine_Phenology_2026.csv
#   Oak_Phenology_2026.csv
#
# Outputs:
#   Pine_daily_emissions.csv
#   Oak_daily_emissions.csv
#
# Notes:
#   Current tree density estimates are provisional.
#   Yair values are temporary estimates.
#   Pine pollen-per-tree estimate requires review.
#=====================================================

library(tidyverse)

#=====================================================
# PINE EMISSIONS
#=====================================================

pinephenology <- read_csv(
  "P:/09092_NCUK_Pollen_modelling/Data/Processed/Phenology/Pine/Merged_Pine_Phenology_2026.csv",
  show_col_types = FALSE
)

pinephenology <- pinephenology %>%
  mutate(
    Date = as.Date(Date, format = "%d/%m/%Y")
  )

pinephenology <- pinephenology %>%
  mutate(
    Source = case_when(
      Source %in% c(
        "Kendal Castle",
        "Old Hutton",
        "Tarn Plantation"
      ) ~ "Kendal/Hutton/Tarn",
      TRUE ~ Source
    )
  )
#----------------------------------
# Trees monitored per site
#----------------------------------

pine_site_totals <- pinephenology %>%
  filter(
    Source %in% c(
      "Yair",
      "UKCEH Edinburgh",
      "Kendal/Hutton/Tarn"
    )
  ) %>%
  group_by(Source) %>%
  summarise(
    total_trees = n_distinct(TreeID_clean),
    .groups = "drop"
  )

#----------------------------------
# Daily proportion shedding pollen
# MaleStage = 3
#----------------------------------

pine_daily <- pinephenology %>%
  filter(
    Source %in% c(
      "Yair",
      "UKCEH Edinburgh",
      "Kendal/Hutton/Tarn"
    )
  ) %>%
  mutate(
    MaleStage = as.numeric(
      str_extract(
        as.character(MaleStage),
        "^[0-9]"
      )
    )
  ) %>%
  filter(!is.na(MaleStage)) %>%
  group_by(Source, Date) %>%
  summarise(
    n_shedding = n_distinct(
      TreeID_clean[MaleStage == 3]
    ),
    .groups = "drop"
  ) %>%
  left_join(
    pine_site_totals,
    by = "Source"
  ) %>%
  mutate(
    prop_shedding =
      n_shedding / total_trees
  )

#----------------------------------
# Interpolate between survey dates
#----------------------------------

pine_curve <- pine_daily %>%
  group_by(Source) %>%
  arrange(Date) %>%
  complete(
    Date = seq(
      min(Date),
      max(Date),
      by = "day"
    )
  ) %>%
  mutate(
    prop_shedding = approx(
      x = Date[!is.na(prop_shedding)],
      y = prop_shedding[!is.na(prop_shedding)],
      xout = Date,
      method = "linear"
    )$y
  ) %>%
  ungroup()

#----------------------------------
# Calculate release period from
# observed pollen shedding duration
#----------------------------------

pine_release <- pinephenology %>%
  mutate(
    MaleStage = as.numeric(
      str_extract(
        as.character(MaleStage),
        "^[0-9]"
      )
    )
  ) %>%
  group_by(Source, TreeID_clean) %>%
  summarise(
    
    StartDate =
      if(any(MaleStage == 3, na.rm = TRUE))
        min(Date[MaleStage == 3], na.rm = TRUE)
    else
      as.Date(NA),
    
    EndDate =
      if(any(MaleStage == 4, na.rm = TRUE))
        min(Date[MaleStage == 4], na.rm = TRUE)
    else
      as.Date(NA),
    
    .groups = "drop"
    
  ) %>%
  mutate(
    DurationDays = as.numeric(EndDate - StartDate)
  ) %>%
  filter(
    !is.na(DurationDays),
    DurationDays > 0
  ) %>%
  group_by(Source) %>%
  summarise(
    MeanDurationDays = mean(
      DurationDays,
      na.rm = TRUE
    ),
    ReleasePeriod =
      MeanDurationDays * 86400,
    Ntrees = n(),
    .groups = "drop"
  )


pine_release <- pine_release %>%
  mutate(
    Source = case_when(
      Source %in% c(
        "Kendal Castle",
        "Old Hutton",
        "Tarn Plantation"
      ) ~ "Kendal/Hutton/Tarn",
      TRUE ~ Source
    )
  ) %>%
  group_by(Source) %>%
  summarise(
    MeanDurationDays = mean(
      MeanDurationDays,
      na.rm = TRUE
    ),
    ReleasePeriod =
      MeanDurationDays * 86400,
    Ntrees = sum(Ntrees),
    .groups = "drop"
  )

pine_release

#----------------------------------
# Site parameters
#----------------------------------
#2e9 pollen per tree doesn't seem accurate and should be replaced if we can find a new source
pine_params <- tribble(
  ~Source,              ~TreesPerCell, ~PollenPerTree, ~CellArea,
  "Yair",                      2000,           2e9,      9000000,
  "UKCEH Edinburgh",           3666,           2e9,      9000000,
  "Kendal/Hutton/Tarn",         425,           2e9,      9000000
) %>%
  left_join(
    pine_release %>%
      dplyr::select(Source, ReleasePeriod),
    by = "Source"
  )

#----------------------------------
# Calculate emissions
#----------------------------------

pine_emissions <- pine_curve %>%
  left_join(
    pine_params,
    by = "Source"
  ) %>%
  mutate(
    shedding_trees =
      prop_shedding * TreesPerCell,
    
    grains_m2_s =
      (shedding_trees * PollenPerTree) /
      (ReleasePeriod * CellArea)
  )

#----------------------------------
# Save
#----------------------------------

write_csv(
  pine_emissions,
  "P:/09092_NCUK_Pollen_modelling/Workfiles/Pine_daily_emissions.csv"
)

#=====================================================
# OAK EMISSIONS
#=====================================================

oakphenology <- read_csv(
  "P:/09092_NCUK_Pollen_modelling/Data/Processed/Phenology/Oak/Oak_Phenology_2026.csv",
  show_col_types = FALSE
)

oakphenology <- oakphenology %>%
  mutate(
    Date = as.Date(
      Date,
      format = "%d/%m/%Y"
    )
  )

#----------------------------------
# Trees monitored per site
#----------------------------------

oak_site_totals <- oakphenology %>%
  group_by(Source) %>%
  summarise(
    total_trees = n_distinct(
      TreeID_clean
    ),
    .groups = "drop"
  )

#----------------------------------
# Daily proportion flowering
# MaleStage >= 4
#----------------------------------

oak_daily <- oakphenology %>%
  filter(!is.na(MaleStage)) %>%
  group_by(Source, Date) %>%
  summarise(
    n_flowering = n_distinct(
      TreeID_clean[MaleStage >= 4]
    ),
    .groups = "drop"
  ) %>%
  left_join(
    oak_site_totals,
    by = "Source"
  ) %>%
  mutate(
    prop_flowering =
      n_flowering / total_trees
  ) %>%
  filter(
    Source %in% c(
      "Yair",
      "UKCEH Edinburgh",
      "Fellside Wood",
      "Tarn Plantation"
    )
  )

#----------------------------------
# Interpolate flowering curves
#----------------------------------

oak_curve <- oak_daily %>%
  group_by(Source) %>%
  arrange(Date) %>%
  complete(
    Date = seq(
      min(Date),
      max(Date),
      by = "day"
    )
  ) %>%
  mutate(
    prop_flowering = approx(
      x = Date[!is.na(prop_flowering)],
      y = prop_flowering[!is.na(prop_flowering)],
      xout = Date,
      method = "linear"
    )$y
  ) %>%
  ungroup()

#----------------------------------
# Combine Fellside and Tarn
#----------------------------------

oak_curve <- oak_curve %>%
  mutate(
    Source = case_when(
      Source %in% c(
        "Fellside Wood",
        "Tarn Plantation"
      ) ~ "Fellside/Tarn",
      TRUE ~ Source
    )
  ) %>%
  group_by(Source, Date) %>%
  summarise(
    prop_flowering =
      mean(
        prop_flowering,
        na.rm = TRUE
      ),
    .groups = "drop"
  )

#----------------------------------
# Calculate release period from
# flowering duration
#----------------------------------

oak_release <- oakphenology %>%
  mutate(
    MaleStage = as.numeric(MaleStage)
  ) %>%
  group_by(Source, TreeID_clean) %>%
  summarise(
    
    StartDate =
      if(any(MaleStage == 4, na.rm = TRUE))
        min(Date[MaleStage == 4], na.rm = TRUE)
    else
      as.Date(NA),
    
    EndDate =
      if(any(MaleStage == 5, na.rm = TRUE))
        min(Date[MaleStage == 5], na.rm = TRUE)
    else
      as.Date(NA),
    
    .groups = "drop"
    
  ) %>%
  mutate(
    DurationDays =
      as.numeric(EndDate - StartDate)
  ) %>%
  filter(
    !is.na(DurationDays),
    DurationDays > 0
  ) %>%
  group_by(Source) %>%
  summarise(
    MeanDurationDays =
      mean(DurationDays, na.rm = TRUE),
    
    ReleasePeriod =
      MeanDurationDays * 86400,
    
    Ntrees = n(),
    
    .groups = "drop"
  )

oak_release <- oak_release %>%
  mutate(
    Source = case_when(
      Source %in% c(
        "Fellside Wood",
        "Tarn Plantation"
      ) ~ "Fellside/Tarn",
      TRUE ~ Source
    )
  ) %>%
  group_by(Source) %>%
  summarise(
    MeanDurationDays = mean(
      MeanDurationDays,
      na.rm = TRUE
    ),
    ReleasePeriod =
      MeanDurationDays * 86400,
    Ntrees = sum(Ntrees),
    .groups = "drop"
  )

oak_release
#----------------------------------
# Site parameters
#----------------------------------
#2000 for Yair is a guess currently, Luisa to replace
oak_params <- tribble(
  ~Source,            ~TreesPerCell, ~PollenPerTree, ~CellArea,
  "Yair",                    2000,      1.76e11,      9000000,
  "UKCEH Edinburgh",         1170,      1.76e11,      9000000,
  "Fellside/Tarn",          13950,      1.76e11,      9000000
) %>%
  left_join(
    oak_release %>%
      dplyr::select(Source, ReleasePeriod),
    by = "Source"
  )

#----------------------------------
# Calculate emissions
#----------------------------------

oak_emissions <- oak_curve %>%
  left_join(
    oak_params,
    by = "Source"
  ) %>%
  mutate(
    flowering_trees =
      prop_flowering * TreesPerCell,
    
    grains_m2_s =
      (flowering_trees * PollenPerTree) /
      (ReleasePeriod * CellArea)
  )

#----------------------------------
# Save
#----------------------------------

write_csv(
  oak_emissions,
  "P:/09092_NCUK_Pollen_modelling/Workfiles/Oak_daily_emissions.csv"
)

#----------------------------------
# Quick summaries
#----------------------------------

pine_emissions %>%
  group_by(Source) %>%
  summarise(
    MeanEmission = mean(grains_m2_s, na.rm = TRUE),
    PeakEmission = max(grains_m2_s, na.rm = TRUE),
    .groups = "drop"
  )

oak_emissions %>%
  group_by(Source) %>%
  summarise(
    MeanEmission = mean(grains_m2_s, na.rm = TRUE),
    PeakEmission = max(grains_m2_s, na.rm = TRUE),
    .groups = "drop"
  )

#----------------------------------
# Pine emission plot
#----------------------------------

pine_emission_plot <- ggplot(
  pine_emissions,
  aes(
    x = Date,
    y = grains_m2_s,
    colour = Source
  )
) +
  geom_line(linewidth = 1) +
  theme_classic(base_size = 14) +
  labs(
    title = "Estimated Scots pine pollen emissions",
    x = "Date",
    y = expression("Emission (grains m"^-2 * " s"^-1 * ")")
  )

pine_emission_plot

#----------------------------------
# Oak emission plot
#----------------------------------

oak_emission_plot <- ggplot(
  oak_emissions,
  aes(
    x = Date,
    y = grains_m2_s,
    colour = Source
  )
) +
  geom_line(linewidth = 1) +
  theme_classic(base_size = 14) +
  labs(
    title = "Estimated oak pollen emissions",
    x = "Date",
    y = expression("Emission (grains m"^-2 * " s"^-1 * ")")
  )

oak_emission_plot

