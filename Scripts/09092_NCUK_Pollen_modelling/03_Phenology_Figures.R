#=====================================================
# NCUK POLLEN MODELLING
# 03_Phenology_Figures.R
#
# Create phenology figures from cleaned datasets
#
# Outputs:
#   Pine_budburst_with_Yair.png
#   Pine_reproductive_with_Yair.png
#   Oak_budburst_phenology.png
#   Oak_reproductive_phenology.png
#=====================================================

library(tidyverse)
library(lubridate)
library(svglite)

#=====================================================
# READ DATA
#=====================================================

pine <- read_csv(
  "P:/09092_NCUK_Pollen_modelling/Workfiles/High Intensity - Cleaned/Merged_Pine_Phenology_2026.csv"
)

oak <- read_csv(
  "P:/09092_NCUK_Pollen_modelling/Workfiles/High Intensity - Cleaned/Oak_Phenology_2026.csv"
)

pine$Date <- as.Date(pine$Date)
oak$Date <- as.Date(oak$Date, format = "%d/%m/%Y")

#=====================================================
# PINE BUD PHENOLOGY
#=====================================================

bud_dates <- pine %>%
  mutate(
    Stage = case_when(
      str_detect(BudStage, "^2") |
        BudStage == "2" ~ "Bud swelling",
      
      str_detect(BudStage, "^3") |
        BudStage == "3" ~ "Needles emerging",
      
      str_detect(BudStage, "^4") |
        BudStage == "4" ~ "Needles fully expanded",
      
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(Stage)) %>%
  group_by(TreeID_clean, Stage) %>%
  summarise(
    FirstDate = min(Date),
    .groups = "drop"
  ) %>%
  mutate(
    Stage = factor(
      Stage,
      levels = c(
        "Bud swelling",
        "Needles emerging",
        "Needles fully expanded"
      )
    )
  )

pine_bud_plot <- ggplot(
  bud_dates,
  aes(
    x = FirstDate,
    y = Stage,
    fill = Stage
  )
) +
  geom_boxplot(
    width = 0.6,
    alpha = 0.8,
    outlier.shape = NA
  ) +
  geom_jitter(
    width = 0,
    height = 0.15,
    alpha = 0.5,
    size = 2
  ) +
  scale_fill_manual(
    values = c(
      "Bud swelling" = "#c6dbef",
      "Needles emerging" = "#6baed6",
      "Needles fully expanded" = "#2171b5"
    )
  ) +
  theme_classic(base_size = 16) +
  theme(
    legend.position = "none"
  ) +
  labs(
    title = "Timing of Scots pine bud development",
    x = NULL,
    y = NULL
  )

#=====================================================
# PINE REPRODUCTIVE PHENOLOGY
#=====================================================

repro_dates <- pine %>%
  mutate(
    Event = case_when(
      
      MaleStage == "2" ~
        "Male cones visible",
      
      MaleStage == "3" ~
        "Pollen shedding",
      
      MaleStage == "4" ~
        "Pollen shedding finished",
      
      FemaleStage == "2" ~
        "Female cones visible",
      
      FemaleStage == "3" ~
        "Female cones receptive",
      
      FemaleStage == "4" ~
        "Female cone scales closed",
      
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(Event)) %>%
  group_by(TreeID_clean, Event) %>%
  summarise(
    FirstDate = min(Date),
    .groups = "drop"
  ) %>%
  mutate(
    Event = factor(
      Event,
      levels = c(
        "Male cones visible",
        "Pollen shedding",
        "Pollen shedding finished",
        "Female cones visible",
        "Female cones receptive",
        "Female cone scales closed"
      )
    )
  )

pine_repro_plot <- ggplot(
  repro_dates,
  aes(
    x = FirstDate,
    y = Event,
    fill = Event
  )
) +
  geom_boxplot(
    width = 0.6,
    alpha = 0.8,
    outlier.shape = NA
  ) +
  geom_jitter(
    width = 0,
    height = 0.15,
    alpha = 0.5,
    size = 2
  ) +
  scale_fill_manual(
    values = c(
      "Male cones visible" = "#fdbb84",
      "Pollen shedding" = "#e34a33",
      "Pollen shedding finished" = "#990000",
      "Female cones visible" = "#bcbddc",
      "Female cones receptive" = "#756bb1",
      "Female cone scales closed" = "#54278f"
    )
  ) +
  theme_classic(base_size = 16) +
  theme(
    legend.position = "none"
  ) +
  labs(
    title = "Timing of Scots pine reproductive development",
    x = NULL,
    y = NULL
  )

#=====================================================
# OAK BUD PHENOLOGY
#=====================================================

oak_bud_dates <- oak %>%
  mutate(
    Stage = case_when(
      BudStage == 2 ~ "Budburst",
      BudStage == 3 ~ "Leaves visible",
      BudStage == 4 ~ "Leaves expanded",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(Stage)) %>%
  group_by(TreeID_clean, Stage) %>%
  summarise(
    FirstDate = min(Date),
    .groups = "drop"
  ) %>%
  mutate(
    Stage = factor(
      Stage,
      levels = c(
        "Budburst",
        "Leaves visible",
        "Leaves expanded"
      )
    )
  )

oak_bud_plot <- ggplot(
  oak_bud_dates,
  aes(
    x = FirstDate,
    y = Stage,
    fill = Stage
  )
) +
  geom_boxplot(
    width = 0.6,
    alpha = 0.85,
    outlier.shape = NA
  ) +
  geom_jitter(
    width = 0,
    height = 0.15,
    alpha = 0.5,
    size = 2
  ) +
  scale_fill_manual(
    values = c(
      "Budburst" = "#a1d99b",
      "Leaves visible" = "#41ab5d",
      "Leaves expanded" = "#005a32"
    )
  ) +
  theme_classic(base_size = 16) +
  theme(
    legend.position = "none"
  ) +
  labs(
    title = "Timing of oak spring development",
    x = NULL,
    y = NULL
  )

#=====================================================
# OAK REPRODUCTIVE PHENOLOGY
#=====================================================

oak_repro_dates <- oak %>%
  mutate(
    Event = case_when(
      MaleStage == 2 ~ "Catkins emerging",
      MaleStage == 3 ~ "Catkins expanded",
      MaleStage == 4 ~ "Peak flowering",
      MaleStage == 5 ~ "Flowering finished",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(Event)) %>%
  group_by(TreeID_clean, Event) %>%
  summarise(
    FirstDate = min(Date),
    .groups = "drop"
  ) %>%
  mutate(
    Event = factor(
      Event,
      levels = c(
        "Catkins emerging",
        "Catkins expanded",
        "Peak flowering",
        "Flowering finished"
      )
    )
  )

oak_repro_plot <- ggplot(
  oak_repro_dates,
  aes(
    x = FirstDate,
    y = Event,
    fill = Event
  )
) +
  geom_boxplot(
    width = 0.6,
    alpha = 0.85,
    outlier.shape = NA
  ) +
  geom_jitter(
    width = 0,
    height = 0.15,
    alpha = 0.5,
    size = 2
  ) +
  scale_fill_manual(
    values = c(
      "Catkins emerging" = "#fdd0a2",
      "Catkins expanded" = "#fdae6b",
      "Peak flowering" = "#e6550d",
      "Flowering finished" = "#7f2704"
    )
  ) +
  theme_classic(base_size = 16) +
  theme(
    legend.position = "none"
  ) +
  labs(
    title = "Timing of oak reproductive development",
    x = NULL,
    y = NULL
  )

#=====================================================
# SAVE FIGURES
#=====================================================

ggsave(
  "P:/09092_NCUK_Pollen_modelling/Workfiles/Figures/Pine_budburst_with_Yair.png",
  pine_bud_plot,
  width = 10,
  height = 5,
  dpi = 600,
  bg = "white"
)

ggsave(
  "P:/09092_NCUK_Pollen_modelling/Workfiles/Figures/Pine_reproductive_with_Yair.png",
  pine_repro_plot,
  width = 10,
  height = 5,
  dpi = 600,
  bg = "white"
)

ggsave(
  "P:/09092_NCUK_Pollen_modelling/Workfiles/Figures/Oak_budburst_phenology.png",
  oak_bud_plot,
  width = 10,
  height = 5,
  dpi = 600,
  bg = "white"
)

ggsave(
  "P:/09092_NCUK_Pollen_modelling/Workfiles/Figures/Oak_reproductive_phenology.png",
  oak_repro_plot,
  width = 10,
  height = 5,
  dpi = 600,
  bg = "white"
)

ggsave(
  "P:/09092_NCUK_Pollen_modelling/Workfiles/Figures/Pine_budburst_with_Yair.svg",
  pine_bud_plot,
  width = 10,
  height = 5
)

ggsave(
  "P:/09092_NCUK_Pollen_modelling/Workfiles/Figures/Pine_reproductive_with_Yair.svg",
  pine_repro_plot,
  width = 10,
  height = 5
)

ggsave(
  "P:/09092_NCUK_Pollen_modelling/Workfiles/Figures/Oak_budburst_phenology.svg",
  oak_bud_plot,
  width = 10,
  height = 5
)

ggsave(
  "P:/09092_NCUK_Pollen_modelling/Workfiles/Figures/Oak_reproductive_phenology.svg",
  oak_repro_plot,
  width = 10,
  height = 5
)