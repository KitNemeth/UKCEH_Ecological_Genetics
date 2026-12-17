#=====================================================
# NCUK POLLEN MODELLING
# 02_Oak_Phenology_Cleaning.R
#=====================================================

library(tidyverse)
library(lubridate)
library(readxl)

#=====================================================
# LOAD DATA
#=====================================================

oak <- read_excel(
  "P:/09092_NCUK_Pollen_modelling/Workfiles/Survey123 data/High Intensity/10_08_2026/oak_species_quercus_sp_2.xlsx",
  sheet = "oak_species_quercus_sp_2_clean")

survey0 <- read_excel(
  "P:/09092_NCUK_Pollen_modelling/Workfiles/Survey123 data/High Intensity/10_08_2026/survey_0.xlsx"
)

#=====================================================
# APPEND COORDINATES
#=====================================================

coords <- survey0 %>%
  select(
    GlobalID,
    Source = `Site`,
    Longitude = x,
    Latitude = y
  )

oak <- oak %>%
  left_join(
    coords,
    by = c(
      "ParentGlobalID" = "GlobalID"
    )
  )

#=====================================================
# REMOVE EXCLUSIONS
#=====================================================

excluded_ids <- c(
  # Insert exclusions here
)

oak <- oak %>%
  filter(
    !str_detect(`Tree ID`,
                regex("birch", ignore_case = TRUE)),
    !str_detect(`Tree ID`,
                regex("test", ignore_case = TRUE)),
    !GlobalID %in% excluded_ids
  )

#=====================================================
# PARSE DATES
#=====================================================

oak <- oak %>%
  mutate(
    Date = as.Date(Date)
  )

#=====================================================
# CREATE STANDARDISED TREE IDs
#=====================================================

oak <- oak %>%
  mutate(
    SiteCode = case_when(
      Source == "Fellside Wood" ~ "FW",
      Source == "Tarn Plantation" ~ "TP",
      Source == "Old Hutton" ~ "OH",
      Source == "Kendal Castle" ~ "KC",
      Source == "Worcester Woods" ~ "WW",
      Source == "Upton upon Severn" ~ "UUS",
      Source == "UKCEH Edinburgh" ~ "SO",
      Source == "Yair" ~ "YA",
      TRUE ~ NA_character_
    ),
    
    TreeNum = str_extract('Tree ID', "\\d+"),
    
    TreeID_clean = if_else(
      !is.na(TreeNum),
      paste0(
        SiteCode,
        "_",
        str_pad(TreeNum, 2, pad = "0")
      ),
      NA_character_
    )
  )

#=====================================================
# SAVE
#=====================================================

write_csv(
  oak,
  "P:/09092_NCUK_Pollen_modelling/Workfiles/High Intensity - Cleaned/Oak_Phenology_2026.csv"
)
