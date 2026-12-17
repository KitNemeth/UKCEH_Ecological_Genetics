#=====================================================
# NCUK POLLEN MODELLING
# 01_Pine_Phenology_Cleaning.R
#
# Purpose:
# Read Survey123 and Yair pine phenology data,
# standardise formats and save merged dataset.
#=====================================================

library(tidyverse)
library(readxl)
library(writexl)
library(lubridate)

#=====================================================
# READ SURVEY123 HIGH-INTENSITY DATA
#=====================================================

survey123 <- read_csv(
  "P:/09092_NCUK_Pollen_modelling/Workfiles/Survey123 data/High Intensity/10_08_2026/scots_pine_pinus_sylvestris_1.csv",
  show_col_types = FALSE
)

survey123 <- survey123 %>%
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
  )

#=====================================================
# READ YAIR DATA
#=====================================================

raw <- read_excel(
  "P:/09092_NCUK_Pollen_modelling/Workfiles/Yair_Phenology_2026.xlsx",
  sheet = "data - clean",
  skip = 2,
  col_names = FALSE
)

# row containing dates
date_row <- raw[1, ]

# row containing variable names
header_row <- raw[2, ]

# actual tree data
dat <- raw[-c(1, 2), ]

#=====================================================
# BUILD COLUMN NAMES
#=====================================================

new_names <- character(ncol(dat))

new_names[1:4] <- c(
  "Order",
  "block",
  "TreeID",
  "fam"
)

date_cols <- as.character(
  unlist(date_row[5:ncol(raw)])
)

for(i in seq_along(date_cols)) {
  
  if(
    i > 1 &&
    (is.na(date_cols[i]) || date_cols[i] == "NA")
  ){
    date_cols[i] <- date_cols[i - 1]
  }
  
}

var_cols <- as.character(
  unlist(header_row[5:ncol(raw)])
)

new_names[5:ncol(dat)] <- paste(
  date_cols,
  var_cols,
  sep = "_"
)

names(dat) <- new_names

#=====================================================
# CONVERT TO LONG FORMAT
#=====================================================

yair_long <- dat %>%
  pivot_longer(
    cols = -(Order:fam),
    names_to = c("DateCode", "Variable"),
    names_sep = "_",
    values_to = "Stage"
  ) %>%
  mutate(
    Date = as.Date(
      as.numeric(DateCode),
      origin = "1899-12-30"
    )
  )

#=====================================================
# CONVERT TO SURVEY123 FORMAT
#=====================================================

yair_pine <- yair_long %>%
  select(
    TreeID,
    Date,
    Variable,
    Stage
  ) %>%
  pivot_wider(
    names_from = Variable,
    values_from = Stage
  ) %>%
  rename(
    `Tree ID` = TreeID,
    `Female cone stage` = `Female Cones`,
    `Male cone stage` = `Male Cones`,
    `Budburst stage` = Budburst
  ) %>%
  mutate(
    Source = "Yair",
    Longitude = -2.8929359,
    Latitude = 55.603724
  )

#=====================================================
# STANDARDISE SURVEY123 FORMAT
#=====================================================

survey123_transformed <- survey123 %>%
  filter(
    !str_detect(
      `Tree ID`,
      regex("test", ignore_case = TRUE)
    )
  ) %>%
  transmute(
    Source,
    TreeID = case_when(
      str_detect(
        str_trim(as.character(`Tree ID`)),
        "^[0-9]+$"
      ) ~ paste(
        "Sentinel Pine",
        str_trim(`Tree ID`)
      ),
      TRUE ~ as.character(`Tree ID`)
    ),
    ParentGlobalID,
    Date,
    Longitude = x,
    Latitude = y,
    FemaleStage = str_extract(
      `Female cone stage`,
      "^[0-9]"
    ),
    MaleStage = str_extract(
      `Male cone stage`,
      "^[0-9]"
    ),
    BudStage = str_extract(
      `Budburst stage`,
      "^[0-9]"
    )
  )

#=====================================================
# STANDARDISE YAIR FORMAT
#=====================================================

yair_transformed <- yair_pine %>%
  transmute(
    Source,
    TreeID = `Tree ID`,
    Date,
    Longitude,
    Latitude,
    FemaleStage = as.character(`Female cone stage`),
    MaleStage = as.character(`Male cone stage`),
    BudStage = as.character(`Budburst stage`)
  )

#=====================================================
# MERGE DATASETS
#=====================================================

phenology <- bind_rows(
  survey123_transformed,
  yair_transformed
)

#=====================================================
# CREATE CLEAN TREE IDS
#=====================================================

phenology <- phenology %>%
  mutate(
    TreeID_clean = TreeID %>%
      str_to_upper() %>%
      str_replace_all("[[:space:]_-]+", "") %>%
      str_replace_all("SENTINAL", "SENTINEL") %>%
      str_replace("^SCOTSPINE", "SENTINELPINE")
  )

#----------------------------------
# Save
#----------------------------------

write_xlsx(
  phenology,
  "P:/09092_NCUK_Pollen_modelling/Workfiles/High Intensity - Cleaned/Merged_Pine_Phenology_2026.xlsx"
)