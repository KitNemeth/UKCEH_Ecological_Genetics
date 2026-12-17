library(readr)
library(dplyr)
library(tidyr)
library(writexl)

#--------------------------------------------------
# Load data
#--------------------------------------------------

oak <- read_csv(
  "P:/09092_NCUK_Pollen_modelling/Workfiles/High Intensity - Cleaned/Oak_Phenology_2026.csv"
) %>%
  mutate(
    Date = as.Date(Date, format = "%d/%m/%Y")
  )

#--------------------------------------------------
# Helper
#--------------------------------------------------

safe_max <- function(x) {
  if (all(is.na(x))) {
    NA_real_
  } else {
    max(x, na.rm = TRUE)
  }
}

#--------------------------------------------------
# Collapse multiple scorers per tree/date
#--------------------------------------------------

oak_daily <- oak %>%
  group_by(TreeID_clean, Date) %>%
  summarise(
    Source = first(Source),
    MaleStage   = safe_max(MaleStage),
    FemaleStage = safe_max(FemaleStage),
    BudStage    = safe_max(BudStage),
    .groups = "drop"
  ) %>%
  arrange(TreeID_clean, Date) %>%
  group_by(TreeID_clean) %>%
  fill(
    MaleStage,
    FemaleStage,
    BudStage,
    .direction = "down"
  ) %>%
  ungroup()

#--------------------------------------------------
# Remove isolated spikes/dips
#--------------------------------------------------

remove_isolated_errors <- function(x){
  
  out <- x
  
  if(length(x) < 3) return(out)
  
  for(i in 2:(length(x) - 1)){
    
    prev_val <- x[i - 1]
    curr_val <- x[i]
    next_val <- x[i + 1]
    
    if(any(is.na(c(prev_val, curr_val, next_val))))
      next
    
    if(prev_val == next_val &&
       curr_val != prev_val){
      
      out[i] <- prev_val
    }
  }
  
  out
}

#--------------------------------------------------
# Monotonic phenology cleaning
#--------------------------------------------------

clean_phenology <- function(x){
  
  x <- remove_isolated_errors(x)
  
  idx <- !is.na(x)
  
  x[idx] <- cummax(x[idx])
  
  x
}

#--------------------------------------------------
# Apply cleaning
#--------------------------------------------------

oak_clean <- oak_daily %>%
  arrange(TreeID_clean, Date) %>%
  group_by(TreeID_clean) %>%
  mutate(
    MaleStage_clean   = clean_phenology(MaleStage),
    FemaleStage_clean = clean_phenology(FemaleStage),
    BudStage_clean    = clean_phenology(BudStage)
  ) %>%
  ungroup()

#--------------------------------------------------
# Review corrections
#--------------------------------------------------

changes <- oak_clean %>%
  filter(
    MaleStage != MaleStage_clean |
      FemaleStage != FemaleStage_clean |
      BudStage != BudStage_clean
  ) %>%
  arrange(TreeID_clean, Date)

#--------------------------------------------------
# Summary
#--------------------------------------------------

changes %>%
  summarise(
    male_changes =
      sum(MaleStage != MaleStage_clean, na.rm = TRUE),
    
    female_changes =
      sum(FemaleStage != FemaleStage_clean, na.rm = TRUE),
    
    bud_changes =
      sum(BudStage != BudStage_clean, na.rm = TRUE)
  )

oak_daily <- oak_daily %>%
  mutate(
    across(
      c(MaleStage, FemaleStage, BudStage),
      ~ ifelse(is.infinite(.), NA, .)
    )
  )

#--------------------------------------------------
# Inspect specific trees
#--------------------------------------------------

oak_clean %>%
  filter(TreeID_clean == "SENTINELOAK_02") %>%
  select(
    Date,
    MaleStage,
    MaleStage_clean,
    FemaleStage,
    FemaleStage_clean,
    BudStage,
    BudStage_clean
  ) %>%
  print(n = Inf)

#--------------------------------------------------
# Export
#--------------------------------------------------

write_xlsx(
  oak_clean,
  "P:/09092_NCUK_Pollen_modelling/Workfiles/High Intensity - Cleaned/Oak_Phenology_Cleaned.xlsx"
)

write_xlsx(
  changes,
  "P:/09092_NCUK_Pollen_modelling/Workfiles/High Intensity - Cleaned/Oak_Phenology_Corrections.xlsx"
)
