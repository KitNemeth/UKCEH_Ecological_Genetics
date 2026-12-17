library(readr)
library(dplyr)
library(tidyr)
library(writexl)

#--------------------------------------------------
# Load data
#--------------------------------------------------

HI_pine_raw <- read_csv(
  "P:/09092_NCUK_Pollen_modelling/Workfiles/High Intensity - Cleaned/Merged_Pine_Phenology_2026.csv"
) %>%
  mutate(
    Date = as.Date(Date, format = "%d/%m/%Y")
  )

#--------------------------------------------------
# Helper functions
#--------------------------------------------------

safe_max <- function(x){
  
  if(all(is.na(x))){
    NA_real_
  } else {
    max(x, na.rm = TRUE)
  }
  
}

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

clean_phenology <- function(x){
  
  x <- remove_isolated_errors(x)
  
  idx <- !is.na(x)
  
  x[idx] <- cummax(x[idx])
  
  x
}

#--------------------------------------------------
# Collapse multiple scorers per tree/date
#--------------------------------------------------

HI_pine_daily <- HI_pine_raw %>%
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
# Apply phenology cleaning
#--------------------------------------------------

HI_pine_cleanscores <- HI_pine_daily %>%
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

pine_changes <- HI_pine_cleanscores %>%
  filter(
    coalesce(MaleStage != MaleStage_clean, FALSE) |
      coalesce(FemaleStage != FemaleStage_clean, FALSE) |
      coalesce(BudStage != BudStage_clean, FALSE)
  ) %>%
  arrange(TreeID_clean, Date)

#--------------------------------------------------
# Summary
#--------------------------------------------------

pine_changes %>%
  summarise(
    male_changes =
      sum(coalesce(MaleStage != MaleStage_clean, FALSE)),
    
    female_changes =
      sum(coalesce(FemaleStage != FemaleStage_clean, FALSE)),
    
    bud_changes =
      sum(coalesce(BudStage != BudStage_clean, FALSE))
  )

#--------------------------------------------------
# Export
#--------------------------------------------------

write_xlsx(
  HI_pine_cleanscores,
  "P:/09092_NCUK_Pollen_modelling/Workfiles/High Intensity - Cleaned/HI_pine_cleanscores.xlsx"
)

write_xlsx(
  pine_changes,
  "P:/09092_NCUK_Pollen_modelling/Workfiles/High Intensity - Cleaned/HI_pine_corrections.xlsx"
)