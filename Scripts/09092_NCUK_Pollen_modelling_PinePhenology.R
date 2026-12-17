phenology <- read.csv(
  "P:/09092_NCUK_Pollen_modelling/data/Processed/Phenology/Pine/Merged_Pine_Phenology_2026.csv",
  stringsAsFactors = FALSE
)

phenology$Date <- as.Date(
  phenology$Date,
  format = "%d/%m/%Y"
)

bud_swelling <- phenology %>%
  filter(BudStage == 2) %>%
  group_by(TreeID_clean) %>%
  summarise(
    Date = min(Date),
    Latitude = mean(Latitude),
    Longitude = mean(Longitude),
    Site = first(Source),
    .groups = "drop"
  ) %>%
  mutate(
    DOY = lubridate::yday(Date)
  )

pollen <- phenology %>%
  filter(MaleStage >= 3) %>%
  group_by(TreeID_clean) %>%
  summarise(
    Date = min(Date),
    Latitude = first(Latitude),
    Longitude = first(Longitude),
    Source = first(Source),
    .groups = "drop"
  ) %>%
  mutate(
    DOY = lubridate::yday(Date)
  )

library(sf)
library(elevatr)

pts <- st_as_sf(
  pollen,
  coords = c("Longitude", "Latitude"),
  crs = 4326
)

elev <- get_elev_point(
  pts,
  src = "aws"
)

pollen$Elevation <- elev$elevation

ggplot(
  pollen,
  aes(Elevation, DOY)
) +
  geom_point() +
  geom_smooth(method = "lm")

ggplot(
  pollen,
  aes(SpringTemp, DOY)
) +
  geom_point() +
  geom_smooth(method = "lm")

sites <- phenology %>%
  group_by(Source) %>%
  summarise(
    Longitude = mean(Longitude, na.rm = TRUE),
    Latitude = mean(Latitude, na.rm = TRUE),
    .groups = "drop"
  )

library(sf)

obs_sf <- st_as_sf(
  phenology,
  coords = c("Longitude", "Latitude"),
  crs = 4326
)

library(terra)
library(lubridate)

#phenology$Date <- as.Date(phenology$Date)

phenology$MonthName <- month(phenology$Date, label = TRUE, abbr = TRUE)

library(terra)
library(lubridate)
library(dplyr)

# Load the six NetCDFs once
gdd_files <- list(
  Jan  = rast("P:/09092_NCUK_Pollen_modelling/Workfiles/era5/gdd_uk_2026_Jan_2026.nc"),
  Feb  = rast("P:/09092_NCUK_Pollen_modelling/Workfiles/era5/gdd_uk_2026_Feb_2026.nc"),
  Mar  = rast("P:/09092_NCUK_Pollen_modelling/Workfiles/era5/gdd_uk_2026_Mar_2026.nc"),
  Apr  = rast("P:/09092_NCUK_Pollen_modelling/Workfiles/era5/gdd_uk_2026_Apr_2026.nc"),
  May  = rast("P:/09092_NCUK_Pollen_modelling/Workfiles/era5/gdd_uk_2026_May_2026.nc"),
  Jun  = rast("P:/09092_NCUK_Pollen_modelling/Workfiles/era5/gdd_uk_2026_June_2026.nc")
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

# New column
phenology$GDD <- NA_real_

phenology$CumGDD <- NA_real_

phenology <- phenology %>%
  mutate(
    Longitude = ifelse(Longitude == 0, NA, Longitude),
    Latitude  = ifelse(Latitude == 0, NA, Latitude)
  )


for(i in seq_len(nrow(phenology))) {
  
  if(is.na(phenology$Longitude[i]) ||
     is.na(phenology$Latitude[i])) {
    next
  }
  
  month_name <- month(
    phenology$Date[i],
    label = TRUE,
    abbr = TRUE
  )
  
  r <- gdd_files[[as.character(month_name)]]
  
  day_num <- day(phenology$Date[i])
  
  phenology$GDD[i] <- terra::extract(
    r[[day_num]],
    matrix(
      c(
        phenology$Longitude[i],
        phenology$Latitude[i]
      ),
      ncol = 2
    )
  )[1,1]
}

phenology$CumGDD <- NA_real_

origin <- as.Date("2026-01-01")

for(i in seq_len(nrow(phenology))) {
  
  if(is.na(phenology$Longitude[i]) ||
     is.na(phenology$Latitude[i])) {
    next
  }
  
  day_index <-
    as.numeric(
      phenology$Date[i] - origin
    ) + 1
  
  phenology$CumGDD[i] <- terra::extract(
    all_gdd_cum[[day_index]],
    matrix(
      c(
        phenology$Longitude[i],
        phenology$Latitude[i]
      ),
      ncol = 2
    )
  )[1,1]
}
library(dplyr)
library(lubridate)

pollen <- phenology %>%
  filter(MaleStage == 3) %>%
  group_by(TreeID_clean) %>%
  summarise(
    Date = min(as.Date(Date)),
    Latitude = first(Latitude),
    Longitude = first(Longitude),
    GDD = first(GDD),
    Source = first(Source),
    .groups = "drop"
  ) %>%
  mutate(
    DOY = yday(Date)
  )

pollen <- left_join(
  pollen,
  st_drop_geometry(elev) %>%
    dplyr::select(TreeID_clean, elevation),
  by = "TreeID_clean"
)

pollen <- pollen %>%
  rename(Elevation = elevation)

m_elev <- lm(DOY ~ Elevation, data = pollen)

summary(m_elev)

m_gdd <- lm(DOY ~ GDD, data = pollen)

summary(m_gdd)

m_both <- lm(
  DOY ~ Elevation + GDD,
  data = pollen
)

summary(m_both)

bud_swelling <- phenology %>%
  filter(BudStage == 2) %>%
  group_by(TreeID_clean) %>%
  summarise(
    Date = min(Date),
    Source = first(Source),
    Latitude = first(Latitude),
    Longitude = first(Longitude),
    .groups = "drop"
  ) %>%
  mutate(
    DOY = yday(Date)
  )

summary(bud_swelling$DOY)

pollen_duration <- phenology %>%
  group_by(TreeID_clean) %>%
  summarise(
    StartDate = if(any(MaleStage == 3, na.rm = TRUE))
      min(Date[MaleStage == 3], na.rm = TRUE)
    else as.Date(NA),
    
    EndDate = if(any(MaleStage == 4, na.rm = TRUE))
      min(Date[MaleStage == 4], na.rm = TRUE)
    else as.Date(NA),
    
    Source = first(Source),
    .groups = "drop"
  ) %>%
  mutate(
    DurationDays = as.numeric(EndDate - StartDate)
  ) %>%
  filter(!is.na(DurationDays))

site_duration <- pollen_duration %>%
  group_by(Source) %>%
  summarise(
    MeanDuration = mean(DurationDays, na.rm = TRUE),
    MedianDuration = median(DurationDays, na.rm = TRUE),
    MinDuration = min(DurationDays, na.rm = TRUE),
    MaxDuration = max(DurationDays, na.rm = TRUE)
  )


###01/09/2026 heatsum test
pine_events <- phenology %>%
  group_by(TreeID_clean) %>%
  summarise(
    Site = first(Source),

    CumGDD_bud =
      if(any(BudStage == 2, na.rm = TRUE))
        min(CumGDD[BudStage == 2], na.rm = TRUE)
      else
        NA_real_,

    CumGDD_shedding =
      if(any(MaleStage == 3, na.rm = TRUE))
        min(CumGDD[MaleStage == 3], na.rm = TRUE)
      else
        NA_real_,

    CumGDD_finished =
      if(any(MaleStage == 4, na.rm = TRUE))
        min(CumGDD[MaleStage == 4], na.rm = TRUE)
      else
        NA_real_,

    .groups = "drop"
  )

summary(pine_events$CumGDD_shedding)

pine_events %>%
  filter(!is.na(CumGDD_shedding)) %>%
  group_by(Site) %>%
  summarise(
    mean_CumGDD = mean(CumGDD_shedding),
    sd_CumGDD = sd(CumGDD_shedding),
    min_CumGDD = min(CumGDD_shedding),
    max_CumGDD = max(CumGDD_shedding),
    n = n()
  )

pollen_plot <- pollen %>%
  mutate(
    Site = case_when(
      Source %in% c(
        "Kendal Castle",
        "Old Hutton",
        "Tarn Plantation"
      ) ~ "Tarn",
      trimws(Source) == "UKCEH Edinburgh" ~ "UKCEH Edinburgh",
      TRUE ~ Source
    )
  )

cum_pollen <- pollen_plot %>%
  arrange(Site, Date) %>%
  group_by(Site) %>%
  mutate(
    TreesReached = row_number(),
    TotalTrees = n(),
    CumProp = TreesReached / TotalTrees
  )

ggplot(
  cum_pollen,
  aes(
    x = Date,
    y = CumProp * 100,
    colour = Site
  )
) +
  geom_step(linewidth = 1.2) +
  geom_point(size = 2) +
  scale_y_continuous(
    name = "% trees at peak pollen release",
    limits = c(0, 100)
  ) +
  scale_x_date(
    date_labels = "%d %b",
    date_breaks = "3 days"
  ) +
  labs(
    x = "Date",
    colour = "Site"
  ) +
  theme_bw() +
  theme(
    text = element_text(size = 14)
  )

