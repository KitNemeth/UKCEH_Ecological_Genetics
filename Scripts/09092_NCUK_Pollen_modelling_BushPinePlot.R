# =========================
# LIBRARIES
# =========================
library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(lubridate)
library(terra)

# =========================
# LOAD PHENOLOGY DATA
# =========================
High_intensity_Pine <- read_excel(
  "C:/Users/krinem/OneDrive - UKCEH/Projects/09092_NCUK_Pollen_modelling/High intensity Pine - Bush only.xlsx",
  col_types = "text"
)

# =========================
# CLEAN DATES + VARIABLES
# =========================
df_clean <- High_intensity_Pine %>%
  mutate(
    CreationDate_chr = trimws(as.character(CreationDate)),
    
    dt_ampm = suppressWarnings(
      as.POSIXct(CreationDate_chr, format = "%m/%d/%Y %I:%M:%S %p", tz = "Europe/London")
    ),
    
    dt_24h = suppressWarnings(
      as.POSIXct(CreationDate_chr, format = "%m/%d/%Y %H:%M", tz = "Europe/London")
    ),
    
    dt_excel = if_else(
      grepl("^\\d+\\.?\\d*$", CreationDate_chr),
      as.POSIXct(as.numeric(CreationDate_chr) * 86400,
                 origin = "1899-12-30", tz = "Europe/London"),
      as.POSIXct(NA, tz = "Europe/London")
    ),
    
    CreationDate = as.Date(coalesce(dt_ampm, dt_24h, dt_excel)),
    
    `Male cone stage`   = readr::parse_number(`Male cone stage`),
    `Female cone stage` = readr::parse_number(`Female cone stage`),
    `Budburst stage`    = readr::parse_number(`Budburst stage`)
  ) %>%
  select(-CreationDate_chr, -dt_ampm, -dt_24h, -dt_excel)

# =========================
# FIX KNOWN BAD DATES
# =========================
df_clean <- df_clean %>%
  mutate(
    CreationDate = case_when(
      CreationDate == as.Date("2026-06-04") ~ as.Date("2026-04-06"),
      CreationDate == as.Date("2026-02-04") ~ as.Date("2026-04-02"),
      CreationDate == as.Date("2026-09-04") ~ as.Date("2026-04-09"),
      CreationDate == as.Date("2026-10-04") ~ as.Date("2026-04-10"),
      CreationDate == as.Date("2026-11-05") ~ as.Date("2026-05-11"),
      CreationDate == as.Date("2026-12-04") ~ as.Date("2026-04-12"),
      CreationDate == as.Date("2026-12-05") ~ as.Date("2026-05-12"),
      TRUE ~ CreationDate
    )
  )

# =========================
# WEEKLY PHENOLOGY
# =========================
avg_scores <- df_clean %>%
  mutate(
    week = floor_date(CreationDate, "week")
  ) %>%
  group_by(week) %>%
  summarise(
    n = n(),
    male_mean = mean(`Male cone stage`, na.rm = TRUE),
    female_mean = mean(`Female cone stage`, na.rm = TRUE),
    budburst_mean = mean(`Budburst stage`, na.rm = TRUE),
    .groups = "drop"
  )

avg_long <- avg_scores %>%
  pivot_longer(
    cols = c(male_mean, female_mean, budburst_mean),
    names_to = "stage",
    values_to = "mean_value"
  )

# =========================
# LOAD GDD DATA (ERA5)
# =========================
gdd <- rast("C:/Users/krinem/OneDrive - UKCEH/Projects/09092_NCUK_Pollen_modelling/gdd_uk_2026_Jan01_May27.nc")

# Site location
site <- data.frame(
  x = -3.206546337184645,
  y = 55.86125837087173
)

site_vect <- vect(site, geom = c("x", "y"), crs = "EPSG:4326")

# Extract GDD
site_vals <- terra::extract(gdd, site_vect)[, -1]

gdd_ts <- data.frame(
  date = as.Date(time(gdd)),
  gdd_daily = as.numeric(site_vals[1, ])
)

gdd_ts <- gdd_ts %>%
  arrange(date) %>%
  mutate(gdd_cum = cumsum(gdd_daily))

# =========================
# WEEKLY GDD (FIXED)
# =========================
gdd_weekly <- gdd_ts %>%
  arrange(date) %>%
  mutate(week = floor_date(date, "week")) %>%
  group_by(week) %>%
  summarise(
    gdd_cum = dplyr::last(gdd_cum),
    .groups = "drop"
  )

# =========================
# SCALE GDD TO PHENOLOGY
# =========================
range_pheno <- range(avg_long$mean_value, na.rm = TRUE)
range_gdd   <- range(gdd_weekly$gdd_cum, na.rm = TRUE)

ph_min <- range_pheno[1]
ph_max <- range_pheno[2]

gdd_min <- range_gdd[1]
gdd_max <- range_gdd[2]

gdd_weekly <- gdd_weekly %>%
  mutate(
    gdd_scaled = (gdd_cum - gdd_min) /
      (gdd_max - gdd_min) *
      (ph_max - ph_min) + ph_min,
    
    # Prevent dropping below phenology baseline
    gdd_scaled = pmax(gdd_scaled, ph_min)
  )

# =========================
# FINAL PLOT ✅
# =========================
# define phenology window
pheno_start <- min(avg_scores$week, na.rm = TRUE)
pheno_end   <- max(avg_scores$week, na.rm = TRUE)

ggplot() +
  
  geom_area(
    data = gdd_weekly,
    aes(x = week, y = gdd_scaled),
    fill = "grey80",
    alpha = 0.5
  ) +
  
  geom_line(
    data = avg_long,
    aes(x = week, y = mean_value, colour = stage),
    linewidth = 1
  ) +
  
  geom_point(
    data = avg_long,
    aes(x = week, y = mean_value, colour = stage),
    size = 2
  ) +
  
  scale_y_continuous(
    name = "Phenology score",
    sec.axis = sec_axis(
      ~ (. - ph_min) / (ph_max - ph_min) * (gdd_max - gdd_min) + gdd_min,
      name = "Cumulative GDD"
    )
  ) +
  
  coord_cartesian(
    xlim = c(pheno_start, pheno_end),
    ylim = c(ph_min, ph_max)
  ) +
  
  scale_colour_brewer(palette = "Dark2") +
  
  theme_minimal() +
  
  labs(
    x = "Week",
    colour = "Stage",
    title = "Phenology vs Growing Degree Days"
  )