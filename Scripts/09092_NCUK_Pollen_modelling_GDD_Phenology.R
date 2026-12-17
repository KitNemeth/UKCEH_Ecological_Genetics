library(readxl)
library(dplyr)
library(lubridate)
library(tidyr)

library(dplyr)
library(lubridate)

High_intensity_Bush_Oak <- read_excel("C:/Users/krinem/OneDrive - UKCEH/Projects/09092_NCUK_Pollen_modelling/High intensity Bush Oak.xlsx")
head(High_intensity_Bush_Oak)

df_clean <- High_intensity_Pine %>%
  mutate(
    CreationDate_num = suppressWarnings(as.numeric(CreationDate)),
    
    # Parse as US first (correct for your data)
    CreationDate = suppressWarnings(mdy_hms(CreationDate, truncated = 3)),
    
    # Excel fallback
    CreationDate = coalesce(
      CreationDate,
      as.POSIXct(CreationDate_num * 86400, origin = "1899-12-30")
    ),
    
    CreationDate = as.Date(CreationDate),
    
    # ✅ smarter correction: only fix IF outside expected range
    CreationDate = if_else(
      CreationDate < as.Date("2026-03-01") |
        CreationDate > as.Date("2026-06-01"),
      as.Date(dmy(CreationDate)),   # reinterpret only suspicious ones
      CreationDate
    ),
    
    `Male cone stage`   = readr::parse_number(`Male cone stage`),
    `Female cone stage` = readr::parse_number(`Female cone stage`),
    `Budburst stage`    = readr::parse_number(`Budburst stage`)
  ) %>%
  select(-CreationDate_num)



avg_scores <- df_clean %>%
  group_by(CreationDate) %>%
  summarise(
    male_mean = mean(`Male flower stage`, na.rm = TRUE),
    female_mean = mean(`Female flower stage`, na.rm = TRUE),
    budburst_mean = mean(`Budburst stage`, na.rm = TRUE),
    .groups = "drop"
  )


avg_long <- avg_scores %>%
  pivot_longer(
    cols = c(male_mean, female_mean, budburst_mean),
    names_to = "stage",
    values_to = "mean_value"
  )

library(ggplot2)

ggplot(avg_long, aes(x = CreationDate, y = mean_value, colour = stage)) +
  geom_line(size = 1) +
  geom_point() +
  labs(
    x = "Date",
    y = "Average Score",
    colour = "Stage",
    title = "Phenology Scores Over Time"
  ) +
  theme_minimal()

install.packages("terra")
library(terra)
install.packages(c("terra", "ggplot2", "gganimate", "gifski"))
library(terra)
library(ggplot2)
library(gganimate)

gdd <- rast("C:/Users/krinem/OneDrive - UKCEH/Projects/09092_NCUK_Pollen_modelling/gdd_uk_2026_Jan01_May19.nc")

library(rnaturalearth)

land <- rnaturalearth::ne_download(scale = 10, type = "land", category = "physical")
land <- terra::vect(land)

gdd <- terra::mask(gdd, land)

df <- as.data.frame(gdd, xy = TRUE, long = TRUE)

library(tidyr)
library(dplyr)

df_long <- df %>%
  pivot_longer(
    cols = starts_with("gdd_"),
    names_to = "layer",
    values_to = "gdd"
  )

df_long$layer_id <- as.integer(gsub("gdd_", "", df_long$layer))

df_long$time <- time(gdd)[df_long$layer_id]

df_long <- df_long %>%
  arrange(layer_id) %>%
  group_by(x, y) %>%
  mutate(gdd_cum = cumsum(gdd)) %>%
  ungroup()

library(ggplot2)
library(gganimate)

p <- ggplot(df_long) +
  geom_raster(aes(x = x, y = y, fill = gdd_cum)) +
  coord_fixed() +
  scale_fill_viridis_c(na.value = "transparent") +
  labs(
    title = "UK GDD: {frame_time}",
    fill = "GDD"
  ) +
  transition_time(time)

animate(p, fps = 10, renderer = gifski_renderer("UK_GDD.gif"))

site_gdd_long <- site_gdd_long %>%
  rename(CreationDate = time)

site <- vect(data.frame(
  x = -3.206546,
  y = 55.861258
), geom = c("x", "y"), crs = "EPSG:4326")
site_gdd <- terra::extract(gdd, site)

library(tidyr)
library(dplyr)

High_intensity_Bush_Oak <- read_excel(
  "C:/Users/krinem/OneDrive - UKCEH/Projects/09092_NCUK_Pollen_modelling/High intensity Bush Oak.xlsx"
)

df_clean <- High_intensity_Bush_Oak %>%
  mutate(
    CreationDate_num = suppressWarnings(as.numeric(CreationDate)),
    
    CreationDate = suppressWarnings(mdy_hms(CreationDate)),
    
    CreationDate = coalesce(
      CreationDate,
      as.POSIXct(CreationDate_num * 86400, origin = "1899-12-30")
    ),
    
    CreationDate = as.Date(CreationDate),
    
    CreationDate = if_else(
      month(CreationDate) > 6,
      as.Date(dmy(CreationDate)),
      CreationDate
    ),
    
    `Male flower stage` = as.numeric(`Male flower stage`),
    `Female flower stage` = as.numeric(`Female flower stage`)
  ) %>%
  select(-CreationDate_num)

avg_scores <- df_clean %>%
  group_by(CreationDate) %>%
  summarise(
    male_mean = mean(`Male flower stage`, na.rm = TRUE),
    female_mean = mean(`Female flower stage`, na.rm = TRUE),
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
# 2. LOAD GDD RASTER
# =========================

gdd <- rast("C:/Users/krinem/OneDrive - UKCEH/Projects/09092_NCUK_Pollen_modelling/gdd_uk_2026_Jan01_May19.nc")

gdd_cum <- cumsum(gdd)

site <- data.frame(
  x = -3.206546337184645,
  y = 55.86125837087173
)

site_vect <- vect(site, geom = c("x", "y"), crs = "EPSG:4326")

site_vals <- terra::extract(gdd, site_vect)
site_vals <- site_vals[, -1]

gdd_ts <- data.frame(
  date = as.Date(time(gdd)),
  gdd_daily = as.numeric(site_vals[1, ])
)

gdd_ts <- gdd_ts %>%
  arrange(date) %>%
  mutate(gdd_cum = cumsum(gdd_daily))

head(gdd_ts)

start_date <- min(avg_scores$CreationDate, na.rm = TRUE)
end_date   <- max(avg_scores$CreationDate, na.rm = TRUE)

gdd_ts_plot <- gdd_ts %>%
  filter(date >= start_date, date <= end_date)

gdd_ts_plot <- gdd_ts_plot %>%
  mutate(gdd_scaled = gdd_cum / max(gdd_cum, na.rm = TRUE))

avg_long <- avg_scores %>%
  pivot_longer(
    cols = c(male_mean, female_mean, budburst_mean),
    names_to = "stage",
    values_to = "mean_value"
  )

range_pheno <- range(avg_long$mean_value, na.rm = TRUE)
range_gdd   <- range(gdd_ts_plot$gdd_cum, na.rm = TRUE)

gdd_ts_plot <- gdd_ts_plot %>%
  mutate(gdd_scaled2 = (gdd_cum - range_gdd[1]) /
           (range_gdd[2] - range_gdd[1]) *
           (range_pheno[2] - range_pheno[1]) +
           range_pheno[1])
gdd_min <- min(gdd_ts_plot$gdd_cum)
gdd_max <- max(gdd_ts_plot$gdd_cum)

ph_min <- min(avg_long$mean_value)
ph_max <- max(avg_long$mean_value)

gdd_ts_plot <- gdd_ts_plot %>%
  mutate(
    gdd_scaled2 = (gdd_cum - gdd_min) /
      (gdd_max - gdd_min) *
      (ph_max - ph_min) + ph_min
  )

ggplot() +
  
  geom_line(
    data = avg_long,
    aes(x = CreationDate, y = mean_value, colour = stage),
    linewidth = 1
  ) +
  
  geom_line(
    data = gdd_ts_plot,
    aes(x = date, y = gdd_scaled2),
    colour = "red",
    linewidth = 1
  ) +
  
  scale_y_continuous(
    name = "Phenology score",
    sec.axis = sec_axis(
      ~ (. - ph_min) / (ph_max - ph_min) * (gdd_max - gdd_min) + gdd_min,
      name = "Cumulative GDD"
    )
  ) +
  
  theme_minimal() +
  
  labs(
    x = "Date",
    colour = "Stage",
    title = "Phenology vs Growing Degree Days"
  )
