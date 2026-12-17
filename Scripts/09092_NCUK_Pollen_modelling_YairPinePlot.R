library(readxl)

raw <- read_excel(
  "P:/09092_NCUK_Pollen_modelling/Workfiles/Yair_Phenology_2026.xlsx",
  sheet = "data",
  skip = 2,
  col_names = FALSE
)

header1_filled <- tidyr::fill(
  as.data.frame(t(header1)),  # transpose to fill down
  everything()
)

header1_filled <- t(header1_filled)
header1 <- raw[1, ]  # date IDs (Excel serials like 46120)
header2 <- raw[2, ]  # sub-headings (Female, Male, etc.)
dates <- as.Date(as.numeric(header1_filled), origin = "1899-12-30")

library(tidyr)

# --- Step 1: extract headers ---
header1 <- raw[1, ]
header2 <- raw[2, ]

# --- Step 2: fill merged cells properly ---
library(tidyr)

header1_filled <- as.vector(tidyr::fill(
  data.frame(x = unlist(header1)),
  x
)$x)

# --- Step 3: clean vectors ---
h1 <- as.character(header1_filled)
h2 <- as.character(unlist(header2))

# --- Step 4: detect date columns safely ---
num_vals <- suppressWarnings(as.numeric(h1))

is_date_col <- !is.na(num_vals)

# --- Step 5: convert to Date ---
dates <- as.Date(num_vals, origin = "1899-12-30")

# --- Step 6: build names safely ---
new_names <- h2

valid_dates <- is_date_col & !is.na(dates)

new_names[valid_dates] <- paste0(
  format(dates[valid_dates], "%Y-%m-%d"),
  "_",
  h2[valid_dates]
)

# --- Step 7: apply ---
Yair_Phenology_2026 <- raw[-c(1, 2), ]
names(Yair_Phenology_2026) <- new_names

library(dplyr)
library(tidyr)

long <- Yair_Phenology_2026 %>%
  pivot_longer(
    cols = matches("^\\d{4}-"),   # all date columns
    names_to = c("date", "trait"),
    names_sep = "_",
    values_to = "value"
  ) %>%
  mutate(
    date = as.Date(date),
    value = as.numeric(value)
  )

summary_data <- long %>%
  group_by(date, trait) %>%
  summarise(
    mean_value = mean(value, na.rm = TRUE),
    .groups = "drop"
  )

library(ggplot2)

ggplot(summary_data, aes(x = date, y = mean_value, colour = trait)) +
  geom_line(size = 1) +
  geom_point() +
  labs(
    x = "Date",
    y = "Mean score",
    colour = "Trait",
    title = "Phenology progression - Yair 2026"
  ) +
  theme_minimal()

install.packages("terra")
library(terra)
install.packages(c("terra", "ggplot2", "gganimate", "gifski"))
library(terra)
library(ggplot2)
library(gganimate)

gdd <- rast("C:/Users/krinem/OneDrive - UKCEH/Projects/09092_NCUK_Pollen_modelling/gdd_uk_2026_Jan01_May27.nc")

library(rnaturalearth)

land <- rnaturalearth::ne_download(scale = 10, type = "land", category = "physical")
land <- terra::vect(land)

gdd <- terra::mask(gdd, land)

df <- as.data.frame(gdd, xy = TRUE, long = TRUE)

library(tidyr)
library(dplyr)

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

# Date alignment
start_date <- min(summary_data$date, na.rm = TRUE)
end_date   <- max(summary_data$date, na.rm = TRUE)

gdd_ts_plot <- gdd_ts %>%
  filter(date >= start_date, date <= end_date)

# Scaling ranges
range_pheno <- range(summary_data$mean_value, na.rm = TRUE)
range_gdd   <- range(gdd_ts_plot$gdd_cum, na.rm = TRUE)

gdd_min <- range_gdd[1]
gdd_max <- range_gdd[2]

ph_min <- range_pheno[1]
ph_max <- range_pheno[2]

gdd_ts_plot <- gdd_ts_plot %>%
  mutate(
    gdd_scaled2 = (gdd_cum - gdd_min) /
      (gdd_max - gdd_min) *
      (ph_max - ph_min) + ph_min
  )

# Plot
ggplot() +
  
  # 🔹 GDD as grey background area
  geom_area(
    data = gdd_ts_plot,
    aes(x = date, y = gdd_scaled2),
    fill = "grey70",
    alpha = 0.5
  ) +
  
  # 🔹 Phenology lines
  geom_line(
    data = summary_data,
    aes(x = date, y = mean_value, colour = trait),
    linewidth = 1
  ) +
  
  # Optional: points
  geom_point(
    data = summary_data,
    aes(x = date, y = mean_value, colour = trait),
    size = 2
  ) +
  
  scale_y_continuous(
    name = "Phenology score",
    sec.axis = sec_axis(
      ~ (. - ph_min) / (ph_max - ph_min) * (gdd_max - gdd_min) + gdd_min,
      name = "Cumulative GDD"
    )
  ) +
  coord_cartesian(ylim = c(ph_min, ph_max)) +
  
  scale_colour_brewer(palette = "Dark2") +
  
  theme_minimal() +
  
  labs(
    x = "Date",
    colour = "Trait",
    title = "Phenology vs Growing Degree Days"
  )
