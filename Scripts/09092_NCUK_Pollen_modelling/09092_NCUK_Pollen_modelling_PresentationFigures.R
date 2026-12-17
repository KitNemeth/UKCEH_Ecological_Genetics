library(tidyverse)
library(lubridate)

library(tidyverse)
library(readxl)
library(lubridate)

#=====================================================
# READ SURVEY123 HIGH-INTENSITY DATA
#=====================================================

survey123 <- read_csv(
  "P:/09092_NCUK_Pollen_modelling/Workfiles/Survey123 data/High Intensity/10_08_2026/scots_pine_pinus_sylvestris_1.csv"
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

# fill missing dates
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
  )

yair_pine <- yair_pine %>%
  mutate(
    x = -2.8929359,
    y = 55.603724,
    location_1_text = "Yair",
    Source = "Yair"
  )

#=====================================================
# MERGE YAIR + SURVEY123
#=====================================================

phenology <- bind_rows(
  
  survey123 %>%
    filter(
      !str_detect(`Tree ID`, regex("test", ignore_case = TRUE))
    ) %>%
    transmute(
      Source = "Survey123",
      TreeID = case_when(
        str_detect(str_trim(as.character(`Tree ID`)), "^[0-9]+$") ~
          paste("Sentinal Pine", str_trim(`Tree ID`)),
        TRUE ~ as.character(`Tree ID`)
      ),
      ParentGlobalID,
      Date,
      Longitude = x,
      Latitude = y,
      FemaleStage = str_extract(`Female cone stage`, "^[0-9]"),
      MaleStage   = str_extract(`Male cone stage`, "^[0-9]"),
      BudStage    = str_extract(`Budburst stage`, "^[0-9]")
    ),
  
  yair_pine %>%
    transmute(
      Source = "Yair",
      TreeID = `Tree ID`,
      Date,
      Longitude = -2.90,
      Latitude = 55.62,
      FemaleStage = as.character(`Female cone stage`),
      MaleStage   = as.character(`Male cone stage`),
      BudStage    = as.character(`Budburst stage`)
    )
)

phenology <- phenology %>%
  mutate(
    TreeID_clean = TreeID %>%
      str_to_upper() %>%
      str_replace_all("[[:space:]_-]+", "") %>%
      str_replace_all("SENTINAL", "SENTINEL") %>%
      str_replace("^SCOTSPINE", "SENTINELPINE")
  )

#=====================================================
# SAVE MERGED PHENOLOGY DATA
#=====================================================

write_csv(
  phenology,
  "P:/09092_NCUK_Pollen_modelling/Workfiles/Merged_Pine_Phenology_2026.csv"
)


#=====================================================
# PINE BUD PHENOLOGY
#=====================================================

bud_dates <- phenology %>%
  mutate(
    Stage = case_when(
      str_detect(`Budburst stage`, "^2") |
        `Budburst stage` == "2" ~
        "Bud swelling",
      
      str_detect(`Budburst stage`, "^3") |
        `Budburst stage` == "3" ~
        "Needles emerging",
      
      str_detect(`Budburst stage`, "^4") |
        `Budburst stage` == "4" ~
        "Needles fully expanded",
      
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(Stage)) %>%
  group_by(`Tree ID`, Stage) %>%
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

bud_plot <- ggplot(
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
# SAVE
#=====================================================

ggsave(
  "P:/09092_NCUK_Pollen_modelling/Workfiles/Figures/Pine_budburst_with_Yair.png",
  bud_plot,
  width = 10,
  height = 5,
  dpi = 600,
  bg = "white"
)

#=====================================================
# PINE REPRODUCTIVE PHENOLOGY
#=====================================================

repro_dates <- phenology %>%
  mutate(
    Event = case_when(
      
      # Male stages
      str_detect(`Male cone stage`, "^2") |
        `Male cone stage` == "2" ~
        "Male cones visible",
      
      str_detect(`Male cone stage`, "^3") |
        `Male cone stage` == "3" ~
        "Pollen shedding",
      
      str_detect(`Male cone stage`, "^4") |
        `Male cone stage` == "4" ~
        "Pollen shedding finished",
      
      # Female stages
      str_detect(`Female cone stage`, "^2") |
        `Female cone stage` == "2" ~
        "Female cones visible",
      
      str_detect(`Female cone stage`, "^3") |
        `Female cone stage` == "3" ~
        "Female cones receptive",
      
      str_detect(`Female cone stage`, "^4") |
        `Female cone stage` == "4" ~
        "Female cone scales closed",
      
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(Event)) %>%
  group_by(`Tree ID`, Event) %>%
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

repro_plot <- ggplot(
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
      "Female cones receptive" = "#756bb1"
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

ggsave(
  "P:/09092_NCUK_Pollen_modelling/Workfiles/Figures/Pine_reproductive_with_Yair.png",
  repro_plot,
  width = 10,
  height = 5,
  dpi = 600,
  bg = "white"
)

phenology <- read_csv("P:/09092_NCUK_Pollen_modelling/Workfiles/Survey123 data/High Intensity/05_06_2026/scots_pine_pinus_sylvestris_1.csv")

phenology <- phenology %>%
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

bud_dates <- phenology %>%
  mutate(
    Stage = case_when(
      str_detect(`Budburst stage`, "^2") ~ "Bud swelling",
      str_detect(`Budburst stage`, "^3") ~ "Needles emerging",
      str_detect(`Budburst stage`, "^4") ~ "Needles fully expanded",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(Stage)) %>%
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

bud_plot <- ggplot(
  bud_dates,
  aes(
    x = Date,
    y = Stage,
    fill = Stage
  )
) +
  geom_boxplot(width = 0.6,
               outlier.shape = NA,
               alpha = 0.8) +
  geom_jitter(
    width = 0,
    height = 0.15,
    size = 2,
    alpha = 0.6
  ) +
  scale_fill_manual(
    values = c(
      "Bud swelling" = "#9ecae1",
      "Needles emerging" = "#31a354"
    )
  ) +
  labs(
    title = "Timing of Scots pine bud development",
    x = NULL,
    y = NULL
  ) +
  theme_classic(base_size = 16) +
  theme(legend.position = "none")

repro_dates <- phenology %>%
  mutate(
    Event = case_when(
      
      str_detect(`Male cone stage`, "^2") ~
        "Male cones visible",
      
      str_detect(`Male cone stage`, "^3") ~
        "Pollen shedding",
      
      str_detect(`Female cone stage`, "^3") ~
        "Female cones open",
      
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(Event)) %>%
  group_by(`Tree ID`, Event) %>%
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
        "Female cones open"
      )
    )
  )

repro_plot <- ggplot(repro_dates,
       aes(x = FirstDate,
           y = Event,
           fill = Event)) +
  geom_boxplot(
    width = 0.6,
    outlier.shape = NA,
    alpha = 0.8
  ) +
  geom_jitter(
    width = 0,
    height = 0.15,
    size = 2,
    alpha = 0.5
  ) +
  scale_fill_manual(
    values = c(
      "Male cones visible" = "#fdbb84",
      "Pollen shedding" = "#e34a33",
      "Female cones open" = "#756bb1"
    )
  ) +
  labs(
    title = "Timing of Scots pine reproductive development",
    x = NULL,
    y = NULL
  ) +
  theme_classic(base_size = 16) +
  theme(legend.position = "none")

stat_summary(fun = median,
             geom = "point",
             size = 4)

stat_summary(
  fun.min = min,
  fun.max = max,
  geom = "errorbarh",
  height = 0.2
)



ggsave(
  "P:/09092_NCUK_Pollen_modelling/Workfiles/Figures/Budburst_phenology.svg",
  plot = bud_plot,
  width = 10,
  height = 5,
  device = svglite::svglite
)

ggsave(
  "P:/09092_NCUK_Pollen_modelling/Workfiles/Figures/Reproductive_phenology.svg",
  plot = repro_plot,
  width = 10,
  height = 5,
  device = svglite::svglite
)

library(tidyverse)
library(lubridate)
library(svglite)

#----------------------------------
# Read data
#----------------------------------

oak <- read_csv(
  "P:/09092_NCUK_Pollen_modelling/Workfiles/Survey123 data/High Intensity/10_08_2026/oak_species_quercus_sp_2.csv"
)

#----------------------------------
# Remove birch and test records
#----------------------------------
excluded_ids <- c(
  "78347e87-f387-440c-b247-2b272b5c90c6",
  "39ad0389-ea60-45c7-9555-3db2a36daa31",
  "3ab1aa03-0cff-4688-a7f2-d9bd643ea2ce",
  "9d4d986d-cad9-420f-b3e8-72b1dbaf4a00",
  "76f8d6df-dca0-4095-915a-88a913e6d49f",
  "ef2c6003-82e5-41c2-9cfb-0c5ce9e02351",
  "b48c58ea-00aa-44a2-a0b6-a07db7f5f338",
  "49a375c7-2bd5-4795-b6ec-837339f431a1",
  "8f26749e-b356-46c2-a1d8-455283d9b97a",
  "6700489b-b785-4c1f-a8e4-8dbddbd21430",
  "f9a3c4e6-517f-401f-a454-6150632d725c"
)

oak <- oak %>%
  filter(
    !str_detect(`Tree ID`, regex("birch", ignore_case = TRUE)),
    !str_detect(`Tree ID`, regex("test", ignore_case = TRUE)),
    !GlobalID %in% excluded_ids
  )

#----------------------------------
# Parse dates
#----------------------------------

oak <- oak %>%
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

#==================================
# BUD PHENOLOGY
#==================================

bud_dates <- oak %>%
  mutate(
    Stage = case_when(
      str_detect(`Budburst stage`, "^2") ~ "Budburst",
      str_detect(`Budburst stage`, "^3") ~ "Leaves visible",
      str_detect(`Budburst stage`, "^4") ~ "Leaves expanded",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(Stage)) %>%
  group_by(`Tree ID`, Stage) %>%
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

bud_plot <- ggplot(
  bud_dates,
  aes(
    x = FirstDate,
    y = Stage,
    fill = Stage
  )
) +
  geom_boxplot(
    width = 0.6,
    outlier.shape = NA,
    alpha = 0.85
  ) +
  geom_jitter(
    width = 0,
    height = 0.15,
    size = 2,
    alpha = 0.5
  ) +
  scale_fill_manual(
    values = c(
      "Budburst" = "#a1d99b",
      "Leaves visible" = "#41ab5d",
      "Leaves expanded" = "#005a32"
    )
  ) +
  labs(
    title = "Timing of oak spring development",
    x = NULL,
    y = NULL
  ) +
  theme_classic(base_size = 16) +
  theme(
    legend.position = "none"
  )

#==================================
# REPRODUCTIVE PHENOLOGY
#==================================

repro_dates <- oak %>%
  mutate(
    Event = case_when(
      
      str_detect(`Male flower stage`, "^2") ~
        "Catkins emerging",
      
      str_detect(`Male flower stage`, "^3") ~
        "Catkins expanded",
      
      str_detect(`Male flower stage`, "^4") ~
        "Peak flowering",
      
      str_detect(`Male flower stage`, "^5") ~
        "Flowering finished",
      
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(Event)) %>%
  group_by(`Tree ID`, Event) %>%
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

repro_plot <- ggplot(
  repro_dates,
  aes(
    x = FirstDate,
    y = Event,
    fill = Event
  )
) +
  geom_boxplot(
    width = 0.6,
    outlier.shape = NA,
    alpha = 0.85
  ) +
  geom_jitter(
    width = 0,
    height = 0.15,
    size = 2,
    alpha = 0.5
  ) +
  scale_fill_manual(
    values = c(
      "Catkins emerging" = "#fdd0a2",
      "Catkins expanded" = "#fdae6b",
      "Peak flowering" = "#e6550d",
      "Flowering finished" = "#7f2704"
    )
  ) +
  labs(
    title = "Timing of oak reproductive development",
    x = NULL,
    y = NULL
  ) +
  theme_classic(base_size = 16) +
  theme(
    legend.position = "none"
  )

#==================================
# SAVE FIGURES
#==================================

ggsave(
  "P:/09092_NCUK_Pollen_modelling/Workfiles/Figures/Oak_budburst_phenology.svg",
  bud_plot,
  width = 10,
  height = 5,
  device = svglite
)

ggsave(
  "P:/09092_NCUK_Pollen_modelling/Workfiles/Figures/Oak_reproductive_phenology.svg",
  repro_plot,
  width = 10,
  height = 5,
  device = svglite
)

ggsave(
  "P:/09092_NCUK_Pollen_modelling/Workfiles/Figures/Oak_budburst_phenology.png",
  bud_plot,
  width = 10,
  height = 5,
  dpi = 600,
  bg = "white"
)

ggsave(
  "P:/09092_NCUK_Pollen_modelling/Workfiles/Figures/Oak_reproductive_phenology.png",
  repro_plot,
  width = 10,
  height = 5,
  dpi = 600,
  bg = "white"
)

library(leaflet)
library(htmlwidgets)
library(webshot2)

sites <- data.frame(
  Site = c("Yair", "Bush Estate", "Kendal"),
  lon = c(-2.90, -3.21, -2.75),
  lat = c(55.62, 55.86, 54.33)
)

m <- leaflet(sites) %>%
  addProviderTiles(providers$CartoDB.Positron) %>%
  
  addCircleMarkers(
    lng = ~lon,
    lat = ~lat,
    radius = 8,
    color = "red",
    fillColor = "red",
    fillOpacity = 1,
    weight = 2
  ) %>%
  
  addLabelOnlyMarkers(
    lng = ~lon,
    lat = ~lat,
    label = ~Site,
    labelOptions = labelOptions(
      noHide = TRUE,
      direction = "right",
      offset = c(10, 0),
      textOnly = TRUE,
      style = list(
        "font-size" = "25px",
        "font-weight" = "bold"
      )
    )
  ) %>%
  
  fitBounds(
    lng1 = -3.8,
    lat1 = 54.0,
    lng2 = -2.2,
    lat2 = 56.2
  )

saveWidget(
  m,
  "P:/09092_NCUK_Pollen_modelling/Workfiles/Figures/UK_high_intensity_sites.html",
  selfcontained = TRUE
)

webshot(
  "P:/09092_NCUK_Pollen_modelling/Workfiles/Figures/UK_high_intensity_sites.html",
  "P:/09092_NCUK_Pollen_modelling/Workfiles/Figures/UK_high_intensity_sites.png",
  vwidth = 1400,
  vheight = 1000,
  zoom = 3
)

library(readr)
library(dplyr)
library(stringr)
library(sf)
library(leaflet)
library(htmltools)
library(htmlwidgets)
library(webshot2)

# Read data
dat <- read_csv(
  "P:/09092_NCUK_Pollen_modelling/Workfiles/Survey123 data/Transect Pollen Phenology Form/05_06_2026/survey_0.csv",
  show_col_types = FALSE
)

# Remove test/birch records
dat <- dat %>%
  filter(
    !grepl("test", coalesce(Site, ""), ignore.case = TRUE),
    !grepl("test", coalesce(`Location name`, ""), ignore.case = TRUE),
    !grepl("birch", coalesce(`Location name`, ""), ignore.case = TRUE)
  )


# Species classification
dat <- dat %>%
  mutate(
    sp = tolower(
      paste(
        coalesce(Species, ""),
        coalesce(Other, "")
      )
    ),
    
    Type = case_when(
      grepl("pine", sp) & grepl("oak", sp) ~ "Both",
      grepl("pine", sp) ~ "Pine",
      grepl("oak", sp) ~ "Oak",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(Type))

# Keep coordinates before converting to sf
pts <- dat %>%
  mutate(
    lon = x,
    lat = y
  ) %>%
  st_as_sf(
    coords = c("x", "y"),
    crs = 4326
  )

# British National Grid (metres)
pts_m <- st_transform(pts, 27700)

# Distance matrix
d <- st_distance(pts_m)

# Merge points within 5 km
hc <- hclust(as.dist(d), method = "single")
pts$cluster <- cutree(hc, h = 5000)

# Create merged sites
sites <- pts %>%
  st_drop_geometry() %>%
  group_by(cluster) %>%
  summarise(
    lon = mean(lon),
    lat = mean(lat),
    
    Type = case_when(
      any(Type == "Both") ~ "Both",
      any(Type == "Pine") & any(Type == "Oak") ~ "Both",
      any(Type == "Pine") ~ "Pine",
      TRUE ~ "Oak"
    ),
    
    .groups = "drop"
  )

# Colours
sites <- sites %>%
  mutate(
    colour = case_when(
      Type == "Pine" ~ "darkgreen",
      Type == "Oak" ~ "saddlebrown",
      Type == "Both" ~ "purple"
    )
  )

print(table(sites$Type))

# Map
m <- leaflet(sites) %>%
  addProviderTiles(providers$CartoDB.Positron) %>%
  
  addCircleMarkers(
    lng = ~lon,
    lat = ~lat,
    radius = 9,
    color = ~colour,
    fillColor = ~colour,
    fillOpacity = 1,
    stroke = FALSE
  ) %>%
  
  fitBounds(
    lng1 = min(sites$lon) - 0.15,
    lat1 = min(sites$lat) - 0.10,
    lng2 = max(sites$lon) + 0.01,
    lat2 = max(sites$lat) + 0.05
  ) %>%
  
  addControl(
    html = htmltools::HTML("
      <div style='
        background:white;
        padding:14px;
        width:420px;
        border:2px solid black;
        border-radius:6px;
        font-family:Arial;
      '>

      <div style='font-size:34px;font-weight:bold;margin-bottom:8px;'>
        Survey Sites
      </div>

      <div style='font-size:28px;line-height:1.2;'>

        <span style='color:darkgreen;font-size:42px;'>●</span>
        Scots pine<br>

        <span style='color:saddlebrown;font-size:42px;'>●</span>
        Oak<br>

        <span style='color:purple;font-size:42px;'>●</span>
        Both

      </div>

      </div>
    "),
    position = "bottomright"
  )

m


saveWidget(
  m,
  "P:/09092_NCUK_Pollen_modelling/Workfiles/Figures/Transect_sites.html",
  selfcontained = TRUE
)

webshot(
  "P:/09092_NCUK_Pollen_modelling/Workfiles/Figures/Transect_sites.html",
  "P:/09092_NCUK_Pollen_modelling/Workfiles/Figures/Transect_sites.png",
  vwidth = 1800,
  vheight = 1400,
  zoom = 3,
  delay = 5
)

library(tidyverse)
library(lubridate)
library(svglite)

oak <- read_csv(
  "P:/09092_NCUK_Pollen_modelling/Workfiles/Survey123 data/Transect Pollen Phenology Form/05_06_2026/oak_species_quercus_sp_2.csv"
)

oak <- oak %>%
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

bud_dates <- oak %>%
  mutate(
    Stage = case_when(
      str_detect(`Budburst stage`, "^2") ~ "Budburst",
      str_detect(`Budburst stage`, "^3") ~ "Leaves visible",
      str_detect(`Budburst stage`, "^4") ~ "Leaves expanded",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(Stage)) %>%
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

bud_plot <- ggplot(
  bud_dates,
  aes(
    x = Date,
    y = Stage,
    fill = Stage
  )
) +
  geom_boxplot(
    width = 0.6,
    outlier.shape = NA,
    alpha = 0.85
  ) +
  geom_jitter(
    width = 0,
    height = 0.15,
    size = 1.5,
    alpha = 0.3
  ) +
  scale_fill_manual(
    values = c(
      "Budburst" = "#a1d99b",
      "Leaves visible" = "#41ab5d",
      "Leaves expanded" = "#005a32"
    )
  ) +
  labs(
    title = "Timing of oak spring development",
    x = NULL,
    y = NULL
  ) +
  theme_classic(base_size = 16) +
  theme(
    legend.position = "none"
  )

repro_dates <- oak %>%
  mutate(
    Event = case_when(
      str_detect(`Male flower stage`, "^2") ~ "Catkins emerging",
      str_detect(`Male flower stage`, "^3") ~ "Catkins expanded",
      str_detect(`Male flower stage`, "^4") ~ "Peak flowering",
      str_detect(`Male flower stage`, "^5") ~ "Flowering finished",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(Event)) %>%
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

repro_plot <- ggplot(
  repro_dates,
  aes(
    x = Date,
    y = Event,
    fill = Event
  )
) +
  geom_boxplot(
    width = 0.6,
    outlier.shape = NA,
    alpha = 0.85
  ) +
  geom_jitter(
    width = 0,
    height = 0.15,
    size = 1.5,
    alpha = 0.3
  ) +
  scale_fill_manual(
    values = c(
      "Catkins emerging" = "#fdd0a2",
      "Catkins expanded" = "#fdae6b",
      "Peak flowering" = "#e6550d",
      "Flowering finished" = "#7f2704"
    )
  ) +
  labs(
    title = "Timing of oak reproductive development",
    x = NULL,
    y = NULL
  ) +
  theme_classic(base_size = 16) +
  theme(
    legend.position = "none"
  )


pine <- read_csv(
  "P:/09092_NCUK_Pollen_modelling/Workfiles/Survey123 data/Transect Pollen Phenology Form/05_06_2026/scots_pine_pinus_sylvestris_1.csv"
)

pine <- pine %>%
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

pine_bud <- pine %>%
  mutate(
    Stage = case_when(
      str_detect(`Budburst stage`, "^2") ~ "Bud swelling",
      str_detect(`Budburst stage`, "^3") ~ "Needles emerging",
      str_detect(`Budburst stage`, "^4") ~ "Needles fully expanded",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(Stage)) %>%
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
  pine_bud,
  aes(
    x = Date,
    y = Stage,
    fill = Stage
  )
) +
  geom_boxplot(
    width = 0.6,
    outlier.shape = NA,
    alpha = 0.8
  ) +
  geom_jitter(
    width = 0,
    height = 0.15,
    size = 1.5,
    alpha = 0.3
  ) +
  scale_fill_manual(
    values = c(
      "Bud swelling" = "#c6dbef",
      "Needles emerging" = "#6baed6",
      "Needles fully expanded" = "#2171b5"
    )
  ) +
  labs(
    title = "Timing of Scots pine spring development",
    x = NULL,
    y = NULL
  ) +
  theme_classic(base_size = 16) +
  theme(
    legend.position = "none"
  )

pine_repro <- pine %>%
  mutate(
    Event = case_when(
      
      str_detect(`Male cone stage`, "^2") ~
        "Male cones visible",
      
      str_detect(`Male cone stage`, "^3") ~
        "Pollen shedding",
      
      str_detect(`Male cone stage`, "^4") ~
        "Pollen shedding finished",
      
      str_detect(`Female cone stage`, "^2") ~
        "Female cones visible",
      
      str_detect(`Female cone stage`, "^3") ~
        "Female cones receptive",
      
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(Event)) %>%
  mutate(
    Event = factor(
      Event,
      levels = c(
        "Male cones visible",
        "Pollen shedding",
        "Pollen shedding finished",
        "Female cones visible",
        "Female cones receptive"
      )
    )
  )
pine_repro_plot <- ggplot(
  pine_repro,
  aes(
    x = Date,
    y = Event,
    fill = Event
  )
) +
  geom_boxplot(
    width = 0.6,
    outlier.shape = NA,
    alpha = 0.8
  ) +
  geom_jitter(
    width = 0,
    height = 0.15,
    size = 1.5,
    alpha = 0.3
  ) +
  scale_fill_manual(
    values = c(
      "Male cones visible" = "#fdbb84",
      "Pollen shedding" = "#e34a33",
      "Female cones open" = "#756bb1"
    )
  ) +
  labs(
    title = "Timing of Scots pine reproductive development",
    x = NULL,
    y = NULL
  ) +
  theme_classic(base_size = 16) +
  theme(
    legend.position = "none"
  )

library(svglite)

# Oak bud development
ggsave(
  "P:/09092_NCUK_Pollen_modelling/Workfiles/Figures/Transect_oak_budburst.png",
  bud_plot,
  width = 10,
  height = 5,
  dpi = 600,
  bg = "white"
)

# Oak reproductive development
ggsave(
  "P:/09092_NCUK_Pollen_modelling/Workfiles/Figures/Transect_oak_reproductive.png",
  repro_plot,
  width = 10,
  height = 5,
  dpi = 600,
  bg = "white"
)

# Scots pine bud development
ggsave(
  "P:/09092_NCUK_Pollen_modelling/Workfiles/Figures/Transect_pine_budburst.png",
  pine_bud_plot,
  width = 10,
  height = 5,
  dpi = 600,
  bg = "white"
)

# Scots pine reproductive development
ggsave(
  "P:/09092_NCUK_Pollen_modelling/Workfiles/Figures/Transect_pine_reproductive.png",
  pine_repro_plot,
  width = 10,
  height = 5,
  dpi = 600,
  bg = "white"
)

##Grains per m2 per s

pinephenology <- read_csv(
  "P:/09092_NCUK_Pollen_modelling/Workfiles/High Intensity - Cleaned/Merged_Pine_Phenology_2026.csv"
)

site_totals <- pinephenology %>%
  filter(
    Source %in% c(
      "Yair",
      "UKCEH Edinburgh",
      "Tarn Plantation"
    )
  ) %>%
  group_by(Source) %>%
  summarise(
    total_trees = n_distinct(TreeID_clean),
    .groups = "drop"
  )

pine_daily <- pinephenology %>%
  filter(
    Source %in% c(
      "Yair",
      "UKCEH Edinburgh"
    )
  ) %>%
  mutate(
    MaleStage = as.numeric(
      str_extract(MaleStage, "^[0-9]")
    )
  ) %>%
  filter(!is.na(MaleStage)) %>%
  group_by(Source, Date) %>%
  summarise(
    n_shedding = n_distinct(TreeID_clean[MaleStage == 3]),
    .groups = "drop"
  ) %>%
  left_join(site_totals, by = "Source") %>%
  mutate(
    prop_shedding = n_shedding / total_trees
  )

library(tidyverse)
pine_daily <- pine_daily %>%
  mutate(
    Date = as.Date(Date, format = "%d/%m/%Y")
  )
pine_curve <- pine_daily %>%
  group_by(Source) %>%
  arrange(Date) %>%
  complete(
    Date = seq(min(Date), max(Date), by = "day")
  ) %>%
  mutate(
    prop_shedding = approx(
      x = Date[!is.na(prop_shedding)],
      y = prop_shedding[!is.na(prop_shedding)],
      xout = Date,
      method = "linear"
    )$y
  )

ggplot(
  pine_curve,
  aes(Date, prop_shedding, colour = Source)
) +
  geom_line(linewidth = 1) +
  theme_classic()

site_params <- tribble(
  ~Source, ~TreesPerCell, ~PollenPerTree, ~ReleasePeriod, ~CellArea,
  "Yair",             2000, 2e9, 601000, 9000000,
  "UKCEH Edinburgh",  3666, 2e9, 874000, 9000000,
  "Tarn Plantation",   425, 2e9, 950000, 9000000
)

pine_emissions <- pine_curve %>%
  left_join(site_params, by = "Source") %>%
  mutate(
    shedding_trees =
      prop_shedding * TreesPerCell,
    
    grains_m2_s =
      (shedding_trees * PollenPerTree) /
      (ReleasePeriod * CellArea)
  )

write_csv(
  pine_emissions,
  "P:/09092_NCUK_Pollen_modelling/Workfiles/Pine_daily_emissions.csv"
)

oakphenology <- read.csv(
  "P:/09092_NCUK_Pollen_modelling/Workfiles/High Intensity - Cleaned/Oak_Phenology_2026.csv",
  stringsAsFactors = FALSE
)

library(tidyverse)

# Total trees per site
site_totals <- oakphenology %>%
  group_by(Source) %>%
  summarise(
    total_trees = n_distinct(TreeID_clean),
    .groups = "drop"
  )

# Daily shedding proportion
oak_daily <- oakphenology %>%
  filter(!is.na(MaleStage)) %>%
  group_by(Source, Date) %>%
  summarise(
    n_flowering = n_distinct(
      TreeID_clean[MaleStage >= 4]
    ),
    .groups = "drop"
  ) %>%
  left_join(site_totals, by = "Source") %>%
  mutate(
    prop_flowering = n_flowering / total_trees
  )

oak_daily <- oak_daily %>%
  mutate(
    Date = as.Date(Date, format = "%d/%m/%Y")
  )

oak_daily <- oak_daily %>%
  filter(
    Source %in% c(
      "Yair",
      "UKCEH Edinburgh",
      "Fellside Wood",
      "Tarn Plantation"
    )
  )
oak_curve <- oak_daily %>%
  group_by(Source) %>%
  arrange(Date) %>%
  complete(
    Date = seq(min(Date), max(Date), by = "day")
  ) %>%
  mutate(
    prop_flowering = approx(
      x = Date[!is.na(prop_flowering)],
      y = prop_flowering[!is.na(prop_flowering)],
      xout = Date,
      method = "linear"
    )$y
  )

oak_curve <- oak_curve %>%
  mutate(
    Source = case_when(
      Source %in% c(
        "Fellside Wood",
        "Tarn Plantation"
      ) ~ "Fellside/Tarn",
      TRUE ~ Source
    )
  )

oak_curve <- oak_curve %>%
  group_by(Source, Date) %>%
  summarise(
    prop_flowering = mean(prop_flowering, na.rm = TRUE),
    .groups = "drop"
  )

ggplot(
  oak_curve,
  aes(Date, prop_flowering, colour = Source)
) +
  geom_line(linewidth = 1) +
  theme_classic() +
  labs(
    y = "Proportion flowering",
    x = "Date"
  )

site_params <- tribble(~Source,            ~TreesPerCell, ~PollenPerTree, ~ReleasePeriod, ~CellArea,
  "Yair",                     2000,     1.76e11, 979000, 9000000,
  "UKCEH Edinburgh",       1170,     1.76e11, 918000, 9000000,
  "Fellside/Tarn",        13950,     1.76e11, 410000, 9000000
)

oak_emissions <- oak_curve %>%
  left_join(site_params, by = "Source") %>%
  mutate(
    flowering_trees =
      prop_flowering * TreesPerCell,
    
    grains_m2_s =
      (flowering_trees * PollenPerTree) /
      (ReleasePeriod * CellArea)
  )

oak_emissions %>%
  group_by(Source) %>%
  summarise(
    min = min(grains_m2_s, na.rm = TRUE),
    mean = mean(grains_m2_s, na.rm = TRUE),
    max = max(grains_m2_s, na.rm = TRUE)
  )

ggplot(
  oak_emissions,
  aes(Date, grains_m2_s, colour = Source)
) +
  geom_line(linewidth = 1) +
  theme_classic() +
  labs(
    x = "Date",
    y = expression("Emission (grains m"^{-2}*" s"^{-1}*")")
  )

write_csv(
  oak_emissions,
  "P:/09092_NCUK_Pollen_modelling/Workfiles/Oak_daily_emissions.csv"
)
