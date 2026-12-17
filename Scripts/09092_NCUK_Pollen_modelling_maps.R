install.packages(c("leaflet", "dplyr", "readr",  "htmlwidgets", "webshot2"))
library(leaflet)
library(dplyr)
library(readr)
library(htmlwidgets)
library(webshot2)

setwd("P:/09092_NCUK_Pollen_modelling/Workfiles")

pines <- read.delim(
  "UKCEH_Pine.txt",
  header = TRUE,
  stringsAsFactors = FALSE
)

pines_simple <- pines[, c("Tree.ID", "x", "y")]

# ensure numeric
pines_simple$x <- as.numeric(pines_simple$x)
pines_simple$y <- as.numeric(pines_simple$y)

m <- leaflet(pines_simple) %>%
  addProviderTiles(providers$Esri.WorldImagery) %>%
  
  addCircleMarkers(
    lng = ~x,
    lat = ~y,
    radius = 4,
    color = "yellow",
    fillColor = "orange",
    fillOpacity = 1,
    stroke = FALSE
  ) %>%
  
  addLabelOnlyMarkers(
    lng = ~x,
    lat = ~y,
    label = ~Tree.ID,
    labelOptions = labelOptions(
      noHide = TRUE,
      direction = "right",
      offset = c(6, 0),
      textOnly = TRUE,
      style = list(
        "font-size" = "10px",
        "font-weight" = "bold",
        "color" = "white",
        "text-shadow" = "1px 1px 2px black"
      )
    )
  )

saveWidget(
  m,
  file = "sentinel_pines_map.html",
  selfcontained = TRUE
)


webshot(
  url = "sentinel_pines_map.html",
  file = "sentinel_pines_map.png",
  vwidth = 1400,
  vheight = 1000,
  zoom = 2
)

#Oaks
oaks <- read.delim(
  "UKCEH_Oak.txt",
  header = TRUE,
  stringsAsFactors = FALSE
)

oaks_simple <- oaks[
  !grepl("^Sentinel birch", oaks$Tree.ID, ignore.case = TRUE),
  c("Tree.ID", "x", "y")
]

# ensure numeric
oaks_simple$x <- as.numeric(oaks_simple$x)
oaks_simple$y <- as.numeric(oaks_simple$y)

m <- leaflet(oaks_simple) %>%
  addProviderTiles(providers$Esri.WorldImagery) %>%
  
  addCircleMarkers(
    lng = ~x,
    lat = ~y,
    radius = 4,
    color = "yellow",
    fillColor = "orange",
    fillOpacity = 1,
    stroke = FALSE
  ) %>%
  
  addLabelOnlyMarkers(
    lng = ~x,
    lat = ~y,
    label = ~Tree.ID,
    labelOptions = labelOptions(
      noHide = TRUE,
      direction = "right",
      offset = c(6, 0),
      textOnly = TRUE,
      style = list(
        "font-size" = "10px",
        "font-weight" = "bold",
        "color" = "white",
        "text-shadow" = "1px 1px 2px black"
      )
    )
  )

saveWidget(
  m,
  file = "sentinel_oaks_map.html",
  selfcontained = TRUE
)

webshot(
  url = "sentinel_oaks_map.html",
  file = "sentinel_oaks_map.png",
  vwidth = 1400,
  vheight = 1000,
  zoom = 2
)

#Yair

oaks2 <- read.delim(
  "Yair_Oak.txt",
  header = TRUE,
  stringsAsFactors = FALSE
)

oaks_simple2 <- oaks2[
  !grepl("^Sentinel birch", oaks2$Tree.ID, ignore.case = TRUE),
  c("Tree.ID", "x", "y")
]

# ensure numeric
oaks_simple2$x <- as.numeric(oaks_simple2$x)
oaks_simple2$y <- as.numeric(oaks_simple2$y)

m <- leaflet(oaks_simple2) %>%
  addProviderTiles(providers$Esri.WorldImagery) %>%
  
  addCircleMarkers(
    lng = ~x,
    lat = ~y,
    radius = 4,
    color = "yellow",
    fillColor = "orange",
    fillOpacity = 1,
    stroke = FALSE
  ) %>%
  
  addLabelOnlyMarkers(
    lng = ~x,
    lat = ~y,
    label = ~Tree.ID,
    labelOptions = labelOptions(
      noHide = TRUE,
      direction = "right",
      offset = c(6, 0),
      textOnly = TRUE,
      style = list(
        "font-size" = "10px",
        "font-weight" = "bold",
        "color" = "white",
        "text-shadow" = "1px 1px 2px black"
      )
    )
  )

saveWidget(
  m,
  file = "Yair_oaks_map.html",
  selfcontained = TRUE
)

webshot(
  url = "Yair_oaks_map.html",
  file = "Yair_oaks_map.png",
  vwidth = 1400,
  vheight = 1000,
  zoom = 2
)

