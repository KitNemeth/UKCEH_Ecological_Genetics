library(sf)       # for vector spatial data
library(dplyr)    # for data manipulation

# Replace with your file path
seed_zones <- st_read("P:/NECxxxxx_Adaptation_in_Trees/Workfiles/Map_Resources/Forest_Reproductive_Materials_Regions_Of_Provenance_GB-shp/Forest_Reproductive_Materials_Regions_Of_Provenance_GB.shp")

taxa <- read.table("C:/Users/krinem/OneDrive - UKCEH/UKCEH_Ecological_Genetics/Native pine shiny/workfiles/pop_Mother_Native_Filter.txt", header = TRUE, sep = "\t", quote = "", fill = TRUE)

taxa_sf <- st_as_sf(taxa, coords = c("lon", "lat"), crs = 4326)

seed_zones_wgs84 <- st_transform(seed_zones, 4326)

seed_zones_wgs84 <- st_make_valid(seed_zones_wgs84)

taxa_with_zones <- st_join(taxa_sf, seed_zones_wgs84, join = st_within)

write.csv(st_drop_geometry(taxa_with_zones), 
          "C:/Users/krinem/OneDrive - UKCEH/UKCEH_Ecological_Genetics/Native pine shiny/workfiles/taxa_with_seed_zones.csv",
          row.names = FALSE)