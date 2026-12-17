library(raster)

library(terra)

# Read the list of URLs from your text file
urls <- trimws(readLines("P:/NECxxxxx_Adaptation_in_Trees/Workfiles/African_species/Juniperus_procera/CHELSA-bioclim/envidatS3paths.txt"))

# Folder to save the rasters
out_dir <- "P:/NECxxxxx_Adaptation_in_Trees/Workfiles/African_species/Juniperus_procera/CHELSA-bioclim/CHELSA_global/1981-2010/"
dir.create(out_dir, showWarnings = FALSE)

options(timeout = 600)
# Download each file
for (u in urls) {
  fname <- basename(u)
  dest <- file.path(out_dir, fname)
  download.file(u, dest, mode="wb", method="libcurl")
}

clim_path <- "P:/NECxxxxx_Adaptation_in_Trees/Workfiles/African_species/Juniperus_procera/CHELSA-bioclim/CHELSA_global/1981-2010/"

bio_files <- list.files(clim_path, 
                        pattern = ".tif$", 
                        full.names = TRUE)

bio_stack <- rast(bio_files)

tbl <- read_excel(
  path = "P:/NECxxxxx_Adaptation_in_Trees/Workfiles/African_species/Juniperus_procera/Juniperus_procera_Master_File.xlsx",
  sheet = "RDA"
)

tbl$lonwgs84 <- as.numeric(tbl$lonwgs84)
tbl$latwgs84 <- as.numeric(tbl$latwgs84)

coords <- vect(tbl[, c("lonwgs84", "latwgs84")],
               geom = c("lonwgs84", "latwgs84"),
               crs = "EPSG:4326")



# Create clean coordinate matrix
coord_matrix <- as.matrix(tbl[, c("lonwgs84", "latwgs84")])

# Check structure
str(coord_matrix)

# Create spatial points
coords <- vect(coord_matrix,
               type = "points",
               crs = "EPSG:4326")

# Extract climate variables
climate_values <- extract(bio_stack, coords)

# remove ID column
climate_values <- climate_values[, -1]

# Combine with metadata
tbl_with_climate <- cbind(tbl, climate_values)

# Define the output path and filename
out_file <- "P:/NECxxxxx_Adaptation_in_Trees/Workfiles/African_species/Juniperus_procera/CHELSA-bioclim/CHELSA_climate.csv"

# Save the table as CSV
write.csv(tbl_with_climate, file = out_file, row.names = FALSE)


#Get elevation
library(elevatr)

tbl <- read_excel(
  path = "P:/NECxxxxx_Adaptation_in_Trees/Workfiles/African_species/Juniperus_procera/Kulal_location_data.xlsx",
  sheet = "All_samples"
)

tbl_tranformed <- tbl[,c(4,5)]

library(sf)
library(elevatr)
library(terra)

# convert to sf
pts <- st_as_sf(tbl_tranformed,
                coords = c("lon", "lat"),
                crs = 4326)

# download elevation raster covering your points
elev_rast <- get_elev_raster(pts, z = 9)

# convert to terra format
elev_rast <- rast(elev_rast)

# extract elevation for each point
elev_values <- extract(elev_rast, vect(pts))

# add to your table
tbl$elevation <- elev_values[,2]

# Define the output path and filename
out_file <- "P:/NECxxxxx_Adaptation_in_Trees/Workfiles/African_species/Juniperus_procera/Kulal_elevation.csv"

# Save the table as CSV
write.csv(tbl, file = out_file, row.names = FALSE)
