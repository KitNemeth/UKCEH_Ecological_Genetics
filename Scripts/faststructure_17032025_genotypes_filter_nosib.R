# Install if you haven't already
install.packages(c("ggplot2", "reshape2"))

# Load libraries
library(ggplot2)
library(reshape2)

# Path to the file
file_path <- "C:/Users/krinem/OneDrive - UKCEH/Natural England Pines/faststructure/17032025_genotypes_filter_nosib.6.meanQ"

# Read the Q-matrix
Q <- read.table(file_path, header = FALSE)
head(Q)

setwd("C:/Users/krinem/OneDrive - UKCEH/Natural England Pines")

Populations_data <- read.table("pop_Mother_Native_Filter.txt", 
                               header = TRUE, sep = "\t", quote = "", fill = TRUE)

# Read the desired order from a file
desired_order <- read.csv("desired_order_Mother_Native_Filter.txt", header = FALSE)[, 1]

# Combine population data and Q-matrix, and sort by desired order
tbl <- cbind(Populations_data, Q)
tbl <- tbl[order(match(tbl$Taxa, desired_order)), ]

# Define colors for the barplot
col = c("#50b47b",
        "#b54f90",
        "#86a542",
        "#7066bc",
        "#bf8437",
        "#ba4b48")

# Find breakpoints between different populations
breaks <- 0
for (i in 2:nrow(tbl)) {
  if (tbl$pop[i] != tbl$pop[i - 1]) {
    breaks <- c(breaks, i - 1)
  }
}
breaks <- c(breaks, nrow(tbl))

# Calculate spaces and labels for the barplot
spaces <- rep(0, nrow(tbl))
spaces[breaks[2:(length(breaks) - 1)] + 1] <- 2
labels <- rep("", nrow(tbl))
labels[breaks[1:(length(breaks) - 1)] + ((breaks[2:length(breaks)] - breaks[1:(length(breaks) - 1)]) / 2)] <- gsub("_", " ", tbl$pop[breaks])

setwd("C:/Users/krinem/OneDrive - UKCEH/Natural England Pines/faststructure/Plots")

out = "faststructure_17032025_genotypes_filter_nosib_K6.svg"
svg(out, width = 10, height = 6)

# Set plot parameters
par(oma = c(4.5, 1, 2, 1), mar = c(7, 3, 2, 7), mgp = c(2, 1, 0), xpd = TRUE)
# Create the barplot
### Change value base don K!!!![, 3:13]
barplot(
  t(as.matrix(tbl[, 5:10])), 
  col = col, 
  xaxt = "n", 
  border = NA, 
  xlim = c(0, nrow(tbl)), 
  width = 1, 
  space = spaces, 
  names.arg = rep("", nrow(tbl)), 
  ylab = "Admixture coefficients"
)

# Adding the header "K=6"
title(main = "K=6")
# Add x-axis labels with line breaks
axis(1, line = -0.2, at = breaks[1:(length(breaks) - 1)] + ((0:(length(breaks) - 2)) * 2) + ((breaks[2:length(breaks)] - breaks[1:(length(breaks) - 1)]) / 2), lwd = 0, lwd.ticks = 1, labels = gsub("_", " ", tbl$pop[breaks]), las = 2, cex.axis =0.6)

# Turn off the SVG device
dev.off()

###Map

library(ggplot2)
library(maps)
library(scatterpie)
library(dplyr)

# Calculate mean ancestry per population
avg_qmatrix <- tbl %>%
  group_by(pop) %>%
  summarise(
    lat = first(lat),
    lon = first(lon),
    across(starts_with("V"), mean)
  )

# Base map (e.g., UK or world map)
world <- map_data("world")


colnames(avg_qmatrix)[which(colnames(avg_qmatrix) %in% paste0("V", 1:6))] <- paste0("K", 1:6)

world <- map_data("world")

out="AncestryMapGB.svg"
svg(out)

ggplot() +
  geom_polygon(data = world, aes(x = long, y = lat, group = group),
               fill = "gray95", color = "gray70", size = 0.2) +
  geom_scatterpie(data = avg_qmatrix, 
                  aes(x = lon, y = lat),
                  cols = paste0("K", 1:6),  # renamed columns
                  pie_scale = 0.8,
                  color = "black",   # outline color
                  size = 0.3) +
  coord_fixed(xlim = c(-7, 3), ylim = c(50, 59)) +  # adjust as needed
  theme_minimal() +
  theme(panel.grid = element_blank()) +
  labs(fill = "Ancestry")  # <-- Custom legend title
dev.off()

