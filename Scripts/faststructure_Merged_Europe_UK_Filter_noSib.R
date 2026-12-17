# Install if you haven't already
install.packages(c("ggplot2", "reshape2"))

# Load libraries
library(ggplot2)
library(reshape2)

# Path to the file
file_path <- "C:/Users/krinem/OneDrive - UKCEH/Natural England Pines/faststructure/Merged_Europe_UK_Filter_noSib.7.meanQ"

# Read the Q-matrix
Q <- read.table(file_path, header = FALSE)
head(Q)

setwd("C:/Users/krinem/OneDrive - UKCEH/Natural England Pines")

Populations_data <- read.table("pop_Merged_Europe_UK_Filtered_Keyfile.txt", 
                               header = TRUE, sep = "\t", quote = "", fill = TRUE)

# Read the desired order from a file
desired_order <- read.csv("desired_order_Merged_Europe_UK_Filter.txt", header = FALSE)[, 1]

# Combine population data and Q-matrix, and sort by desired order
tbl <- cbind(Populations_data, Q)
tbl <- tbl[order(match(tbl$taxa, desired_order)), ]

# Define colors for the barplot
col = c("#56a569",
        "#8867d0",
        "#a3a934",
        "#c060a5",
        "#a3844a",
        "#6994ca",
        "#d05e36",
        "#ca586f")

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

out = "faststructure_Merged_Europe_UK_Filter_noSib_K7.svg"
svg(out, width = 13, height = 6)

# Set plot parameters
par(oma = c(4.5, 1, 2, 1), mar = c(7, 3, 2, 7), mgp = c(2, 1, 0), xpd = TRUE)
# Create the barplot
### Change value base don K!!!![, 3:13]
barplot(
  t(as.matrix(tbl[, 6:12])), 
  col = col, 
  xaxt = "n", 
  border = NA, 
  xlim = c(0, nrow(tbl)), 
  width = 1, 
  space = spaces, 
  names.arg = rep("", nrow(tbl)), 
  ylab = "Admixture coefficients"
)

# Adding the header "K=4"
title(main = "K=7")
# Add x-axis labels with line breaks
axis(1, line = -0.2, at = breaks[1:(length(breaks) - 1)] + ((0:(length(breaks) - 2)) * 2) + ((breaks[2:length(breaks)] - breaks[1:(length(breaks) - 1)]) / 2), lwd = 0, lwd.ticks = 1, labels = gsub("_", " ", tbl$pop[breaks]), las = 2, cex.axis =0.6)

# Turn off the SVG device
dev.off()
