setwd("P:/07793_newLEAF/Workfiles/WP3/GENOTYPES/Polish Subset")

library(knitr)
library(dplyr)
library(tidyverse)
library(readxl)
library(magrittr)
library(kableExtra)
library(genetics)
library(xtable)
library(reshape2)
library(janitor)
library(diffdf)
library(parallel)
library(here)
library(AGHmatrix)
library(svglite)

library(data.table)

vcf <- fread(
  "P:/07793_newLEAF/Workfiles/WP3/GENOTYPES/Polish Subset/newLeaf_Polish_samples.vcf",
  skip = "#CHROM",
  header = TRUE,
  fill = TRUE
)

saveRDS(vcf, "newLeaf_Polish_samples.rds")

# we load genomic data not filtered for MAF and without imputation for missing data
df <- readRDS("newLeaf_Polish_samples.rds")

# We load a dataset containing population and family for each individual
field_data <- read.table("Field.txt", header = TRUE, sep = "\t", na = "NA") %>% 
  dplyr::select(PopulationCode,Family, FieldCode) %>% 
  mutate(FieldCode = as.character(FieldCode))

# change the dataset to a matrix


mat <- df[, -c(1:2)] %>% 
  column_to_rownames("FieldCode") %>% 
  as.matrix()

# We estimate the GRM with the VanRaden method
Gmat_VanRaden <- Gmatrix(SNPmatrix=mat, 
                         missingValue=NA, 
                         method="VanRaden")

# We save the G matrix
saveRDS(Gmat_VanRaden, "Gmat_VanRaden.rds")

# viz the matrix
Gmat_VanRaden[1:10,1:10] %>% 
  as.data.frame() %>% 
  kable_mydf(boldfirstcolumn = TRUE, round_number = 4)
# viz the matrix
Gmat_VanRaden[1:10,1:10] %>% 
  as.data.frame() %>% 
  kable_mydf(boldfirstcolumn = TRUE, round_number = 4)

# we load the GRM
Gmat_VanRaden <- readRDS("Gmat_VanRaden.rds")


# Function to extract the genetic relatedness coefficients in a vector
extract_relatedness_coeffs_from_GRM <- function(GRM){
  # Extract upper triangle of the matrix
  upper_triangle <- upper.tri(GRM, diag=TRUE)
  
  # Set lower triangle elements to NA
  GRM[!upper_triangle] <- NA
  
  # Convert the resulting matrix to a dataframe
  df <- as.data.frame(as.table(GRM))
  
  # Remove rows with NA values (optional if you want to remove NA values)
  df <- na.omit(df)
  
  # Rename the columns
  names(df) <- c("Ind1", "Ind2", "r")
  
  df
}

df_r <- extract_relatedness_coeffs_from_GRM(GRM=Gmat_VanRaden) %>% arrange(r)

df <- readRDS("FilteredGenomicData.rds")

# Get unique population codes
familys <- unique(df$Family)

# Initialize an empty list to store FieldCode for each population
FieldCode_list <- list()

# Loop through each population code
for (family in familys) {
  # Subset the data for the current population code
  subset_data <- subset(df, Family == family)
  # Get the FieldCode column for the subset
  FieldCode <- subset_data[["FieldCode"]]
  # Store the FieldCode in the list with the population code as the list name
  FieldCode_list[[family]] <- FieldCode
}

# Loop through each population
for (family in familys) {
  # Check if population code exists in FieldCode_list
  if (family %in% names(FieldCode_list)) {
    # Get the FieldCode list for the current population code
    FieldCode_list_current <- FieldCode_list[[family]]
    
    # Subset the df_r dataframe based on the current population's FieldCode list
    df_rsubset <- subset(df_r, Ind1 %in% FieldCode_list_current & Ind2 %in% FieldCode_list_current)
    
    # Define the thresholds to separate the degrees of relatedness
    KING_thresholds <- c(0.088, 0.177, 0.354, 0.707)
    
    # We count the number of individual pairs within each degree of relatedness 
    r_counts <- df_rsubset %>%
      filter(!Ind1 == Ind2) %>% 
      summarize(
        identical = sum(r > KING_thresholds[[4]]),
        first_degree = sum(r <= KING_thresholds[[4]] & r > KING_thresholds[[3]]),
        second_degree = sum(r <= KING_thresholds[[3]] & r > KING_thresholds[[2]]),
        third_degree = sum(r <= KING_thresholds[[2]] & r > KING_thresholds[[1]]),
        unrelated = sum(r <= KING_thresholds[[1]])
      )
    
    # Prepare the dataset for the plot 
    dfplot <- df_rsubset %>% 
      filter(!Ind1 == Ind2) %>%
      mutate(Index = row_number())
    
    # Define the breaks and labels for the y-scale
    y_breaks <- c(0, 0.25, 0.5, 0.75, 1, KING_thresholds)
    y_labels_colors <- ifelse(y_breaks %in% KING_thresholds, "orange", "black")
    
    # Plot
    plot <- ggplot(dfplot, aes(x = Index, 
                               y = r, 
                               color = cut(r, breaks = c(-Inf, KING_thresholds, Inf),
                                           labels = c(paste0("Unrelated (n = ", r_counts$unrelated, ")"), 
                                                      paste0("3rd degree (n = ", r_counts$third_degree, ")"), 
                                                      paste0("2nd degree (n = ", r_counts$second_degree, ")"), 
                                                      paste0("1st degree (n = ", r_counts$first_degree, ")"), 
                                                      paste0("Identical (n = ", r_counts$identical, ")"))))) +
      geom_point() +
      geom_hline(yintercept = KING_thresholds, linetype = "dashed", color = "orange") +
      labs(x = "Pairs of individuals", y = "Genetic relatedness coefficient") +
      theme_bw() +
      scale_color_manual(values = c("blue", "green", "deeppink", "purple", "yellow")) +
      scale_y_continuous(breaks = y_breaks) +
      theme(axis.text.y = element_text(angle = 0, hjust = 1, color = y_labels_colors),
            legend.position = c(0.2, 0.85),
            legend.title = element_blank()) +
      ggtitle(paste(family))
    
    # Define filename with population code
    out <- paste("plot_", gsub(" ", "_", family), ".svg", sep="")
    
    # Save the plot as an SVG file
    ggsave(filename = out, plot, device = "svg")
    
    field_data <- read.table("Field.txt", header = TRUE, sep = "\t", na = "NA") %>% 
      dplyr::select(PopulationCode,Family, FieldCode) %>% 
      mutate(FieldCode = as.character(FieldCode))
    
    # function to merge field data of the two individuals of each pair
    show_fielddata <- function(r_threshold_min,r_threshold_max){
      
      subdf <-  dfplot %>% 
        filter(r>r_threshold_min) %>% 
        filter(r<r_threshold_max)
      
      lapply(c("Ind1","Ind2"), function(x) {
        subdf %>% 
          dplyr::select(any_of(x)) %>% 
          dplyr::rename(FieldCode=any_of(x)) %>% 
          left_join(field_data, by ="FieldCode") %>% 
          set_colnames(paste0(colnames(.),"_",x))
      }) %>% 
        bind_cols() %>% 
        mutate(RelatednessCoeff = subdf$r)
    }
    
    # Define filename with population code
    out <- paste("Identical_", gsub(" ", "_", family), ".txt", sep="")
    
    x <- show_fielddata(r_threshold_min = KING_thresholds[[4]],
                        r_threshold_max = 1.1) 
    
    # Check if x contains more than just column names
    if (nrow(x) > 0) {
      # Write table to file
      write.table(x, out, append = FALSE, dec = ".", col.names = TRUE, row.names=FALSE, sep="\t", quote = FALSE)
    } else {
      # If x doesn't contain data, print a message or handle it as appropriate
      cat("Table is empty. Not writing to file.")
    }
  } else {
    # Print a message if the population code does not exist in the FieldCode_list
    message("Population code '", family, "' does not exist in the FieldCode_list.")
  }
}
