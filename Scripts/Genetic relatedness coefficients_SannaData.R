setwd("P:/07181_FORGENIUS/Data/WP3")

# List of packages
packages <- c(
  "knitr", "dplyr", "tidyverse", "readxl", "magrittr", 
  "kableExtra", "genetics", "xtable", "reshape2", "janitor", 
  "diffdf", "parallel", "here", "AGHmatrix", "svglite"
)

# Install any missing packages
install_if_missing <- function(pkg){
  if(!requireNamespace(pkg, quietly = TRUE)){
    install.packages(pkg, dependencies = TRUE)
  }
  library(pkg, character.only = TRUE)
}

# Load all packages
lapply(packages, install_if_missing)


# we load genomic data not filtered for MAF and without imputation for missing data
df <- readRDS("FilteredGenomicData.rds")

# change the dataset to a matrix
mat <- df %>% 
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

# Define thresholds for relatedness
KING_thresholds <- c(0.088, 0.177, 0.354, 0.707)

# Count pairs per degree
r_counts <- df_r %>%
  filter(Ind1 != Ind2) %>%
  summarize(
    identical = sum(r > KING_thresholds[[4]]),
    first_degree = sum(r <= KING_thresholds[[4]] & r > KING_thresholds[[3]]),
    second_degree = sum(r <= KING_thresholds[[3]] & r > KING_thresholds[[2]]),
    third_degree = sum(r <= KING_thresholds[[2]] & r > KING_thresholds[[1]]),
    unrelated = sum(r <= KING_thresholds[[1]])
  )

# Prepare data for plotting
dfplot <- df_r %>%
  filter(Ind1 != Ind2) %>%
  mutate(Index = row_number())

# Plot
ggplot(dfplot, aes(x = Index, 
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
  scale_y_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1, KING_thresholds))

# Classify each pair
df_r <- df_r %>%
  filter(Ind1 != Ind2) %>%  # exclude self comparisons
  mutate(Relatedness = case_when(
    r > KING_thresholds[4] ~ "Identical",
    r > KING_thresholds[3] & r <= KING_thresholds[4] ~ "1st_degree",
    r > KING_thresholds[2] & r <= KING_thresholds[3] ~ "2nd_degree",
    r > KING_thresholds[1] & r <= KING_thresholds[2] ~ "3rd_degree",
    r <= KING_thresholds[1] ~ "Unrelated"
  ))

# Save as CSV
write.csv(df_r, "pairwise_relatedness.csv", row.names = FALSE)

# Quick check
head(df_r)

