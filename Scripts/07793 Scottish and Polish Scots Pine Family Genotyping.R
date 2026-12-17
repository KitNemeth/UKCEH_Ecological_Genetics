################################################################################
# Scottish and Polish Scots Pine Family Genotyping Workflow
#
# Project: NewLEAF – Rapid Adaptation
# Author: Krisztian Nemeth
# Date: 08/10/2026
#
# OVERVIEW
# --------
# This workflow combines genotypes from Scottish maternal families and their
# offspring with genotypes from Polish maternal families and their offspring.
# Genotypes were generated using the Axiom_Pisy50k.r1 Scots pine SNP array and
# processed through Axiom Analysis Suite, followed by conversion to VCF format
# and downstream filtering using PLINK and BCFtools.
#
# INPUT DATA
# ----------
# Raw CEL files originated from:
#
# Scottish samples:
# P:\NECxxxxx_Adaptation_in_Trees\Workfiles\Scots pine\
# Working file\Permanent reciprocal transplant trial\
# DATA\EIDC\Genotypes\Raw_CEL_files
#
# Polish samples:
# P:\07793_newLEAF\Workfiles\WP3\RAWDATA\Polish_subset
#
#
# AXIOM ANALYSIS SUITE GENOTYPING
# ------------------------------
# Genotyping performed in Axiom Analysis Suite using:
#
# Array type:
#   Axiom_Pisy50k.r1
#
# Workflow:
#   Best Practices Workflow
#
# Analysis settings:
#   Prior model:
#     Axiom_Pisy50k.r1.generic_prior
#
#   Genotyping algorithm:
#     Axiom_Pisy50k_96orMore_Step2.r1
#
# Sample QC thresholds:
#   DQC ≥ 0.82
#   QC call rate ≥ 94%
#   Percent passing samples ≥ 95%
#   Average call rate for passing samples ≥ 90%
#
# SNP QC:
#   Species type = Diploid
#
# Output:
#   Axiom genotype text files exported from Axiom Analysis Suite.
#
#
# CONVERSION TO VCF
# -----------------
# The Axiom genotype text output was converted to Variant Call Format (VCF)
# using:
#
# C:\Users\krinem\OneDrive - UKCEH\
# UKCEH_Ecological_Genetics\Scripts\txt_to_vcf.R
#
# This script converts SNP marker genotypes from the Axiom export format to
# standard diploid VCF format suitable for downstream analyses in PLINK,
# SNPRelate, GEMMA, GCTA, and related software.
#
#
# PLINK FILTERING
# ---------------
# The resulting VCF was imported into PLINK and filtered to retain
# high-quality SNPs and samples.
#
# Filters applied:
#
#   --geno [insert threshold]
#       Remove SNPs with excessive missing genotype calls.
#
#   --mind [insert threshold]
#       Remove samples with excessive missing genotypes.
#
#   --maf [insert threshold]
#       Minor allele frequency filter.
#
#   --hwe [insert threshold if applied]
#       Hardy-Weinberg equilibrium filter.
#
#   [add any additional filters actually used]
#
# Following filtering, a cleaned VCF containing Scottish and Polish mothers
# and offspring was exported for population genetic and relatedness analyses.
#
#
# SAMPLE RENAMING
# ---------------
# Sample identifiers were standardised using a text file containing original
# and replacement sample names.
#
# Renaming was performed using BCFtools:
#
#   bcftools reheader \
#       --samples sample_rename.txt \
#       input.vcf.gz \
#       -o output_renamed.vcf.gz
#
# where sample_rename.txt contains:
#
#   old_sample_ID<TAB>new_sample_ID
#
# This ensured consistency between genotype data, phenotypic datasets,
# pedigree information, and family assignments.
#
#
# FINAL DATASET
# -------------
# Final dataset contains:
#
#   - Scottish maternal trees
#   - Scottish offspring
#   - Polish maternal trees
#   - Polish offspring
#
# Intended uses:
#
#   - Genomic relatedness estimation (GRM)
#   - Parent-offspring validation
#   - Family structure assessment

################################################################################

# ==========================================
# Create sample renaming file for bcftools
# ==========================================

vcf_file <- "P:/07793_newLEAF/Workfiles/WP3/GENOTYPES/Polish Subset/test_filtered.recode.vcf"

# Read VCF header
header_line <- grep(
  "^#CHROM",
  readLines(vcf_file),
  value = TRUE
)

# Extract sample names
old_names <- strsplit(header_line, "\t")[[1]][-(1:9)]

# Clean names
new_names <- old_names

# Remove .CEL suffix
new_names <- gsub("\\.CEL$", "", new_names)

# Remove spaces
new_names <- gsub(" ", "", new_names)

# Remove plate/well position (A01_, B17_, etc.)
new_names <- sub("^[A-P][0-9]{2}_", "", new_names)

# Create renaming table
rename_table <- data.frame(
  OldName = old_names,
  NewName = new_names,
  stringsAsFactors = FALSE
)

# Check for duplicate sample names
dups <- unique(rename_table$NewName[duplicated(rename_table$NewName)])

if(length(dups) > 0){
  cat("\nWARNING: Duplicate sample names detected:\n")
  print(dups)
} else {
  cat("\nNo duplicate sample names found.\n")
}

# Preview
head(rename_table, 20)

# Save for bcftools
write.table(
  rename_table,
  file = "sample_rename.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)

cat(
  "\nRenaming file written to:\n",
  normalizePath("sample_rename.txt"),
  "\n"
)

cat(
  "\nExamples:\n"
)

print(
  rename_table[c(1:10), ]
)

vcf <- "test_filtered.recode.vcf"

x <- readLines(vcf)

header_row <- grep("^#CHROM", x)

fields <- strsplit(x[header_row], "\t")[[1]]

samples <- fields[-(1:9)]

samples <- gsub("\\.CEL$", "", samples)
samples <- gsub(" ", "", samples)
samples <- sub("^[A-P][0-9]{2}_", "", samples)

fields <- c(fields[1:9], samples)

x[header_row] <- paste(fields, collapse = "\t")

writeLines(
  x,
  "test_filtered_clean.vcf"
)


library(readxl)
library(dplyr)

key <- read_excel(
  "P:/07793_newLEAF/Workfiles/WP4/Rapid_Adaptation/Data/Reference/Pinus_sylvestris/Keyfile_sequenced_Psylvestris.xlsx"
)

# Families to keep
keep_families <- c("H8", "O6", "O3")

# Samples to remove
remove_samples <- key %>%
  filter(!(`Family final` %in% keep_families)) %>%
  pull(Trees_ID_clean) %>%
  unique()

length(remove_samples)

write.table(
  remove_samples,
  "samples_to_remove.txt",
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)

library(readxl)
library(dplyr)

# --------------------------
# Read keyfile
# --------------------------

key <- read_excel(
  "P:/07793_newLEAF/Workfiles/WP4/Rapid_Adaptation/Data/Reference/Pinus_sylvestris/Keyfile_sequenced_Psylvestris.xlsx"
)

# Families retained in test_GRM
families <- c("H8", "O6", "O3")

# --------------------------
# Read GRM
# --------------------------

grm <- read.table(
  "P:/07793_newLEAF/Workfiles/WP3/GENOTYPES/Polish Subset/test_GRM.txt",
  header = FALSE,
  skip = 3,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

ids <- grm[,1]

GRM <- as.matrix(grm[,-1])

rownames(GRM) <- ids
colnames(GRM) <- ids

# --------------------------
# Convert to pairwise table
# --------------------------

grm_df <- as.data.frame(as.table(GRM))

colnames(grm_df) <- c(
  "ID1",
  "ID2",
  "Relatedness"
)

# Remove self comparisons
grm_df <- grm_df %>%
  filter(ID1 != ID2)

# Remove duplicates
grm_df <- grm_df %>%
  rowwise() %>%
  mutate(
    Pair = paste(
      sort(c(ID1, ID2)),
      collapse = "_"
    )
  ) %>%
  ungroup() %>%
  distinct(Pair, .keep_all = TRUE)

# --------------------------
# Add family assignments
# --------------------------

fam_info <- key %>%
  select(
    Trees_ID_clean,
    `Family final`
  ) %>%
  distinct()

grm_df <- grm_df %>%
  left_join(
    fam_info,
    by = c("ID1" = "Trees_ID_clean")
  ) %>%
  rename(
    Family1 = `Family final`
  ) %>%
  left_join(
    fam_info,
    by = c("ID2" = "Trees_ID_clean")
  ) %>%
  rename(
    Family2 = `Family final`
  )

# --------------------------
# Within-family comparisons
# --------------------------

within_family <- grm_df %>%
  filter(
    Family1 == Family2,
    Family1 %in% families
  )

within_family

# --------------------------
# Summary by family
# --------------------------

family_summary <- within_family %>%
  group_by(Family1) %>%
  summarise(
    MeanRelatedness = mean(Relatedness, na.rm = TRUE),
    SD = sd(Relatedness, na.rm = TRUE),
    Min = min(Relatedness, na.rm = TRUE),
    Max = max(Relatedness, na.rm = TRUE),
    Npairs = n(),
    .groups = "drop"
  ) %>%
  arrange(desc(MeanRelatedness))

family_summary
