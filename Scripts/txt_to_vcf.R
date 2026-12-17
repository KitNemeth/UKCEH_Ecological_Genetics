setwd("P:/07793_newLEAF/Workfiles/WP4/Rapid_Adaptation/Data/Processed/Pinus_sylvestris/Genotyping/Axiom_Outputs")

# Read genotype file
geno <- read.table(
  "Scottish_Polish_Families.txt",
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  stringsAsFactors = FALSE,
  comment.char = "#"
)


# SNP IDs
snp_ids <- geno$probeset_id

# Keep only genotype columns
geno_cols <- grep("_call_code$", names(geno))

G <- as.matrix(geno[, geno_cols])

# Sample names
samples <- sub("_call_code$", "", colnames(G))

# Sanity check
cat("Samples:", ncol(G), "\n")
cat("SNPs:", nrow(G), "\n")

# Make sure no metadata columns remain
if(any(grepl("Affx-", unlist(G), fixed = TRUE))) {
  stop("Affx probe IDs still present in genotype matrix!")
}

# Open VCF
vcf <- file("Scottish_Polish_Families.vcf", "w")

cat("##fileformat=VCFv4.2\n", file = vcf)

cat(
  paste(
    c(
      "#CHROM","POS","ID","REF","ALT",
      "QUAL","FILTER","INFO","FORMAT",
      samples
    ),
    collapse = "\t"
  ),
  "\n",
  file = vcf
)

n_written <- 0

for(i in seq_len(nrow(G))) {
  
  x <- G[i, ]
  
  x[x %in% c("---", "NoCall", "", "NA")] <- NA
  
  alleles <- sort(
    unique(
      unlist(
        strsplit(
          paste(x[!is.na(x)], collapse = "/"),
          "/"
        )
      )
    )
  )
  
  # Keep only biallelic SNPs
  if(length(alleles) != 2)
    next
  
  # Ensure alleles are nucleotides
  if(!all(alleles %in% c("A","C","G","T")))
    next
  
  ref <- alleles[1]
  alt <- alleles[2]
  
  gt <- rep("./.", length(x))
  
  gt[x == paste0(ref,"/",ref)] <- "0/0"
  gt[x == paste0(ref,"/",alt)] <- "0/1"
  gt[x == paste0(alt,"/",ref)] <- "0/1"
  gt[x == paste0(alt,"/",alt)] <- "1/1"
  
  cat(
    paste(
      c(
        "PseudoChr",
        i,
        snp_ids[i],
        ref,
        alt,
        ".",
        "PASS",
        ".",
        "GT",
        gt
      ),
      collapse = "\t"
    ),
    "\n",
    file = vcf
  )
  
  n_written <- n_written + 1
}

close(vcf)

cat("VCF written with", n_written, "biallelic SNPs\n")

