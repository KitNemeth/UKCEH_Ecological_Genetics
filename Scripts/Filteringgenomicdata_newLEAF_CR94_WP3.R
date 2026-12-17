setwd("C:/Users/krinem/OneDrive - UKCEH/newLEAF_CR94_WP3")

# My function to build kables in reports
# --------------------------------------
kable_mydf <- function(x, 
                       boldfirstcolumn = F, 
                       font_size = 10, 
                       round_number = 2,
                       bootstrap_options = c("hover", "condensed", "responsive")){
  x %>% 
    mutate(across(where(is.numeric), \(x) round (x, round_number))) %>%
    kable() %>%  
    kable_styling(bootstrap_options = bootstrap_options, 
                  full_width = F, 
                  font_size = font_size) %>% 
    {if(boldfirstcolumn == TRUE) column_spec(., 1, bold = T) else .}
}


raw_data <- read_table("newLEAF_CR94_WP3.txt",show_col_types=F) %>%
  dplyr::select(probesetid,sort(colnames(.)))

# viz
raw_data[1:10,1:10] %>% kable_mydf(boldfirstcolumn = T, font_size = 11)

# to check unique values in the dataset
# and identify how missing data are encoded
unique(unlist(raw_data[,-1]))

# We apply a function to each column (i.e SNP) of the raw genomic data, 
# after removing the first two columns, i.e. the clone ID and the assay in which the clone was genotyped

data <- raw_data %>% column_to_rownames(var="probesetid") %>% t() %>% as.data.frame()


list_alleles <- lapply(colnames(data), function(x){ 
  
  vec <- data[,x]
  
  tab <- table(data[,x]) %>%  as.matrix() %>%  t() %>% as.data.frame() %>% dplyr::select(-contains("NN"))
  
  
  if(length(colnames(tab))==1){         # monomorphic case, e.g. only A/A
    major <- names(which.max(tab))
    
    case_when(vec == major ~ 0) 
    
  } else if(length(colnames(tab))==2){  # case where there is no homozygote with the rare allele, e.g. A/A and A/G
    
    major <- names(which.max(tab))
    mid <- names(which.min(tab))
    
    case_when(vec == major ~ 0,
              vec == mid   ~ 1) 
    
  } else if (length(colnames(tab))==3){ # common case, e.g. A/A, A/G and G/G
    
    if(tab[,1]==tab[,3]){               # to account for cases where there is the same number of A/A and G/G 
      major <- colnames(tab)[1]
      minor <- colnames(tab)[3]
    } else {
      major <- names(which.max(tab[,c(1,3)]))
      minor <- names(which.min(tab[,c(1,3)]))
    }
    mid <- setdiff(names(tab),c(major,minor))  
    
    case_when(vec == major ~ 0,
              vec == minor ~ 2,
              vec == mid   ~ 1) 
  }
}) %>% setNames(colnames(data)) # re-attribute the SNP ID to list names

df <- list_alleles %>% 
  as_tibble() %>% 
  t() %>% 
  set_colnames(rownames(data)) %>% # attribute individual ID
  as.data.frame()

# save the dataset
df %>% saveRDS("newLEAF_CR94_WP3.rds")

# function to calculate the minor allele counts
sum_minor_allele <- function(x){df %>% 
    t() %>% 
    as_tibble() %>% 
    sapply(function(x) sum(x,na.rm=T)) %>% 
    as.data.frame() %>%
    set_colnames(c("sum")) %>% 
    rownames_to_column(var = "snp") %>% 
    as_tibble() 
}

mono <- df %>% sum_minor_allele %>% filter(sum==0)
low_mac <- df %>% sum_minor_allele %>% filter(sum %in% c(1,2))

df <- df[!(row.names(df) %in% mono$snp),]
df <- df[!(row.names(df) %in% low_mac$snp),]

tab <- df %>% 
  as_tibble() %>% 
  sapply(function(x) sum(is.na(x))*100/nrow(df)) %>% 
  as.data.frame() %>%
  set_colnames(c("na_freq")) %>% 
  rownames_to_column(var = "clone") %>% 
  as_tibble() %>% 
  arrange(na_freq) %>% 
  mutate(id=1:nrow(.))

plot(tab$id,tab$na_freq,
     pch=20,
     xlab="Individual number",
     ylab="Percentage of missing data per individual")

tab <- df %>% 
  t() %>% 
  as_tibble() %>% 
  sapply(function(x) sum(x,na.rm=T)*100/(2*nrow(.))) %>% 
  as.data.frame() %>%
  set_colnames(c("MAF")) %>% 
  rownames_to_column(var = "snp") %>% 
  as_tibble() %>% 
  arrange(MAF) %>% 
  mutate(id=1:nrow(.))

plot(tab$id,tab$MAF,
     pch=20,
     xlab="SNP number",
     ylab="Minor allele frequencies")

list_geno <- list(list_withmaf=list(df = df),
                  list_withoutmaf=list(df = df[!(row.names(df) %in% tab[tab$MAF<1,]$snp),]))

identify_NA_perSNP <- function(x){
  
  x$df %>% 
    t() %>% 
    as_tibble() %>% 
    sapply(function(x) sum(is.na(x))*100/nrow(.)) %>% 
    as.data.frame() %>%
    set_colnames(c("na_freq")) %>% 
    rownames_to_column(var = "snp") %>% 
    as_tibble() %>% 
    arrange(na_freq) %>% 
    mutate(id=1:nrow(.))
}

NAfreq_per_SNP <- lapply(list_geno,identify_NA_perSNP)

plot(NAfreq_per_SNP$list_withoutmaf$id,NAfreq_per_SNP$list_withoutmaf$na_freq,
     pch=20,
     xlab="SNP number",
     ylab="Percentage of missing data per SNP",
     main="Genomic dataset without MAF")

plot(NAfreq_per_SNP$list_withmaf$id,NAfreq_per_SNP$list_withmaf$na_freq,
     pch=20,
     xlab="SNP number",
     ylab="Percentage of missing data per SNP",
     main="Genomic dataset with MAF")

# We load a dataset containing population and family for each individual
field_data <- read.table("Field.txt", header = TRUE, sep = "\t", na = "NA") %>% 
  dplyr::select(PopulationCode,Family, FieldCode) %>% 
  mutate(FieldCode = as.character(FieldCode))


list_geno <- lapply(list_geno, function(x){
  
  # we invert the dataset with tidyverse (quite long)
  df <- x$df %>% 
    rownames_to_column("SNP") %>%
    pivot_longer(-SNP, names_to = "FieldCode", values_to = "Value") %>%
    pivot_wider(names_from = SNP, values_from = Value)
  
  # we merge the two datasets
  field_data %>% right_join(df, by="FieldCode")
  
})

list_geno$list_withmaf[1:10,1:10] %>% kable_mydf()

# we save the dataset not filtered for MAF
saveRDS(list_geno$list_withmaf, ("FilteredGenomicData.rds"))

# we save the dataset without MAF
saveRDS(list_geno$list_withoutmaf, ("FilteredGenomicData_noMAF.rds"))

# Function to calculate the population allele frequencies
compute_allele_freq <- function(x){
  x %>% 
    dplyr::select(PopulationCode, contains("AX")) %>% 
    group_by(PopulationCode) %>% 
    summarise_all(~sum(., na.rm = TRUE)/((n()-sum(is.na(.)))*2))
}

# For the dataset with MAF
list_geno$list_withmaf %>% 
  compute_allele_freq %>% 
  saveRDS("FilteredGenomicData_PopAlleleFreq.rds")

# For the dataset without MAF
list_geno$list_withoutmaf %>% 
  compute_allele_freq %>% 
  saveRDS("FilteredGenomicData_noMAF_PopAlleleFreq.rds")

# we load filtered genomic data not filtered for MAF
df <- readRDS("FilteredGenomicData.rds")

# Function to calculate mode (i.e., most common value)
Mode <- function(x) {
  ux <- unique(x)
  ux[which.max(tabulate(match(x, ux)))]
}

# Replace NA values with the mode within each family for each SNP
impdf <-  df %>%
  group_by(Family) %>%
  mutate(across(starts_with("AX"), ~replace(., is.na(.), Mode(.[!is.na(.)]))))

# To check that it worked
sum(is.na(impdf))

# We save the dataset
saveRDS(impdf, "ImputedFilteredGenomicData.rds")