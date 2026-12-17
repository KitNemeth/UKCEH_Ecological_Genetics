library(readxl)

keyfile <- read_excel("P:/NECxxxxx_Adaptation_in_Trees/Workfiles/African_species/Juniperus_procera/Juniperus_procera_Master_File.xlsx",
                      sheet = "All_samples")

# Check your columns
head(keyfile)

# Unique populations
pop_names <- unique(keyfile$Population)

# Folder to save population files
out_dir <- "P:/NECxxxxx_Adaptation_in_Trees/Workfiles/African_species/Juniperus_procera/PopFiles"
dir.create(out_dir, showWarnings = FALSE)

# Loop through populations
for(pop in pop_names){
  pop_samples <- keyfile$`LGC Sample identifier`[keyfile$Population == pop]
  
  # Write to text file (one sample per line)
  writeLines(pop_samples, file.path(out_dir, paste0(pop, ".txt")))
}
