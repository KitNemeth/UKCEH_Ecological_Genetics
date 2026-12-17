library(SNPRelate)
library(readxl)
library(tidyverse)
library(igraph)
library(svglite)

setwd("P:/07793_newLEAF/Workfiles/WP3/GENOTYPES/Polish Subset/")

# ==========================================================
# LOAD GDS + COMPUTE KING KINSHIP
# ==========================================================

geno_gds <- snpgdsOpen(
  "newLeaf_Polish_samples_renamed_Mother_Trial_filtered.gds"
)

king <- snpgdsIBDKING(
  geno_gds,
  autosome.only = FALSE
)

king_df <- snpgdsIBDSelection(king)

snpgdsClose(geno_gds)

# ==========================================================
# METADATA
# ==========================================================

Keyfile_sequenced_Psylvestris <- read_excel(
  "P:/07793_newLEAF/Workfiles/WP4/Rapid adaptation(SP)/Keyfile_sequenced_Psylvestris.xlsx"
)

meta <- Keyfile_sequenced_Psylvestris %>%
  dplyr::select(
    Trees_ID_clean,
    `Family final`,
    `Family group final`,
    Type,
    `Soil Final`
  )

meta <- meta %>%
  distinct(Trees_ID_clean, .keep_all = TRUE)

# ==========================================================
# FORMAT KING OUTPUT
# ==========================================================

rel <- king_df %>%
  transmute(
    Ind1 = ID1,
    Ind2 = ID2,
    r = kinship
  )

# add metadata for individual 1

rel <- rel %>%
  left_join(
    meta,
    by = c("Ind1" = "Trees_ID_clean")
  ) %>%
  rename(
    Family = `Family final`,
    FamilyGroup = `Family group final`,
    Type1 = Type,
    Soil1 = `Soil Final`
  )

# add metadata for individual 2

rel <- rel %>%
  left_join(
    meta,
    by = c("Ind2" = "Trees_ID_clean")
  ) %>%
  rename(
    Family.1 = `Family final`,
    FamilyGroup.1 = `Family group final`,
    Type2 = Type,
    Soil2 = `Soil Final`
  )

write.csv(
  rel,
  "pairwise_relatedness_KING.csv",
  row.names = FALSE
)

# ==========================================================
# DEFINE KING THRESHOLDS
# ==========================================================

KING_thresholds <- c(
  0.0442,  # 3rd degree
  0.0884,  # 2nd degree
  0.177,   # 1st degree
  0.354    # duplicate/MZ
)

# ==========================================================
# OVERALL RELATEDNESS DISTRIBUTION
# ==========================================================

pdf(
  "KING_relatedness_distribution.pdf",
  width = 8,
  height = 6
)

ggplot(
  rel,
  aes(r)
) +
  geom_histogram(
    bins = 100,
    fill = "steelblue",
    colour = "black"
  ) +
  geom_vline(
    xintercept = KING_thresholds,
    linetype = "dashed",
    colour = "red"
  ) +
  theme_bw() +
  xlab("KING kinship")

dev.off()

# ==========================================================
# FAMILY-SPECIFIC RELATEDNESS PLOTS
# ==========================================================

families <- sort(
  unique(
    c(rel$Family, rel$Family.1)
  )
)

pdf(
  "Family_relatedness_plots_KING.pdf",
  width = 6,
  height = 10
)

for (fam in families) {
  
  dfplot <- rel %>%
    filter(
      Family == fam |
        Family.1 == fam
    ) %>%
    arrange(r) %>%
    mutate(
      Index = row_number()
    )
  
  r_counts <- list(
    unrelated =
      sum(dfplot$r < KING_thresholds[1], na.rm = TRUE),
    
    third_degree =
      sum(
        dfplot$r >= KING_thresholds[1] &
          dfplot$r < KING_thresholds[2],
        na.rm = TRUE
      ),
    
    second_degree =
      sum(
        dfplot$r >= KING_thresholds[2] &
          dfplot$r < KING_thresholds[3],
        na.rm = TRUE
      ),
    
    first_degree =
      sum(
        dfplot$r >= KING_thresholds[3] &
          dfplot$r < KING_thresholds[4],
        na.rm = TRUE
      ),
    
    identical =
      sum(
        dfplot$r >= KING_thresholds[4],
        na.rm = TRUE
      )
  )
  
  dfplot <- dfplot %>%
    mutate(
      RelClass = cut(
        r,
        breaks = c(-Inf, KING_thresholds, Inf),
        labels = c(
          paste0("Unrelated (n=", r_counts$unrelated, ")"),
          paste0("3rd degree (n=", r_counts$third_degree, ")"),
          paste0("2nd degree (n=", r_counts$second_degree, ")"),
          paste0("1st degree (n=", r_counts$first_degree, ")"),
          paste0("Identical (n=", r_counts$identical, ")")
        )
      )
    )
  
  p <- ggplot(
    dfplot,
    aes(
      x = Index,
      y = r,
      colour = RelClass
    )
  ) +
    geom_point() +
    geom_hline(
      yintercept = KING_thresholds,
      linetype = "dashed",
      colour = "orange"
    ) +
    theme_bw() +
    labs(
      title = paste("Family", fam),
      subtitle = paste("n pairs =", nrow(dfplot)),
      x = "Pairs of individuals",
      y = "KING kinship",
      colour = "Relationship"
    )
  
  print(p)
}

dev.off()

# ==========================================================
# TRUE MOTHER-SEEDLING PAIRS
# ==========================================================

mother_seedling <- rel %>%
  filter(
    Type1 != Type2,
    Family == Family.1
  )

write.csv(
  mother_seedling,
  "mother_seedling_pairs_KING.csv",
  row.names = FALSE
)

# ==========================================================
# BOXPLOT OF FAMILY-SPECIFIC MOTHER-SEEDLING KINSHIP
# ==========================================================

pdf(
  "Mother_seedling_kinship_by_family.pdf",
  width = 10,
  height = 8
)

ggplot(
  mother_seedling,
  aes(
    x = Family,
    y = r
  )
) +
  geom_boxplot() +
  geom_jitter(
    width = 0.15,
    alpha = 0.5
  ) +
  coord_flip() +
  theme_bw() +
  ylab("KING kinship")

dev.off()

# ==========================================================
# TOP RELATED PAIRS
# ==========================================================

top_pairs <- rel %>%
  arrange(desc(r))

write.csv(
  top_pairs,
  "Top_related_pairs_KING.csv",
  row.names = FALSE
)

# ==========================================================
# CROSS-FAMILY FIRST-DEGREE RELATIVES
# ==========================================================

first_deg <- rel %>%
  filter(
    r >= 0.177,
    Family != Family.1
  )

write.csv(
  first_deg,
  "Cross_family_first_degree_pairs.csv",
  row.names = FALSE
)

if (nrow(first_deg) > 0) {
  
  g <- graph_from_data_frame(
    first_deg[, c("Ind1", "Ind2")],
    directed = FALSE
  )
  
  clq <- maximal.cliques(g)
  
  clq <- clq[
    sapply(clq, length) >= 3
  ]
  
  clique_table <- bind_rows(
    lapply(
      seq_along(clq),
      function(i) {
        
        data.frame(
          Individual = names(clq[[i]]),
          Clique = i
        )
        
      }
    )
  )
  
  write.csv(
    clique_table,
    "cross_family_first_degree_cliques.csv",
    row.names = FALSE
  )
}

# ==========================================================
# QUICK SUMMARIES
# ==========================================================

summary(rel$r)

mother_seedling %>%
  summarise(
    n_pairs = n(),
    mean_kinship = mean(r, na.rm = TRUE),
    median_kinship = median(r, na.rm = TRUE),
    max_kinship = max(r, na.rm = TRUE)
  )

top_pairs %>%
  select(
    Ind1,
    Ind2,
    Family,
    Family.1,
    Type1,
    Type2,
    r
  ) %>%
  head(50)

