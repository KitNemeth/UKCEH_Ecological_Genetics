# =========================
# Packages
# =========================

library(tidyverse)
library(lme4)
library(car)
library(emmeans)
library(ggplot2)
library(readxl)

# =========================
# Figure output directory
# =========================

fig_dir <- "P:/07793_newLEAF/Workfiles/WP4/Rapid adaptation(SP)/Figures"

dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# =========================
# Prepare data
# =========================

df <- read_excel("P:/07793_newLEAF/Workfiles/WP4/RapidAdaptationTrial_MasterSheet.xlsx", sheet = "Pinus sylvestris")


df <- df %>%
  mutate(
    `Soil` = factor(`Soil`,
                          levels = c("L", "M", "H")),
    
    `Family group final` = factor(
      `Family group final`,
      levels = c("O", "L", "M", "H")
    ),
    
    Family = factor(Family),
    Block = factor(Block),
    
    Height1 = as.numeric(`Height (cm) 1`),
    Height2 = as.numeric(`Height (cm) 2`),
    
    Growth_Height = (Height2 - Height1) * 10,
    
    Budburst_duration = as.numeric(
      difftime(
        `Date of budburst`,
        `Date of budset`,
        units = "days"
      )
    ),
    
    SR = as.numeric(`Shoot-to-root ratio (S:R)`),
    RMF = as.numeric(`Root mass fraction (RMF)`)
  ) %>%
  filter(
    Type == "TRIAL",
    !is.na(Height1),
    !is.na(Height2)
  )

# =========================
# Growth model
# =========================

model_growth <- lmer(
  Growth_Height ~
    `Soil` * `Family group final` +
    (1 | Block) +
    (1 | Family),
  data = df
)

Anova(model_growth, type = 2)

# =========================
# Shoot-root ratio model
# =========================

model_SR <- lmer(
  SR ~
    `Soil` * `Family group final` +
    (1 | Block) +
    (1 | Family),
  data = df
)

Anova(model_SR, type = 2)

# =========================
# Root mass fraction model
# =========================

model_RMF <- lmer(
  RMF ~
    `Soil` * `Family group final` +
    (1 | Block) +
    (1 | Family),
  data = df
)

Anova(model_RMF, type = 2)

# =========================
# Budburst model
# =========================

model_bud <- lm(
  Budburst_duration ~
    `Soil` * `Family group final`,
  data = df
)

Anova(model_bud, type = 2)

df <- df %>%
  mutate(
    Julian_budset = as.numeric(format(`Date of budset`, "%j")),
    Julian_budburst = as.numeric(format(`Date of budburst`, "%j"))
  )

model_budset <- lmer(
  Julian_budset ~
    `Soil` * `Family group final` +
    (1|Block) +
    (1|Family),
  data = df
)

model_budburst <- lmer(
  Julian_budburst ~
    `Soil` * `Family group final` +
    (1|Block) +
    (1|Family),
  data = df
)

Anova(model_budset, type = 2)

Anova(model_budburst, type = 2)

emm <- emmeans(model_budset, ~ `Soil`)
pairs(emm, adjust = "tukey")

# =========================
# Post hoc tests
# =========================

emmeans(
  model_growth,
  pairwise ~ `Family group final` | `Soil`,
  adjust = "tukey"
)

emmeans(
  model_SR,
  pairwise ~ `Family group final` | `Soil`,
  adjust = "tukey"
)

emmeans(
  model_RMF,
  pairwise ~ `Family group final` | `Soil`,
  adjust = "tukey"
)

emmeans(
  model_bud,
  pairwise ~ `Family group final` | `Soil`,
  adjust = "tukey"
)

# =========================
# Variance components
# (for heritability)
# =========================

varcomp_growth <- as.data.frame(
  VarCorr(model_growth)
)

varcomp_growth

# Family variance
Vfam <- varcomp_growth[
  varcomp_growth$grp == "Family",
  "vcov"
]

# Block variance
Vblock <- varcomp_growth[
  varcomp_growth$grp == "Block",
  "vcov"
]

# Residual variance
Vres <- attr(VarCorr(model_growth), "sc")^2

# Total phenotypic variance
VP <- Vfam + Vblock + Vres

# Heritability assumptions

h2_half  <- (4 * Vfam) / VP
h2_mixed <- (3 * Vfam) / VP
h2_full  <- (2 * Vfam) / VP

h2_half
h2_mixed
h2_full

varcomp_RMF <- as.data.frame(
  VarCorr(model_RMF)
)

varcomp_RMF

Vfam <- varcomp_RMF[
  varcomp_RMF$grp == "Family",
  "vcov"
]

Vblock <- varcomp_RMF[
  varcomp_RMF$grp == "Block",
  "vcov"
]

Vres <- attr(VarCorr(model_RMF), "sc")^2

VP <- Vfam + Vblock + Vres

h2_half  <- (4 * Vfam) / VP
h2_mixed <- (3 * Vfam) / VP
h2_full  <- (2 * Vfam) / VP

h2_half
h2_mixed
h2_full

library(lme4)

h2_fun <- function(fit) {
  
  vc <- as.data.frame(VarCorr(fit))
  
  Vfam <- vc[vc$grp == "Family", "vcov"]
  Vblock <- vc[vc$grp == "Block", "vcov"]
  Vres <- attr(VarCorr(fit), "sc")^2
  
  VP <- Vfam + Vblock + Vres
  
  c(
    h2_full  = (2 * Vfam) / VP,
    h2_mixed = (3 * Vfam) / VP,
    h2_half  = (4 * Vfam) / VP
  )
}

boot_growth <- bootMer(
  model_growth,
  FUN = h2_fun,
  nsim = 1000,
  type = "parametric"
)

apply(
  boot_growth$t,
  2,
  quantile,
  probs = c(0.025, 0.975)
)

boot_rmf <- bootMer(
  model_RMF,
  FUN = h2_fun,
  nsim = 1000,
  type = "parametric"
)

apply(
  boot_rmf$t,
  2,
  quantile,
  probs = c(0.025, 0.975)
)
# =========================
# Diagnostics
# =========================

par(mfrow = c(2, 2))

plot(model_growth)

qqnorm(resid(model_growth))
qqline(resid(model_growth))


# =========================
# Summary statistics
# =========================

summary_df <- df %>%
  group_by(
    `Soil`,
    `Family group final`
  ) %>%
  summarise(
    mean_growth = mean(Growth_Height, na.rm = TRUE),
    se_growth =
      sd(Growth_Height, na.rm = TRUE) / sqrt(n()),
    
    mean_SR = mean(SR, na.rm = TRUE),
    se_SR =
      sd(SR, na.rm = TRUE) / sqrt(n()),
    
    mean_RMF = mean(RMF, na.rm = TRUE),
    se_RMF =
      sd(RMF, na.rm = TRUE) / sqrt(n()),
    
    .groups = "drop"
  )

# =========================
# Growth reaction norms
# =========================

p_growth_reaction <- ggplot(
  summary_df,
  aes(
    x = `Soil`,
    y = mean_growth,
    colour = `Family group final`,
    group = `Family group final`
  )
) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  geom_errorbar(
    aes(
      ymin = mean_growth - se_growth,
      ymax = mean_growth + se_growth
    ),
    width = 0.1
  ) +
  theme_minimal(base_size = 14) +
  labs(
    x = "Soil fertility",
    y = "Height growth (mm)",
    colour = "Family group"
  )

ggsave(
  file.path(fig_dir, "Figure1_Growth_Reaction_Norms.svg"),
  p_growth_reaction,
  width = 7,
  height = 5
)

p_growth_reaction

p_growth_bar <- ggplot(
  summary_df,
  aes(
    x = Soil,
    y = mean_growth,
    fill = `Family group final`
  )
) +
  geom_col(
    position = position_dodge(width = 0.8),
    width = 0.7
  ) +
  geom_errorbar(
    aes(
      ymin = mean_growth - se_growth,
      ymax = mean_growth + se_growth
    ),
    position = position_dodge(width = 0.8),
    width = 0.2
  ) +
  theme_classic(base_size = 14) +
  labs(
    x = "Soil fertility",
    y = "Height growth (mm)",
    fill = "Family group"
  )

ggsave(
  file.path(fig_dir, "Figure2_Growth_Bars.svg"),
  p_growth_bar,
  width = 7,
  height = 5
)

p_growth_bar

# =========================
# Growth vs S:R
# =========================

p_growth_sr <- ggplot(
  df,
  aes(
    x = SR,
    y = Growth_Height
  )
) +
  geom_point(alpha = 0.5) +
  geom_smooth(method = "lm") +
  theme_minimal() +
  labs(
    x = "Shoot-to-root ratio",
    y = "Height growth (mm)"
  )

ggsave(
  file.path(fig_dir, "Figure2_Growth_vs_SR.svg"),
  p_growth_sr,
  width = 7,
  height = 5
)

p_growth_sr

# =========================
# Growth vs RMF
# =========================

p_growth_rmf <- ggplot(
  df,
  aes(
    x = RMF,
    y = Growth_Height
  )
) +
  geom_point(alpha = 0.5) +
  geom_smooth(method = "lm") +
  theme_minimal() +
  labs(
    x = "Root mass fraction",
    y = "Height growth (mm)"
  )

ggsave(
  file.path(fig_dir, "Figure3_Growth_vs_RMF.svg"),
  p_growth_rmf,
  width = 7,
  height = 5
)

p_growth_rmf

# =========================
# Plasticity
# =========================
install.packages("devtools")

devtools::install_github("ameztegui/Plasticity")

install.packages("sciplot")

library(Plasticity)
library(sciplot)

rdpi_growth <- rdpi(
  df,
  Family,
  Growth_Height,
  `Soil`
)

rdpi_family <- rdpi_growth %>%
  group_by(sp) %>%
  summarise(
    RDPI = mean(rdpi),
    SD = sd(rdpi),
    N = n(),
    .groups = "drop"
  )

family_lookup <- df %>%
  distinct(
    Family,
    `Family group final`
  )

rdpi_family <- rdpi_family %>%
  left_join(
    family_lookup,
    by = c("sp" = "Family")
  )

model_rdpi <- lm(
  RDPI ~ `Family group final`,
  data = rdpi_family
)

anova(model_rdpi)

emmeans(
  model_rdpi,
  pairwise ~ `Family group final`,
  adjust = "tukey"
)

p_rdpi_growth <- ggplot(
  rdpi_family,
  aes(
    x = `Family group final`,
    y = RDPI,
    fill = `Family group final`
  )
) +
  geom_boxplot(
    alpha = 0.7,
    outlier.shape = NA
  ) +
  geom_jitter(
    width = 0.1,
    size = 2,
    alpha = 0.8
  ) +
  theme_classic() +
  labs(
    x = "Population origin",
    y = "Growth plasticity (RDPI)"
  ) +
  theme(
    legend.position = "none"
  )

ggsave(
  file.path(fig_dir, "Figure4_RDPI_Growth.svg"),
  p_rdpi_growth,
  width = 7,
  height = 5
)

p_rdpi_growth


model_rdpi <- lm(
  RDPI ~ `Family group final`,
  data = rdpi_family
)

anova(model_rdpi)

emmeans(
  model_rdpi,
  pairwise ~ `Family group final`,
  adjust = "tukey"
)

rdpi_rmf <- rdpi(
  df,
  Family,
  RMF,
  `Soil`
)

p_rdpi_rmf <- ggplot(
  rdpi_family_rmf,
  aes(
    x = `Family group final`,
    y = RDPI,
    fill = `Family group final`
  )
) +
  geom_boxplot(
    alpha = 0.7,
    outlier.shape = NA
  ) +
  geom_jitter(
    width = 0.1,
    size = 2,
    alpha = 0.8
  ) +
  theme_classic() +
  labs(
    x = "Population origin",
    y = "RMF plasticity (RDPI)"
  ) +
  theme(
    legend.position = "none"
  )

ggsave(
  file.path(fig_dir, "Figure5_RDPI_RMF.svg"),
  p_rdpi_rmf,
  width = 7,
  height = 5
)

p_rdpi_rmf

rdpi_family_rmf <- rdpi_rmf %>%
  group_by(sp) %>%
  summarise(
    RDPI = mean(rdpi),
    .groups = "drop"
  )

rdpi_family_rmf <- rdpi_rmf %>%
  group_by(sp) %>%
  summarise(
    RDPI = mean(rdpi),
    .groups = "drop"
  ) %>%
  left_join(
    df %>%
      distinct(Family, `Family group final`),
    by = c("sp" = "Family")
  )

model_rdpi_rmf <- lm(
  RDPI ~ `Family group final`,
  data = rdpi_family_rmf
)


anova(model_rdpi_rmf)

emmeans(
  model_rdpi_rmf,
  pairwise ~ `Family group final`,
  adjust = "tukey"
)

# =========================
# Germination curves
# =========================

germ <- read_excel(
  "P:/07793_newLEAF/Workfiles/WP4/GHtrialSP.xlsx",
  sheet = "Germination"
)

# Family group from first letter of family code
germ <- germ %>%
  mutate(
    `Family group final` =
      factor(
        substr(Family, 1, 1),
        levels = c("O", "L", "M", "H")
      )
  )

date_cols <- c(
  "45090",
  "45091",
  "45092",
  "45093",
  "45094",
  "45095",
  "45096",
  "45099"
)

germ_long <- germ %>%
  pivot_longer(
    cols = all_of(date_cols),
    names_to = "Date",
    values_to = "Cumulative_Germination"
  ) %>%
  mutate(
    Date = as.Date(
      as.numeric(Date),
      origin = "1899-12-30"
    ),
    Germination_Percent =
      100 * Cumulative_Germination / `Seed count`
  )

germ_summary <- germ_long %>%
  group_by(
    `Family group final`,
    Date
  ) %>%
  summarise(
    Mean_Germination =
      mean(
        Germination_Percent,
        na.rm = TRUE
      ),
    SE =
      sd(
        Germination_Percent,
        na.rm = TRUE
      ) / sqrt(n()),
    .groups = "drop"
  )

p_germ_curve <- ggplot(
  germ_summary,
  aes(
    x = Date,
    y = Mean_Germination,
    colour = `Family group final`
  )
) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3) +
  scale_colour_brewer(
    palette = "Dark2"
  ) +
  theme_classic(base_size = 14) +
  labs(
    x = "Date",
    y = "Cumulative germination (%)",
    colour = "Family group"
  ) +
  theme(
    legend.position = c(0.85, 0.45),
    legend.background = element_blank()
  )

p_germ_curve

germ_summary_soil <- germ_long %>%
  group_by(
    ExperimentSoil,
    Date
  ) %>%
  summarise(
    Mean_Germination =
      mean(
        Germination_Percent,
        na.rm = TRUE
      ),
    SE =
      sd(
        Germination_Percent,
        na.rm = TRUE
      ) / sqrt(n()),
    .groups = "drop"
  )

germ_summary_soil <- germ_long %>%
  group_by(
    ExperimentSoil,
    Date
  ) %>%
  summarise(
    Mean_Germination =
      mean(
        Germination_Percent,
        na.rm = TRUE
      ),
    SE =
      sd(
        Germination_Percent,
        na.rm = TRUE
      ) / sqrt(n()),
    .groups = "drop"
  )

germ_summary_soil <- germ_long %>%
  group_by(
    ExperimentSoil,
    Date
  ) %>%
  summarise(
    Mean_Germination =
      mean(
        Germination_Percent,
        na.rm = TRUE
      ),
    SE =
      sd(
        Germination_Percent,
        na.rm = TRUE
      ) / sqrt(n()),
    .groups = "drop"
  )

p_germ_soil <- ggplot(
  germ_summary_soil,
  aes(
    Date,
    Mean_Germination,
    colour = ExperimentSoil
  )
) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3) +
  theme_classic() +
  labs(
    x = "Date",
    y = "Cumulative germination (%)",
    colour = "Soil treatment"
  )

p_germ_soil

germ_reaction <- germ %>%
  mutate(
    FamilyGroup = factor(
      substr(Family, 1, 1),
      levels = c("O","L","M","H")
    )
  ) %>%
  group_by(
    FamilyGroup,
    ExperimentSoil
  ) %>%
  summarise(
    Mean_Germination =
      mean(`Germination rate`, na.rm = TRUE),
    SE =
      sd(`Germination rate`, na.rm = TRUE) /
      sqrt(n()),
    .groups = "drop"
  )

p_germ_reaction <- ggplot(
  germ_reaction,
  aes(
    x = ExperimentSoil,
    y = Mean_Germination,
    colour = FamilyGroup,
    group = FamilyGroup
  )
) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3) +
  geom_errorbar(
    aes(
      ymin = Mean_Germination - SE,
      ymax = Mean_Germination + SE
    ),
    width = 0.1
  ) +
  theme_classic(base_size = 14) +
  labs(
    x = "Experimental soil",
    y = "Final germination (%)",
    colour = "Family group"
  )

p_germ_reaction

germ$FamilyGroup <- factor(
  substr(germ$Family, 1, 1),
  levels = c("O","L","M","H")
)

model_germ <- lmer(
  `Germination rate` ~
    ExperimentSoil *
    FamilyGroup +
    (1|Family),
  data = germ
)

Anova(model_germ, type = 2)

emmeans(
  model_germ,
  pairwise ~ FamilyGroup | ExperimentSoil,
  adjust = "tukey"
)

emmeans(
  model_germ,
  pairwise ~ ExperimentSoil | FamilyGroup,
  adjust = "tukey"
)
