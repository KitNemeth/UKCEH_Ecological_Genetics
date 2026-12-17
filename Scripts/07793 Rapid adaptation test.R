# =========================
# Libraries
# =========================
library(dplyr)
library(ggplot2)
library(lme4)
library(car)
library(emmeans)
library(effectsize)
library(readxl)

# =========================
# Load data
# =========================

df <- read_excel(
  "P:/07793_newLEAF/Workfiles/WP4/RapidAdaptationTrial_MasterSheet.xlsx",
  sheet = "Pinus sylvestris"
)

colnames(df)
head(df)



# =========================
# Summary stats for plots
# =========================

summary_df <- df %>%
  group_by(`Soil Final`, `Family group final`) %>%
  summarise(
    mean_growth = mean(Growth_Height, na.rm = TRUE),
    se_growth = sd(Growth_Height, na.rm = TRUE)/sqrt(n()),
    mean_SR = mean(SR, na.rm = TRUE),
    se_SR = sd(SR, na.rm = TRUE)/sqrt(n()),
    .groups = "drop"
  )

# =========================
# Plots (clean, no p-values)
# =========================
setwd("P:/07793_newLEAF/Workfiles/WP4/Rapid adaptation(SP)/Figures")

p <- ggplot(summary_df, aes(x = `Family group final`, y = mean_growth, fill = `Family group final`)) +
  geom_col(width = 0.8) +
  geom_errorbar(aes(ymin = mean_growth - se_growth, ymax = mean_growth + se_growth), width = 0.2) +
  facet_wrap(~ `Soil Final`, nrow = 1) +
  labs(
    y = "Height Growth 2024–2025 (mm)",
    x = "Family group"
  ) +
  theme_minimal(base_size = 14) +
  theme(legend.position = "none")

ggsave("Height.svg", p, width = 6, height = 4)

ggplot(summary_df, aes(x = `Family group final`, y = mean_SR, fill = `Family group final`)) +
  geom_col(width = 0.8) +
  geom_errorbar(aes(ymin = mean_SR - se_SR, ymax = mean_SR + se_SR), width = 0.2) +
  facet_wrap(~ `Soil Final`, nrow = 1) +
  labs(
    y = "Shoot-to-root ratio (S:R)",
    x = "Family group"
  ) +
  theme_minimal(base_size = 14) +
  theme(legend.position = "none")

p <- ggplot(summary_df, aes(
  x = `Soil Final`,
  y = mean_growth,
  group = `Family group final`,
  colour = `Family group final`
)) +
  geom_line(size = 1) +
  geom_point(size = 3) +
  geom_errorbar(aes(
    ymin = mean_growth - se_growth,
    ymax = mean_growth + se_growth
  ), width = 0.1) +
  labs(
    x = "Soil fertility",
    y = "Height Growth 2024–2025 (mm)",
    colour = "Family group"
  ) +
  theme_minimal(base_size = 14)

ggsave("growth_reactionnorms.svg", p, width = 6, height = 4)


p <- ggplot(summary_df, aes(
  x = `Soil Final`,
  y = mean_SR,
  group = `Family group final`,
  colour = `Family group final`
)) +
  geom_line(size = 1) +
  geom_point(size = 3) +
  geom_errorbar(aes(
    ymin = mean_SR - se_SR,
    ymax = mean_SR + se_SR
  ), width = 0.1) +
  labs(
    x = "Soil fertility",
    y = "Shoot-to-root ratio (S:R)",
    colour = "Family group"
  ) +
  theme_minimal(base_size = 14)

ggsave("ShootRoot_reactionnorms.svg", p, width = 6, height = 4)


# Growth vs SR
p <- ggplot(df, aes(x = SR, y = Growth_Height)) +
  geom_point(alpha = 0.5) +
  geom_smooth(method = "lm", colour = "black") +
  labs(x = "Shoot-to-root ratio (S:R)", y = "Height Growth 2024–2025 (mm)") +
  theme_minimal()

ggsave("SRvsGrowth.svg", p, width = 6, height = 4)


# Growth vs RMF
ggplot(df, aes(x = RMF, y = Growth_Height)) +
  geom_point(alpha = 0.5) +
  geom_smooth(method = "lm", colour = "black") +
  labs(x = "Root mass fraction (RMF)", y = "Height Growth 2024–2025 (mm)") +
  theme_minimal()


#Needle length

df <- df %>%
  mutate(`Mean needle length (mm)` =
           (`Needle length 1 (mm)` + `Needle length 2 (mm)`) / 2)
