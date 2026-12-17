# Install packages if needed
install.packages("readxl")
install.packages("ggplot2")
install.packages("dplyr")

library(readxl)
library(ggplot2)
library(dplyr)
library(scales)


# Read the Excel file
data <- read_excel("P:/07793_newLEAF/Workfiles/WP4/GlasshouseTrial_MasterSheet.xlsx",
                   sheet = "Pinus sylvestris")

mortality_family_soil <- data %>%
  group_by(`Family group final`, `Soil Final`, `Status 22/09/2025`) %>%
  summarise(Count = n(), .groups = "drop") %>%
  group_by(`Family group final`, `Soil Final`) %>%
  mutate(Proportion = Count / sum(Count)) %>%
  filter(`Status 22/09/2025` == "dead")   # keep only dead

# Set the order of Soil Final
mortality_family_soil$`Soil Final` <- factor(mortality_family_soil$`Soil Final`,
                                             levels = c("L", "M", "H"))

# Set the order of Family group final
mortality_family_soil$`Family group final` <- factor(mortality_family_soil$`Family group final`,
                                             levels = c("O", "H", "M", "L"))

ggplot(mortality_family_soil,
       aes(x = `Soil Final`, y = Proportion, fill = `Family group final`)) +
  geom_col(position = "dodge") +
  scale_y_continuous(labels = scales::percent) +
  labs(title = "Proportion Mortality by Family and Soil (Pinus sylvestris, 22/09/2025)",
       x = "Soil Final",
       y = "Proportion Dead",
       fill = "Family group final") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

library(dplyr)
library(ggplot2)
library(scales)

mortality_family_soil <- data %>%
  mutate(`Status 22/09/2025` = tolower(trimws(as.character(`Status 22/09/2025`)))) %>%
  group_by(`Family group final`, `Soil Final`, `Status 22/09/2025`) %>%
  summarise(Count = n(), .groups = "drop") %>%
  # make sure all Status levels exist
  tidyr::complete(`Family group final`, `Soil Final`, `Status 22/09/2025`, fill = list(Count = 0)) %>%
  group_by(`Family group final`, `Soil Final`) %>%
  mutate(Proportion = Count / sum(Count)) %>%
  ungroup() %>%
  filter(`Status 22/09/2025` == "dead")   # keep only dead, including 0

ggplot(mortality_family_soil,
       aes(x = `Family group final`, y = Proportion, fill = `Soil Final`)) +
  geom_col(position = "dodge") +
  scale_y_continuous(labels = percent_format()) +
  labs(title = "Proportion Mortality by Family and Soil (Pinus sylvestris, 22/09/2025)",
       x = "Family group final",
       y = "Proportion Dead",
       fill = "Soil Final") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))





