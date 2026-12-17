# Install packages if needed
install.packages("readxl")
install.packages("ggplot2")
install.packages("dplyr")

library(readxl)
library(ggplot2)
library(dplyr)

# Read the Excel file
data <- read_excel("P:/07793_newLEAF/Workfiles/WP4/GlasshouseTrial_MasterSheet.xlsx",
                   sheet = "Pinus contorta")

mortality_type <- data %>%
  group_by(Type, `Status 22/09/2025`) %>%
  summarise(Count = n(), .groups = "drop") %>%
  group_by(Type) %>%
  mutate(Proportion = Count / sum(Count)) %>%
  filter(`Status 22/09/2025` == "dead")   # keep only proportion dead

ggplot(mortality_type, aes(x = Type, y = Proportion, fill = Type)) +
  geom_col() +
  scale_y_continuous(labels = scales::percent) +
  labs(title = "Proportion Dead by Type (Pinus contorta, 22/09/2025)",
       x = "Type",
       y = "Proportion Dead") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none")

# Standardize status columns
data <- data %>%
  mutate(
    status_early = tolower(trimws(as.character(Status))),
    status_late  = tolower(trimws(as.character(`Status 22/09/2025`))),
    mortality_category = case_when(
      status_early == "dead"                     ~ "Dead 19/02/2024",
      status_early == "alive" & status_late=="dead"  ~ "Dead 22/09/2025",
      status_early == "alive" & status_late=="alive" ~ "Alive",
      TRUE ~ NA_character_
    )
  )

mortality_summary <- data %>%
  group_by(Type, mortality_category) %>%
  summarise(Count = n(), .groups = "drop") %>%
  tidyr::complete(Type, mortality_category, fill = list(Count = 0)) %>%
  group_by(Type) %>%
  mutate(Proportion = Count / sum(Count)) %>%
  ungroup()


# Keep only the dead categories
mortality_dead <- mortality_summary %>%
  filter(mortality_category %in% c("Dead 19/02/2024","Dead 22/09/2025"))

# Set the order of Soil Final
mortality_dead$`mortality_category` <- factor(mortality_dead$`mortality_category`,
                                             levels = c("Dead 22/09/2025","Dead 19/02/2024"))
# Plot
ggplot(mortality_dead,
       aes(x = Type, y = Proportion, fill = mortality_category)) +
  geom_col(position = "stack") +
  scale_y_continuous(labels = percent_format()) +
  labs(title = "Proportion Dead in Pinus contorta",
       x = "Type",
       y = "Proportion Dead",
       fill = "Mortality Category") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
