Install packages if needed
install.packages("readxl")
install.packages("ggplot2")
install.packages("dplyr")

library(readxl)
library(ggplot2)
library(dplyr)

# Read the Excel file
data <- read_excel("P:/07793_newLEAF/Workfiles/WP4/GlasshouseTrial_MasterSheet.xlsx",
                   sheet = "Tsuga heterophylla")

mortality_type <- data %>%
  group_by(Type, `Status 22/09/2025`) %>%
  summarise(Count = n(), .groups = "drop") %>%
  group_by(Type) %>%
  mutate(Proportion = Count / sum(Count)) %>%
  filter(`Status 22/09/2025` == "alive")   # keep only proportion dead


ggplot(mortality_type, aes(x = Type, y = Proportion, fill = Type)) +
  geom_col() +
  scale_y_continuous(labels = scales::percent) +
  labs(title = "Proportion alive by Type (Tsuga heterophylla, 22/09/2025)",
       x = "Type",
       y = "Proportion alive") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none")

mortality_type <- data %>%
  mutate(`Status 22/09/2025` = tolower(trimws(as.character(`Status 22/09/2025`)))) %>%
  group_by(Type, Provenance, `Status 22/09/2025`) %>%
  summarise(Count = n(), .groups = "drop") %>%
  # ensure all combinations exist
  tidyr::complete(Type, Provenance, `Status 22/09/2025`, fill = list(Count = 0)) %>%
  group_by(Type, Provenance) %>%
  mutate(Proportion = Count / sum(Count)) %>%
  ungroup() %>%
  filter(`Status 22/09/2025` == "alive")  # keep only alive

ggplot(mortality_type,
       aes(x = Type, y = Proportion, fill = Provenance)) +
  geom_col(position = "dodge") +
  scale_y_continuous(labels = percent_format()) +
  labs(title = "Proportion Alive by Type and Provenance (Tsuga heterophylla, 22/09/2025)",
       x = "Type",
       y = "Proportion Alive",
       fill = "Provenance") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
