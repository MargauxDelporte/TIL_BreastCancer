# ==============================================================================
# Program name:   Figure1.R
# Directory:      /udd/nhmad/DelporteMargaux_TIL_BC_09232026/
# Programmer(s):  Margaux Delporte
# Dates:          Created: 9/23/2026; Last updated: 9/23/2026
#
# Purpose:        Produces Figure 1. Displays the distribution of the two
#                 primary TIL measures (TIL density = CalMn_nTILsCells2AnyStrRegAr;
#                 TIL % = CalMn_nTILsCells2nAllStrCells) as boxplots separately
#                 for all breast cancers and by molecular subtype (TNBC,
#                 HR+/HER2+, HR-/HER2+, HR+/HER2-). Annotates each box with
#                 mean and median. Saves output as figure1.pdf.
#
# Input files:
#   DataManip.R  -- sourced to produce mydata (see DataManip.R header for
#                   full list of input files and variable definitions)
#
# Study design:   Prospective cohort (NHS1 and NHS2 combined).
#
# Cohort follow-up period:
#   NHS1: 1976-December 2015; NHS2: 1989-December 2015.
#
# Case definition and selection:
#   Same as DataManip.R. Subtype groups defined by ER, PR, and HER2 status;
#   cases with missing subtype information excluded from subtype-specific plots.
#
# Population selection:
#   All cases in mydata (Stage I-III, Quality > 0).
#   Subtype groups (tnt, pr/er, her2_status) defined from NHS survival data.
#
# Exclusions:     Cases with missing subtype variables excluded from
#                 subtype-specific panels; included in "All breast cancer" group.
#
# Exposures:
#   CalMn_nTILsCells2AnyStrRegAr_ns  TIL density; unscaled; continuous.
#   CalMn_nTILsCells2nAllStrCells_ns  TIL %; unscaled; continuous.
#   (Unscaled versions used for plotting to preserve interpretable units.)
#
# Covariates:     None. Descriptive figure only.
# Stratifiers:    Molecular subtype (TNBC, HR+/HER2+, HR-/HER2+, HR+/HER2-,
#                 All breast cancer).
#
# Statistical analyses: None. Descriptive only.
#
# Output:         figure1.pdf (8 x 6 inches, 300 dpi)
# ==============================================================================
## ===========================================================================
## Figure 1
## ===========================================================================
rm(list=ls())
library(dplyr)
library(tidyr)
library(ggplot2)
setwd("~/DelporteMargaux_TIL_BC_09232026")
source('DataManip.R')


# Create subtype-specific datasets
plot_data_subtypes <- mydata %>%
  mutate(
    Group = case_when(
      tnt == 1 ~ "TNBC",
      (pr == 1 | er == 1) & her2_status == 1 ~ "HR+/HER2+",
      pr == 0 & er == 0 & her2_status == 1 ~ "HR-/HER2+",
      (pr == 1 | er == 1) & her2_status == 0 ~ "HR+/HER2-",
      pr == 0 & er == 0 & her2_status == 0 ~ "HR-/HER2-",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(Group))

# Add "All breast cancer" group
plot_data_all <- mydata %>%
  mutate(Group = "All breast cancer")

# Combine datasets
plot_data <- bind_rows(plot_data_all, plot_data_subtypes) %>%
  select(
    id,
    Group,
    CalMn_nTILsCells2AnyStrRegAr_ns,
    CalMn_nTILsCells2nAllStrCells_ns
  ) %>%
  pivot_longer(
    cols = starts_with("CalMn"),
    names_to = "TIL_measure",
    values_to = "TIL_value"
  )

# Set plotting order
plot_data$Group <- factor(
  plot_data$Group,
  levels = c(
    "All breast cancer",
    "TNBC",
    "HR+/HER2+",
    "HR-/HER2+",
    "HR+ HER2-",
    "HR- HER2-"
  )
)

# Calculate mean and median values
summary_stats <- plot_data %>%
  group_by(Group, TIL_measure) %>%
  summarise(
    mean_value = mean(TIL_value, na.rm = TRUE),
    median_value = median(TIL_value, na.rm = TRUE),
    .groups = "drop"
  )

# Set facet order
plot_data$TIL_measure <- factor(
  plot_data$TIL_measure,
  levels = c(
    "CalMn_nTILsCells2AnyStrRegAr_ns",
    "CalMn_nTILsCells2nAllStrCells_ns"
  )
)

summary_stats$TIL_measure <- factor(
  summary_stats$TIL_measure,
  levels = c(
    "CalMn_nTILsCells2AnyStrRegAr_ns",
    "CalMn_nTILsCells2nAllStrCells_ns"
  )
)

# Facet labels
til_labels <- c(
  "CalMn_nTILsCells2AnyStrRegAr_ns" = "calMeanAnyStroma",
  "CalMn_nTILsCells2nAllStrCells_ns" = "calMeanAllStroma"
)
subtype_labels <- c(
  "All breast cancer" = "All"
)

p <- ggplot(plot_data, aes(x = Group, y = TIL_value)) +
  geom_boxplot(outlier.alpha = 0.4) +
  
  stat_summary(
    fun = mean,
    geom = "point",
    shape = 18,
    size = 3
  ) +
  
  geom_text(
    data = summary_stats,
    aes(
      y = median_value,
      label = paste0(
        "Mean=", round(mean_value, 2),
        "\nMed=", round(median_value, 2)
      )
    ),
    vjust = -0.4,
    size = 3
  ) +
  
  facet_wrap(
    ~ TIL_measure,
    scales = "free_y",
    labeller = labeller(
      TIL_measure = c(
        "CalMn_nTILsCells2AnyStrRegAr_ns" = "TIL density",
        "CalMn_nTILsCells2nAllStrCells_ns" = "TIL %"
      )
    )
  ) +
  
  scale_x_discrete(labels = subtype_labels) +
  
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  ) +
  
  labs(
    x = "Breast cancer subtype",
    y = "TIL value",
    title = ""
  )

ggsave("figure1.pdf", plot = p, width = 8, height = 6, units = "in", dpi = 300)

