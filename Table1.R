# ==============================================================================
# Program name:   Table1.R
# Directory:      /udd/nhmad/DelporteMargaux_TIL_BC_09232026/
# Programmer(s):  Margaux Delporte
# Dates:          Created: 9/23/2026; Last updated: 9/23/2026
#
# Purpose:        Produces Table 1 and Supplementary Table 1. Presents
#                 participant characteristics (age at diagnosis, year of
#                 diagnosis, BMI, ER/PR/HER2/triple-negative status, stage,
#                 tumor grade, and treatment) by quartiles of each TIL measure.
#                 Kruskal-Wallis test for continuous variables; chi-square test
#                 for categorical. Outputs to table1_StrRegAr.xlsx (primary
#                 TIL density measure) and supp_tab1.xlsx (TIL % measure).
#
# Input files:
#   DataManip.R  -- sourced to produce mydata (see DataManip.R header)
#
# Study design:   Prospective cohort (NHS1 and NHS2 combined).
#
# Cohort follow-up period:
#   NHS1: 1976-December 2015; NHS2: 1989-December 2015.
#
# Case definition and selection:
#   Same as DataManip.R (Stage I-III, Quality > 0).
#
# Population selection:
#   All cases in mydata.
#
# Exclusions:     None additional beyond DataManip.R.
#
# Exposures (used to define table columns):
#   CalMn_nTILsCells2AnyStrRegAr  TIL density; quartile groups (Q1-Q4);
#                                  categorical grouping variable.
#   CalMn_nTILsCells2nAllStrCells  TIL %; quartile groups (Q1-Q4).
#   Quartiles defined within the full analytic sample using ntile(4).
#   Missing: not applicable (TIL data required for inclusion).
#
# Covariates (rows in Table 1):
#   agedx        Age at diagnosis; continuous; mean (SD).
#   bmi_dx       BMI at diagnosis; continuous; mean (SD).
#   yeardx       Year of diagnosis; continuous; mean (SD).
#   er_status    ER status; categorical (Negative/Positive/Missing); n (%).
#   pr_status    PR status; categorical; n (%).
#   her2_status  HER2 status; categorical; n (%).
#   tnt          Triple-negative status; categorical (No/Yes); n (%).
#   stage        Cancer stage; ordered categorical (I/II/III); n (%).
#   tumor_grade  Tumor grade; ordered categorical (1/2/3/Missing); n (%).
#   surg         Surgery; categorical (Yes/No-Unknown); n (%).
#   chemotx      Chemotherapy; categorical (Yes/No-Missing); n (%).
#   radiotx      Radiation therapy; categorical (Yes/No-Missing); n (%).
#   hormtx       Hormone therapy; categorical (Yes/No-Missing); n (%).
#
# Stratifiers:   Quartiles of each TIL measure.
#
# Statistical analyses:
#   gtsummary::tbl_summary with add_p():
#     Continuous variables: Kruskal-Wallis test.
#     Categorical variables: chi-square test.
#   Two tables produced (one per TIL measure).
#
# Output:         table1_StrRegAr.xlsx (TIL density quartiles)
#                 supp_tab1.xlsx       (TIL % quartiles)
# ==============================================================================
# install.packages("tableone")
library(tableone)
library(readr)
library(dplyr)
library(labelled)
library(gtsummary)
library(openxlsx)
options(bitmapType='cairo')
rm(list=ls())
#run R code to calculate weighed TIL scores
setwd("~/DelporteMargaux_TIL_BC_09232026")
source('DataManip.R')

NHSsurvival_subset <- mydata %>%
  mutate(
    # Molecular subtype with labels
    # ER status
    er_status = factor(er_status,
                       levels = c(0, 1, 2),
                       labels = c("Negative", "Positive", "Missing")),
    
    # HER2 status
    her2_status = factor(her2_status,
                         levels = c(0, 1, 2),
                         labels = c("Negative", "Positive", "Missing")),
    
    # PR status
     pr_status = factor(pr_status,
                       levels = c(0, 1, 2),
                       labels = c("Negative", "Positive", "Missing")),
    
    # Surgery
     surg = factor(surg,
                  levels = 1:3,
                  labels = c("Yes", "No/Unknown", "No/Unknown")),
    
    # Chemotherapy
    chemotx = factor(chemotx,
                     levels = 1:2,
                     labels = c("Yes", "No/Missing")),
    
    # Radiotherapy
    radiotx = factor(radiotx,
                     levels = 1:2,
                     labels = c("Yes", "No/Missing")),
    
    # Hormone therapy
     hormtx = factor(hormtx,
                    levels = 1:2,
                    labels = c("Yes", "No/Missing")),
    tnt = factor(tnt,
                    levels = 0:1,
                    labels = c("No", "Yes")),

    # Sort stage properly (0, 1, 2, 3, 4)
    stage = factor(stage, 
                   levels = c(0, 1, 2, 3, 4),
                   labels = c("Stage 0", "Stage I", "Stage II", "Stage III", "Stage IV"),
                   ordered = TRUE),
    
    # Sort tumor_grade properly (1, 2, 3, 4)
    tumor_grade = factor(tumor_grade,
                         levels = c(1, 2, 3,4),
                         labels = c("Grade 1", "Grade 2", "Grade 3",'Missing'),
                         ordered = TRUE),
    
  )
NHSsurvival_subset <- NHSsurvival_subset %>%
  set_variable_labels(
    agedx = "Age at diagnosis (years)",
    yeardx = "Year of diagnosis",
    bmi_dx = "BMI at diagnosis (kg/m²)",
    her2_status = "HER2 status",
    pr_status = "PR status",
    er_status = "ER status",
    tnt = "Triple-negative status",
    stage = "Cancer stage",
    tumor_grade = "Tumor grade",
    brcndeath = "Breast cancer death",
    death = "Death (any cause)",
    chemotx = "Chemotherapy",
    hormtx = "Hormone therapy",
    radiotx = "Radiation therapy",
    surg = "Surgery",
  )

make_table1_quartiles <- function(data, til_var) {
  
  data %>%
    mutate(
      quartile = ntile(.data[[til_var]], 4),
      quartile = factor(
        quartile,
        levels = 1:4,
        labels = paste0("Q", 1:4)
      )
    ) %>%
    select(
      quartile,
      agedx,
      bmi_dx,
      yeardx,
      er_status,
      pr_status,
      her2_status,
      tnt,
      stage,
      tumor_grade,
      surg,
      chemotx,
      radiotx,
      hormtx
    ) %>%
    tbl_summary(
      by = quartile,
      statistic = list(
        all_continuous() ~ "{mean} ({sd})",
        all_categorical() ~ "{n} ({p}%)"
      ),
      missing = "no"
    ) %>%
    add_p(
      test = list(
        all_continuous() ~ "kruskal.test",
        all_categorical() ~ "chisq.test"
      )
    ) %>%
    bold_labels() %>%
    modify_caption(
      paste0("**Table 1. Baseline characteristics by quartiles of ", til_var, "**")
    )
}

table1_list <- lapply(til_vars, function(x) {
  make_table1_quartiles(NHSsurvival_subset, x)
})

tab1 <- as.data.frame(table1_list[[1]])
tab2 <- as.data.frame(table1_list[[2]])

write.xlsx(tab1, file = "table1_StrRegAr.xlsx")
write.xlsx(tab2, file = "supp_tab1.xlsx")
