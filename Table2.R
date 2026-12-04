# ==============================================================================
# Program name:   Table2.R
# Directory:      /udd/nhmad/DelporteMargaux_TIL_BC_09232026/
# Programmer(s):  Margaux Delporte
# Dates:          Created: 9/23/2026; Last updated: 10/12/2026
#
# Purpose:        Produces Table 2 and Supplementary Table 2. Examines the
#                 association between TIL measures (binarized at an optimized
#                 cutoff) and breast cancer survival outcomes (progression-free
#                 interval [PFI] and breast cancer death) using Cox proportional
#                 hazards models, overall and by molecular subtype. Cutoff
#                 selection uses the likelihood-ratio chi-square statistic from
#                 an univariate Cox model across a grid of candidate cutoffs.
#                 Reports HR, 95% CI, p-value, C-index, and log-rank statistic
#                 for univariable, age-adjusted, and multivariable models.
#                 Outputs: tab2.xlsx (age-adjusted and multivariable models)
#                 and supp_Tab2.xlsx (all models including univariable).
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
#   Same as DataManip.R. Subtype-specific analyses use subsets defined by
#   ER, PR, and HER2 status: All BC, HR+/HER2-, HR+/HER2+, HR-/HER2+, TNBC.
#
# Population selection:
#   All cases in mydata (Stage I-III, Quality > 0). Subtype subsets defined
#   from NHSsurvival data (ER, PR, HER2 status).
#
# Exclusions:     Cases with missing survival time or event status excluded
#                 by survival package internally.
#
# Exposures:
#   CalMn_nTILsCells2AnyStrRegAr_med  TIL density binarized at optimized
#                                      cutoff (Low vs. High); categorical.
#                                      Cutoff selected per group and endpoint
#                                      by maximizing age-adjusted log-rank
#                                      chi-square over candidate values.
#                                      Missing: not applicable (Quality filter).
#   CalMn_nTILsCells2nAllStrCells_med  TIL % binarized at optimized cutoff;
#                                      same cutoff-selection procedure.
#
# Covariates (in multivariable models):
#   agedx        Age at diagnosis (years); continuous; included in all models
#                except univariable.
#   stage        Cancer stage (I/II/III); categorical.
#   grade        Tumor grade (1/2/3); categorical; missing excluded.
#   er           ER status (0/1); binary; used in subtype-stratified analyses.
#   surg         Surgery (1/2); binary.
#   chemotx      Chemotherapy (1/2); binary.
#   radiotx      Radiation therapy (1/2); binary.
#   hormtx       Hormone therapy (1/2); binary.
#   nhs          Cohort (1=NHS1, 2=NHS2); used as stratum in stratified models.
#
# Stratifiers:   Molecular subtype groups (see Groups list in script).
#                Cox models stratified by nhs cohort (strata(nhs)).
#
# Statistical analyses:
#   Cox proportional hazards regression (survival::coxph):
#     Endpoints: PFI (pfi_time, pfi_event) and breast cancer death
#                (time, brcndeath).
#     Models: (1) Univariable (TIL measure only, no covariate adjustment),
#             (2) Age-adjusted (TIL + agedx), (3) Multivariable (TIL +
#             agedx + stage + grade + surg + chemotx + radiotx + hormtx).
#     Cutoff selection: likelihood-ratio chi-square from age-adjusted Cox
#                model across a grid of candidate TIL cutoffs; best cutoff
#                maximizes chi-square (log-rank statistic).
#     C-index computed via concordance() from the survival package.
#     All models stratified by NHS cohort: strata(nhs).
#
# Output:         tab2.xlsx       (age-adjusted and multivariable models only)
#                 supp_Tab2.xlsx  (all models including univariable with
#                                  log-rank statistic and optimal cutoff)
# ==============================================================================
#load libraries
library(purrr)
library(tibble)
library(haven)
library(dplyr)
library(tidyr)
library(ggplot2)
library(readr)
library(ggpubr)
library(survival)
library(openxlsx)

options(bitmapType='cairo')
rm(list=ls())
#run R code to calculate weighed TIL scores
setwd("~/DelporteMargaux_TIL_BC_09232026")
source('DataManip.R')


## =========================
## 1. Groups
## =========================
groups <- list(
  "All BC" = mydata,
  "HR+ HER2-" = subset(mydata, (mydata$pr == 1 | mydata$er == 1) & mydata$her2_status == 0),
  "HR+ HER2+" = subset(mydata, (mydata$pr == 1 | mydata$er == 1) & mydata$her2_status == 1),
  "HR- HER2+" = subset(mydata, (mydata$pr == 0 & mydata$er == 0) & mydata$her2_status == 1),
  "TNBC" = subset(mydata, mydata$tnt == 1)
)


## =========================
## 2. Create cutoff-based binary vars within each group
## =========================

add_group_specific_til_factors <- function(dat, mycutoff) {
  
  med_any <- mycutoff
  med_all <- mycutoff
  
  dat <- dat %>%
    mutate(
      CalMn_nTILsCells2AnyStrRegAr_med = case_when(
        is.na(CalMn_nTILsCells2AnyStrRegAr_ns) ~ NA_character_,
        CalMn_nTILsCells2AnyStrRegAr_ns < med_any ~ "Low",
        TRUE ~ "High"
      ),
      CalMn_nTILsCells2nAllStrCells_med = case_when(
        is.na(CalMn_nTILsCells2nAllStrCells_ns) ~ NA_character_,
        CalMn_nTILsCells2nAllStrCells_ns < med_all ~ "Low",
        TRUE ~ "High"
      )
    ) %>%
    mutate(
      CalMn_nTILsCells2AnyStrRegAr_med =
        factor(CalMn_nTILsCells2AnyStrRegAr_med, levels = c("Low", "High")),
      CalMn_nTILsCells2nAllStrCells_med =
        factor(CalMn_nTILsCells2nAllStrCells_med, levels = c("Low", "High"))
    )
  
  attr(dat, "med_any") <- med_any
  attr(dat, "med_all") <- med_all
  
  dat
}

til_vars <- c(
  "CalMn_nTILsCells2AnyStrRegAr_med",
  "CalMn_nTILsCells2nAllStrCells_med"
)

## =========================
## 3. Cox + age-adjusted cutoff-selection helper
## =========================

# Select cutoffs using the added value of the dichotomized TIL variable
# in an univariate Cox model
#
# The likelihood-ratio chi-square statistic is used as the cutoff-selection
# statistic. A larger value means that the TIL split adds more information
# after adjustment for age.
compute_univariable_cutoff_score <- function(data, var1, time_var, event_var) {
  
  vars_needed <- c(time_var, event_var, var1)
  dat <- data[, vars_needed, drop = FALSE]
  dat <- na.omit(dat)
  dat[[var1]] <- droplevels(dat[[var1]])
  
  if (nrow(dat) == 0 || length(unique(dat[[var1]])) < 2 ||
      sum(dat[[event_var]] == 1, na.rm = TRUE) == 0) {
    return(list(stat = NA_real_, pvalue = NA_real_))
  }
  
  form_uni <- as.formula(
    paste0("Surv(", time_var, ", ", event_var, ") ~ ", var1)
  )
  
  fit <- tryCatch(coxph(form_uni, data = dat), error = function(e) NULL)
  if (is.null(fit)) return(list(stat = NA_real_, pvalue = NA_real_))
  
  s <- summary(fit)
  lr <- s$logtest  # named vector: test, df, pvalue -- LR test vs null model
  
  list(stat = as.numeric(lr["test"]), pvalue = as.numeric(lr["pvalue"]))
}

fit_one_cox <- function(data, formula_obj, var1, model_label, event_var,
                        cutoff_stat = NA_real_, cutoff_pvalue = NA_real_) {
  
  vars_needed <- all.vars(formula_obj)
  dat <- data[, vars_needed, drop = FALSE]
  dat <- na.omit(dat)
  
  if (nrow(dat) == 0 || sum(dat[[event_var]] == 1, na.rm = TRUE) == 0) {
    return(tibble(
      Variable = var1,
      Contrast = NA_character_,
      Model = model_label,
      HR = NA_real_,
      Lower_CI = NA_real_,
      Upper_CI = NA_real_,
      P_value = NA_real_,
      C_index = NA_real_,
      C_index_lower = NA_real_,
      C_index_upper = NA_real_,
      Cutoff_stat = cutoff_stat,
      Cutoff_pvalue = cutoff_pvalue
    ))
  }
  
  fit <- tryCatch(
    coxph(formula_obj, data = dat),
    error = function(e) NULL
  )
  
  if (is.null(fit)) {
    return(tibble(
      Variable = var1,
      Contrast = NA_character_,
      Model = model_label,
      HR = NA_real_,
      Lower_CI = NA_real_,
      Upper_CI = NA_real_,
      P_value = NA_real_,
      C_index = NA_real_,
      C_index_lower = NA_real_,
      C_index_upper = NA_real_,
      Cutoff_stat = cutoff_stat,
      Cutoff_pvalue = cutoff_pvalue
    ))
  }
  
  s <- summary(fit)
  
  coef_tab <- as.data.frame(s$coefficients)
  coef_tab$Contrast <- rownames(coef_tab)
  
  ci_tab <- as.data.frame(s$conf.int)
  ci_tab$Contrast <- rownames(ci_tab)
  ci_tab <- ci_tab[, c("Contrast", "lower .95", "upper .95"), drop = FALSE]
  
  out <- dplyr::left_join(coef_tab, ci_tab, by = "Contrast") %>%
    dplyr::filter(grepl(paste0("^", var1), Contrast)) %>%
    dplyr::transmute(
      Variable = var1,
      Contrast = sub(paste0("^", var1), "", Contrast),
      Model = model_label,
      HR = .data[["exp(coef)"]],
      Lower_CI = .data[["lower .95"]],
      Upper_CI = .data[["upper .95"]],
      P_value = .data[["Pr(>|z|)"]],
      C_index = as.numeric(s$concordance[1]),
      C_index_lower = as.numeric(s$concordance[1] - 1.96 * s$concordance[2]),
      C_index_upper = as.numeric(s$concordance[1] + 1.96 * s$concordance[2]),
      Cutoff_stat = cutoff_stat,
      Cutoff_pvalue = cutoff_pvalue
    )
  
  if (nrow(out) == 0) {
    out <- tibble(
      Variable = var1,
      Contrast = NA_character_,
      Model = model_label,
      HR = NA_real_,
      Lower_CI = NA_real_,
      Upper_CI = NA_real_,
      P_value = NA_real_,
      C_index = as.numeric(s$concordance[1]),
      C_index_lower = as.numeric(s$concordance[1] - 1.96 * s$concordance[2]),
      C_index_upper = as.numeric(s$concordance[1] + 1.96 * s$concordance[2]),
      Cutoff_stat = cutoff_stat,
      Cutoff_pvalue = cutoff_pvalue
    )
  }
  
  out
}

fit_models <- function(data, var1, time_var, event_var) {
  
  cutoff_score <- compute_univariable_cutoff_score(
    data, var1 = var1, time_var = time_var, event_var = event_var
  )
  
  form_uni <- as.formula(paste0("Surv(", time_var, ", ", event_var, ") ~ ", var1))
  
  res_uni <- fit_one_cox(
    data = data, formula_obj = form_uni, var1 = var1,
    model_label = "Univariable", event_var = event_var,
    cutoff_stat = cutoff_score$stat,
    cutoff_pvalue = cutoff_score$pvalue
  )
  
  form_uni_age <- as.formula(paste0("Surv(", time_var, ", ", event_var, ") ~ agedx + ", var1))
  
  res_uni_age <- fit_one_cox(
    data = data, formula_obj = form_uni_age, var1 = var1,
    model_label = "Age adjusted", event_var = event_var,
    cutoff_stat = NA_real_,     # no longer the selection stat
    cutoff_pvalue = NA_real_
  )
  
  form_multi <- as.formula(paste0(
    "Surv(", time_var, ", ", event_var, ") ~ ",
    var1, " + grade + stage + agedx + yeardx + bmi_dx+surg+chemotx+radiotx+hormtx"
  ))
  
  res_multi <- fit_one_cox(
    data = data, formula_obj = form_multi, var1 = var1,
    model_label = "Multivariable", event_var = event_var,
    cutoff_stat = NA_real_, cutoff_pvalue = NA_real_
  )
  
  bind_rows(res_uni, res_uni_age, res_multi)
}
## =========================
## 4. Run within one group
## =========================

run_group_models <- function(dat, group_name, til_vars, time_var, event_var, endpoint_name, mycutoff) {
  
  dat <- add_group_specific_til_factors(dat, mycutoff)
  
  N <- nrow(dat)
  Events <- sum(dat[[event_var]] == 1, na.rm = TRUE)
  res <- map_dfr(til_vars, ~fit_models(dat, var1 = .x, time_var = time_var, event_var = event_var))
  res %>%
    mutate(
      Group = group_name,
      Endpoint = endpoint_name,
      N = N,
      Events = Events,
      Cutoff = mycutoff,
      `HR (95% CI)` = ifelse(
        is.na(HR),
        NA_character_,
        sprintf("%.2f (%.2f, %.2f)", HR, Lower_CI, Upper_CI)
      ),
      `P-value` = ifelse(
        is.na(P_value),
        NA_character_,
        ifelse(P_value < 0.001, "<0.001", sprintf("%.3f", P_value))
      ),
      `C-index (95% CI)` = ifelse(
        is.na(C_index),
        NA_character_,
        sprintf("%.3f (%.3f, %.3f)",
                C_index, C_index_lower, C_index_upper)
      ),
      `cutoff statistic` = ifelse(
        is.na(Cutoff_stat),
        NA_character_,
        sprintf("%.2f", Cutoff_stat)
      ),
      `cutoff P-value` = ifelse(
        is.na(Cutoff_pvalue),
        NA_character_,
        ifelse(Cutoff_pvalue < 0.001,
               "<0.001",
               sprintf("%.3f", Cutoff_pvalue))
      )
    )
}


## =========================
## Evaluate candidate cutoffs for PFI
## =========================
cutoffs <- seq(0.01, 0.80, by = 0.01)

# Use an explicitly named argument (current_cutoff) instead of the nested .x
# pronoun. This makes it unambiguous which candidate cutoff is being stored.
final_table_pfi_all_cutoffs <- map_dfr(
  cutoffs,
  function(current_cutoff) {
    imap_dfr(
      groups,
      function(dat, group_name) {
        run_group_models(
          dat = dat,
          group_name = group_name,
          til_vars = til_vars,
          time_var = "pfi_time",
          event_var = "pfi_event",
          endpoint_name = "PFI",
          mycutoff = current_cutoff
        )
      }
    )
  }
)

# These checks fail immediately if an old/stale object or a nonnumeric cutoff
# column is accidentally used.
stopifnot(
  is.numeric(final_table_pfi_all_cutoffs$Cutoff),
  !all(is.na(final_table_pfi_all_cutoffs$Cutoff))
)

# Select the cutoff that maximizes the univariable likelihood-ratio statistic.
best_pfi_cutoffs <- final_table_pfi_all_cutoffs %>%
  filter(
    Model == "Univariable",
    !is.na(Cutoff),
    !is.na(Cutoff_stat),
    !Upper_CI==Inf
  ) %>%
  group_by(Group, Variable) %>%
  slice_max(order_by = Cutoff_stat, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(Group, Variable, Cutoff, Cutoff_stat, Cutoff_pvalue)

best_pfi <- final_table_pfi_all_cutoffs %>%
  inner_join(
    best_pfi_cutoffs %>% select(Group, Variable, Cutoff),
    by = c("Group", "Variable", "Cutoff")
  )


## =========================
## 7. Evaluate candidate cutoffs for breast cancer death
## =========================

final_table_surv_all_cutoffs <- map_dfr(
  cutoffs,
  function(current_cutoff) {
    imap_dfr(
      groups,
      function(dat, group_name) {
        run_group_models(
          dat = dat,
          group_name = group_name,
          til_vars = til_vars,
          time_var = "time",
          event_var = "brcndeath",
          endpoint_name = "Breast cancer death",
          mycutoff = current_cutoff
        )
      }
    )
  }
)

# Select the cutoff that maximizes the age-adjusted likelihood-ratio statistic.
best_surv_cutoffs <- final_table_surv_all_cutoffs %>%
  filter(
    Model == "Univariable",
    !is.na(Cutoff),
    !is.na(Cutoff_stat),
    !Upper_CI==Inf
  ) %>%
  group_by(Group, Variable) %>%
  slice_max(order_by = Cutoff_stat, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(Group, Variable, Cutoff, Cutoff_stat, Cutoff_pvalue)

best_surv <- final_table_surv_all_cutoffs %>%
  inner_join(
    best_surv_cutoffs %>% select(Group, Variable, Cutoff),
    by = c("Group", "Variable", "Cutoff")
  )

## =========================
## 8. Create final_table
## =========================
final_table <- bind_rows(best_pfi, best_surv) %>%
  mutate(
    Endpoint = case_when(
      Endpoint == "Breast cancer death" ~ "BC death",
      TRUE ~ Endpoint
    ),
    Variable = case_when(
      Variable == "CalMn_nTILsCells2AnyStrRegAr_med" ~ "TILdensity",
      Variable == "CalMn_nTILsCells2nAllStrCells_med" ~ "TIL%",
      TRUE ~ Variable
    ),  
    Group = factor(
      Group,
      levels = c(
        "All BC",
        "HR+ HER2-",
        "HR+ HER2+",
        "HR- HER2+",
        "TNBC"
      )
    ),
    Endpoint = factor(
      Endpoint,
      levels = c("PFI", "BC death")
    ),
    Variable = factor(
      Variable,
      levels = c("TILdensity", "TIL%")
    ),
    Model = factor(
      Model,
      levels = c(
        "Univariable",
        "Age adjusted",
        "Multivariable"
      )
    ),
    Cutoff = round(as.numeric(Cutoff), 2)
  ) %>%
  arrange(Group, Endpoint, Variable, Model) %>%
  transmute(
    Endpoint = as.character(Endpoint),
    Group = as.character(Group),
    N,
    Events,
    Variable = as.character(Variable),
    Cutoff,
    Model = as.character(Model),
    `HR (95% CI)`,
    `P-value`,
    `C-index (95% CI)`,
    `Log-rank statistic` = ifelse(
      Model == "Univariable" & !is.na(Cutoff_stat),
      sprintf("%.2f", Cutoff_stat),
      NA_character_
    ),
    `Log-rank P-value` = case_when(
      Model != "Univariable" ~ NA_character_,
      is.na(Cutoff_pvalue) ~ NA_character_,
      Cutoff_pvalue < 0.001 ~ "<0.001",
      TRUE ~ sprintf("%.3f", Cutoff_pvalue)
    )
  )

tab2=subset(final_table,final_table$Model%in%c("Age adjusted","Multivariable"))
tab2 <- tab2[, -c(ncol(tab2)-1, ncol(tab2))]

write.xlsx(tab2, file = "tab2.xlsx")
write.xlsx(final_table, file = "supp_Tab2.xlsx")

