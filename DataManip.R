# ==============================================================================
# Program name:   DataManip.R
# Directory:      /udd/nhmad/DelporteMargaux_TIL_BC_09232026/
# Programmer(s):  Margaux Delporte
# Dates:          Created: 9/23/2026; Last updated: 10/11/2026
#
# Purpose:        Reads the NHS survival CSV (NHSsurvival012026.csv, exported
#                 by Combinedsurvival.sas) and the SAS dataset of AI-derived
#                 TIL scores (singles_results.sas7bdat, from MainData.sas).
#                 Merges the two datasets by NHS ID, recodes covariates, scales
#                 TIL exposures, and applies exclusion criteria. Produces the
#                 analytic object 'mydata' sourced by Figure1.R, Table1.R, and
#                 Table2.R via source('DataManip.R').
#
# Input files:
#   NHSsurvival012026.csv
#     -- exported by Combinedsurvival.sas; NHS1 and NHS2 combined breast cancer
#        survival data with covariates and tumor characteristics
#   /udd/nhmad/DelporteMargaux_TIL_BC_09232026/singles_results.sas7bdat
#     -- AI-derived TIL scores per TMA ROI (from MainData.sas)
#
# Study design:   Prospective cohort (NHS1 and NHS2 combined).
#
# Cohort follow-up period:
#   NHS1: 1976-December 2015; NHS2: 1989-December 2015.
#
# Case definition and selection:
#   Invasive breast cancer (Stage I-III) with available TMA tissue in batch
#   td4139 and Quality score > 0. Stage 0 (DCIS) and Stage IV excluded.
#   Variable for cases: mydata (all rows after exclusions).
#
# Population selection:
#   Breast cancer cases with TMA tissue in sample_IDs.csv AND Quality > 0 in
#   singles_results. Merged to NHS survival data by NHS ID.
#
# Exclusions:
#   singles_results: Quality <= 0 excluded.
#   mydata: Stage 0 (invasive=5 equivalent) and Stage 4 excluded.
#
# Exposures:
#   CalMn_nTILsCells2AnyStrRegAr  TIL density (calibrated mean TIL cells per
#                                  any stromal region area). Continuous; scaled
#                                  to mean=0, SD=1 for models. Unscaled version
#                                  retained as CalMn_nTILsCells2AnyStrRegAr_ns.
#                                  Weighted mean across ROIs (weight=n_salient_rois).
#                                  Missing: cases with no valid ROI excluded via
#                                  Quality filter.
#   CalMn_nTILsCells2nAllStrCells  TIL percentage (calibrated mean TIL cells /
#                                  all stromal cells). Same processing as above.
#
# Covariates:
#   agedx        Age at diagnosis (years); continuous; from NHS survival data.
#   bmi_dx       BMI at diagnosis (kg/m2); continuous; from questionnaire cycle
#                prior to diagnosis; missing carried forward up to 2 cycles.
#   yeardx       Calendar year of diagnosis; continuous; derived from ydx.
#                Cases with missing yeardx excluded (is.na filter).
#   er           ER status; 0=negative, 1=positive; er_status==2 set to NA.
#   her2         HER2 status; 0=negative, 1=positive; her2_status==2 set to NA.
#   pr           PR status; 0=negative, 1=positive; pr_status==2 set to NA.
#   grade        Tumor grade; 1-3; tumor_grade==4 set to NA.
#   stage        Cancer stage; 1-3 (stage 0 and 4 excluded).
#   surg         Surgery; 1=yes, 2=no/missing; unknown (3) recoded to 1 (yes).
#   chemotx      Chemotherapy; 1=yes, 2=no/missing.
#   radiotx      Radiation therapy; 1=yes, 2=no/missing.
#   hormtx       Hormone therapy; 1=yes, 2=no/missing.
#   tnt          Triple-negative status; 0/1; binary.
#   nhs          Cohort indicator; 1=NHS1, 2=NHS2.
#   pfi_event    Progression-free interval event (any of: breast cancer death,
#                recurrence, distant recurrence); 0/1; binary.
#   pfi_time     Time to first PFI event (months); continuous.
#
# Stratifiers:   nhs (cohort) used as stratifier in Cox models (Table2.R).
#
# Statistical analyses:
#   Pearson/Spearman correlation between the two TIL measures.
#
# Comments:
#   This script is intended to be run via source('DataManip.R') from within
#   Figure1.R, Table1.R, and Table2.R. setwd() must point to the program
#   directory. Output object: mydata.
# ==============================================================================
##pair with own derived covariates
library(haven)
library(dplyr)
library(tidyr)
library(readr)
setwd("~/DelporteMargaux_TIL_BC_09232026")
rm(list=ls())

####################################
#######Covariate data###############
#####################################
NHSsurvival012026 <- read.csv("~/DelporteMargaux_TIL_BC_09232026/NHSsurvival012026.csv")

NHSsurvival012026$yeardx=ifelse(NHSsurvival012026$ydx<50, NHSsurvival012026$ydx+2000, NHSsurvival012026$ydx+1900)
NHSsurvival012026 = NHSsurvival012026[!is.na(NHSsurvival012026$yeardx), ]

NHSsurvival_subset <- NHSsurvival012026 %>%
  mutate(
    # PFI event: Any progression (recurrence or death)
    pfi_event = case_when(
      brcndeath == 1 ~ 1,           # Breast cancer death
      recur == 1 ~ 1,                # Any recurrence
      distrecur == 1 ~ 1,            # Distant recurrence
      TRUE ~ 0
    ),
    
    # PFI time: Time to FIRST event
    pfi_time = pmin(
      ifelse(brcndeath == 1, time, NA),
      ifelse(recur == 1, recurtime, NA),
      ifelse(distrecur == 1, distrecurtime, NA),
      time,  # Follow-up time if no event
      na.rm = TRUE
    )
  )

####################################
#######Main data####################
#####################################
singles_results <- read_sas("/udd/nhmad/DelporteMargaux_TIL_BC_09232026/singles_results.sas7bdat",NULL)

#use samples with quality score 1 or higher
singles_results<-subset(singles_results,singles_results$Quality>0)


til_vars <- c("CalMn_nTILsCells2AnyStrRegAr","CalMn_nTILsCells2nAllStrCells")

results_by_id <- singles_results %>%
  group_by(id) %>%
  summarise(
    # weighted mean for all numeric columns EXCEPT the id
    across(
      where(is.numeric) & !matches("^id$"),
      ~ weighted.mean(.x, w = n_salient_rois, na.rm = TRUE)
    ),
    .groups = "drop"
  )


####################################
#######Merge data###################
#####################################
mydata=merge(results_by_id, 
             NHSsurvival_subset,
             by.x = "id",
             by.y = "id")

#recode variables
mydata$grade=ifelse(mydata$tumor_grade==4,NA,mydata$tumor_grade)
mydata$her2=ifelse(mydata$her2_status==2,NA,mydata$her2_status)
mydata$pr=ifelse(mydata$pr_status==2,NA,mydata$pr_status)
mydata$er=ifelse(mydata$er_status==2,NA,mydata$er_status)

#divide variables in scaled and non-scaled (ns)
mydata$CalMn_nTILsCells2AnyStrRegAr_ns=mydata$CalMn_nTILsCells2AnyStrRegAr
mydata$CalMn_nTILsCells2nAllStrCells_ns=mydata$CalMn_nTILsCells2nAllStrCells
mydata$CalMn_nTILsCells2AnyStrRegAr=scale(mydata$CalMn_nTILsCells2AnyStrRegAr)
mydata$CalMn_nTILsCells2nAllStrCells=scale(mydata$CalMn_nTILsCells2nAllStrCells)

#exclude stage 0 and 4
mydata=subset(mydata,mydata$stage!=0)
mydata=subset(mydata,mydata$stage!=4)

#correlation analysis
cor.test(mydata$CalMn_nTILsCells2AnyStrRegAr_ns,mydata$CalMn_nTILsCells2nAllStrCells_ns)

#change person who doesnt know surgery or not to yes (most frequent outcome)
mydata$surg=ifelse(mydata$surg==3,1,mydata$surg)



