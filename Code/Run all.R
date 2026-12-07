################################################################################
#                                                                              #
#   Decision for dialysis versus conservative management                       #
#   RUN ALL                                                                    #
#                                                                              #
################################################################################
#
#  Purpose  Runs the full analysis pipeline, from the raw registry tables to
#           the tables and figures of the paper and supplement.
#  Usage    Set the settings and paths below, then source this file. Each
#           script clears the workspace but keeps the objects defined here.
#
#  Sections
#    1. Global settings
#    2. Paths
#    3. Pipeline (scripts 00-13)
#
################################################################################

#==============================================================================#
# 1. Global settings -----------------------------------------------------------
#==============================================================================#

# remove history
rm(list = ls(all.names = TRUE))

# set system to English (US), to format dates correctly
Sys.setlocale("LC_TIME", "en_US.UTF-8")

# settings used by all scripts (kept when each script clears the workspace)
# time horizon in years, also used in the data file names
horizon_yrs <- 2
horizon_days <- horizon_yrs * 365   # time horizon in days
# average number of days per month (365.25 / 12), to convert days to months
days_per_month <- 30.44
# outcome: death within the horizon (made in 02)
outcome_var <- paste0("event_death_", horizon_yrs, "y")
# its time: days to death or censoring
time2outcome_var <- paste0("time2event_death_", horizon_yrs, "y")
# number of bootstrap samples, used in all scripts
n_bootstraps <- 1000

# study period: cohort entry (day 0) from start_date to end_date; data after
# end_date are not used
start_date <- data.table::as.IDate("2007-01-01")
end_date <- data.table::as.IDate("2024-12-31")

# name of the patient id column in all data sets
id_name <- "LOPNR"

# fast run per script: FALSE = run the bootstraps and save them to
# Results/Other, TRUE = reload those results (tables and figures in seconds).
# Use FALSE again whenever the data, models or n_bootstraps change; a script run
# on its own uses FALSE
fast_run_scripts <- list(
  "05" = TRUE,
  # ATE
  "06" = TRUE,
  # Competing risk time-to-dialysis
  "07" = TRUE,
  # Home time
  "08" = TRUE,
  # Continuous HTE
  "12" = TRUE,
  # SA positivity
  "13" = TRUE   # Subgroup analysis
)

#==============================================================================#
# 2. Paths ---------------------------------------------------------------------
#==============================================================================#
# paths used by all scripts (also kept when each script clears the workspace)
data_path <- paste0("Z:/SNR_Swedish_Renal_Registry/",
                    "Data selected for dialysis vs conservative care")
results_path <- paste0(
  "I:/CareMeds-lab/Carolien Maas/",
  "Project SNR - TTE Dialysis versus Conservative ",
  "Management/Analysis two-year outcomes/Results/"
)

# project folder: all scripts use paths relative to it
setwd(
  paste0(
    "I:/CareMeds-lab/Carolien Maas/",
    "Project SNR - TTE Dialysis versus Conservative ",
    "Management/Analysis two-year outcomes/"
  )
)

#==============================================================================#
# 3. Pipeline ------------------------------------------------------------------
#==============================================================================#

# ## Data preparation and cohort -------------------------------------------------
# # prepare data
# source("Code/00 - Data preparation.R")
# 
# # apply eligibility criteria
# source("Code/01 - Apply eligibility criteria.R")
# 
# # create covariates and outcomes
# source("Code/02 - Covariate and outcome derivation.R")
# 
# # Weights and descriptives ----------------------------------------------------
# # fit transportability and propensity score model, and create weights
# source("Code/03 - Compute weights.R")
# 
# create descriptive statistics
source("Code/04 - Descriptives.R")

## Main analyses ---------------------------------------------------------------
# calculate overall average treatment effects (Figure 1)
source("Code/05 - ATE.R")

# time with and without dialysis among patients choosing dialysis (Table 2,
# eFigure 7)
source("Code/06 - Competing risk time-to-dialysis.R")

# home time (Figure 2, eTable 6, eMethods 2); also writes Table 2
source("Code/07 - Home time.R")

# effect modification analysis (Figure 3, eFigures M3 and 10, eTables 4, 7 and
# 9) Warning: The `size` argument of `element_line()` is deprecated comes from
# ggthemes
source("Code/08 - Continuous HTE.R")

## Supplemental methods and sensitivity analyses -------------------------------
# example patient in eMethods 3
source("Code/09 - Example Supplemental Methods.R")

# illustration of relative and absolute HTE (eFigure M4)
source("Code/10 - Supplemental Figure HTE.R")

# sensitivity analysis for unmeasured confounding (eFigure M5)
source("Code/11 - SA unmeasured confounding.R")

# sensitivity analysis for positivity (eFigures 8-9); also writes
# Statistics_text
source("Code/12 - SA positivity.R")

# subgroup analyses by age and dialysis modality (eTables 8 and 11)
source("Code/13 - Subgroup analysis.R")
