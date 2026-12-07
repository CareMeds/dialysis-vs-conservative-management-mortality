################################################################################
#                                                                              #
#   Decision for dialysis versus conservative management                       #
#   PART 13 - Subgroup analysis                                                #
#                                                                              #
################################################################################
#
#  Purpose  Estimates the effect of choosing dialysis in subgroups by age
#           (< 80 versus >= 80) and by chosen dialysis modality (HD or PD,
#           each versus conservative management), IPTW re-estimated within
#           each subgroup, with bootstrap 95% CIs.
#  Input    cohort_with_prob_<h>y.Rdata (08)
#  Output   eTables 8 and 11
#
#  Sections
#    0. Set-up
#    1. Estimates per subgroup
#    2. Save tables
#
################################################################################

#==============================================================================#
# 0. Set-up --------------------------------------------------------------------
#==============================================================================#

# remove history (keep the settings defined in Run all.R)
rm(list = setdiff(
  ls(all.names = TRUE),
  c(
    "horizon_yrs",
    "horizon_days",
    "days_per_month",
    "outcome_var",
    "time2outcome_var",
    "n_bootstraps",
    "data_path",
    "results_path",
    "fast_run_scripts",
    "start_date",
    "end_date",
    "id_name"
  )
))
set.seed(1)

# load libraries
library(patchwork) # combine figures
library(data.table)
library(foreach)   # parallel computation
library(doRNG)     # handle parallel seeds
set.seed(1)        # set seed for parallel backend

# load functions
source("Code/utils/formatting.R")
source("Code/utils/weighting.R")
source("Code/utils/treatment_effects.R")
source("Code/utils/saved_results.R")
source("Code/utils/plots.R")
source("Code/utils/tables.R")

# fast run on or off for this script: set in fast_run_scripts in Run all.R
fast_run <- isTRUE(get0("fast_run_scripts", ifnotfound = list())[["13"]])
# one file: Results/Other/Bootstrap_subgroup_<horizon>y.Rdata
init_saved_results(name = "subgroup")

# load data
load(file.path(
  data_path,
  paste0("cohort_with_prob_", horizon_yrs, "y.Rdata")
))

#==============================================================================#
# 1. Estimates per subgroup ----------------------------------------------------
#==============================================================================#
# subgroups by age (< 80 vs >= 80) and chosen modality (HD or PD vs CM), weights
# re-estimated within each subgroup; tables in the format of Table 2 (eTables 8
# and 11)
for (w_meth in w_meths[2]) {
  # Set weights: use 1 for unweighted, otherwise use specified weights
  if (w_meth == "unweighted") {
    weights_meth <- rep(1, nrow(baseline))
  } else {
    weights_meth <- baseline[[paste0("sw_", w_meth)]]
  }
  
  for (subgroup in c("age", "dialysis_type")) {
    if (subgroup == "age") {
      subgroup_data_list <- list(young = baseline[baseline$age < 80], 
                                 old = baseline[baseline$age >= 80])
    } else {
      subgroup_data_list <- list(HD = baseline[trt == 0 |
                                                 dialysis_type == "HD"],
                                 PD = baseline[trt == 0 |
                                                 dialysis_type == "PD"])
    }
    
    for (sub_name in names(subgroup_data_list)) {
      sub_data <- subgroup_data_list[[sub_name]]
      
      # compute estimates
      out_est <- run_or_load(
        key = paste0(w_meth, "_", subgroup, "_", sub_name),
        expr = compute_estimates_with_CI(
          data = sub_data,
          id_name = id_name,
          unit = unit,
          horizon = horizon_days,
          elig_cohort = elig_cohort,
          model_PS = model_PS,
          event_var = outcome_var,
          competing_event_var = competing_events_var,
          time2event_var = time2outcome_var,
          trt_var = trt_var,
          w_meth = w_meth,
          trim_meth = "no_trimming",
          catvar = catvar,
          contvar = contvar,
          n_bootstraps = n_bootstraps,
          bootstrap_seed = 1
        )
      )
      assign(paste0("out_est_", w_meth, "_", subgroup, "_", sub_name),
             out_est)
      
      # Build a results table for this subgroup, in the format of the results
      # table of 05
      sub_table <- build_results_table(
        data = sub_data,
        out_est = out_est,
        label = paste0(subgroup, ": ", sub_name),
        outcome_var = outcome_var,
        trt_var = trt_var,
        control_label = control_label,
        treatment_label = treatment_label,
        w_meth = w_meth,
        unit = unit
      )
      assign(paste0("table_", w_meth, "_", subgroup, "_", sub_name),
             sub_table)
    }
  }
}

#==============================================================================#
# 2. Save tables ---------------------------------------------------------------
#==============================================================================#

# eTable 8: age >= 80 and < 80
openxlsx::write.xlsx(
  rbind(table_IPTW_age_old[-c(1:2), ], table_IPTW_age_young[-c(1:2), ]),
  rowNames = TRUE,
  file = paste0(results_path, "Supplemental/eTable_8_subgroup_age_80.xlsx")
)

# eTable 11: HD versus CM and PD versus CM
openxlsx::write.xlsx(
  rbind(table_IPTW_dialysis_type_HD[-c(1:2), ], 
        table_IPTW_dialysis_type_PD[-c(1:2), ]),
  rowNames = TRUE,
  file = paste0(results_path, "Supplemental/eTable_11_subgroup_HD_PD.xlsx")
)
