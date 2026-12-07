################################################################################
#                                                                              #
#   Decision for dialysis versus conservative management                       #
#   PART 5 - Average treatment effect                                          #
#                                                                              #
################################################################################
#
#  Purpose  Estimates the effect of choosing dialysis versus conservative
#           management on all-cause mortality at the time horizon (risks,
#           RD, RR, HR, RMST and dRMST) for every weighting method, with
#           bootstrap 95% CIs, and draws the weighted Kaplan-Meier curves.
#  Input    cohort_with_weights_<h>y.Rdata (03)
#  Output   Figure 1, eTables 12 and 14, median follow-up table,
#           cohort_with_models_<h>y.Rdata (used by 06-13),
#           ATE estimates for Table 2 (written in 07)
#
#  Sections
#    0. Set-up
#    1. Median follow-up time
#    2. Treatment effects and Kaplan-Meier curves per weighting method
#    3. Figure 1
#    4. Results tables
#    5. Save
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
library(data.table)
library(patchwork) # combine figures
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
fast_run <- isTRUE(get0("fast_run_scripts", ifnotfound = list())[["05"]])
# one file: Results/Other/Bootstrap_ATE_<horizon>y.Rdata
init_saved_results(name = "ATE")

# load data
load(file.path(
  data_path,
  paste0("cohort_with_weights_", horizon_yrs, "y.Rdata")
))

# set colors
manual_colors <- RColorBrewer::brewer.pal(n = 4, name = "Set1")

#==============================================================================#
# 1. Median follow-up time -----------------------------------------------------
#==============================================================================#
# Reversed KM: median (IQR) potential follow-up time in months (fu_quantiles())
fu_table <- create_follow_up_table(data = baseline)
openxlsx::write.xlsx(fu_table,
                     file = paste0(results_path, 
                                   "Supplemental/eMethods_3_median_follow_up.xlsx"))
median(baseline[[time2outcome_var]]) / 30.44

# check: plain median (IQR) of the observed follow-up time in whole months
# (death or censoring, whichever comes first), overall and per arm
fu_observed <- rbind(baseline[, .(Group = "Overall", time = time2event_death_inf)],
                     baseline[, .(Group = ifelse(trt == 1, "Dialysis",
                                                 "Conservative management"),
                                  time = time2event_death_inf)])
print(fu_observed[, .(N = .N,
                      median = round(median(time) / days_per_month),
                      p25 = round(quantile(time, 0.25) / days_per_month),
                      p75 = round(quantile(time, 0.75) / days_per_month)),
                  by = Group])

#==============================================================================#
# 2. Treatment effects and Kaplan-Meier curves per weighting method ------------
#==============================================================================#
# for every weighting method: point estimates with bootstrap 95% CIs (each
# bootstrap repeats the CRP imputation and the weights) and the Kaplan-Meier
# curves Define labels
outcome_label <- paste0(horizon_yrs, "-year all-cause mortality")
competing_events_var <- "none"

# set unit for dRMST
unit <- "months"

# Loop through each weighting method
for (w_meth in w_meths) {
  # Set weights: use 1 for unweighted, otherwise use specified weights
  if (w_meth == "unweighted") {
    weights_meth <- rep(1, nrow(baseline))
  } else {
    weights_meth <- baseline[[paste0("sw_", w_meth)]]
  }
  
  # compute estimates
  out_est <- run_or_load(
    key = w_meth,
    expr = compute_estimates_with_CI(
      data = baseline,
      id_name = id_name,
      unit = unit,
      horizon = horizon_days,
      elig_cohort = elig_cohort,
      model_PS = model_PS,
      model_S = model_S,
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
  assign(paste0("out_est_", outcome_var, "_", w_meth), out_est)
  
  # Kaplan-Meier curves
  out_KM <- create_KM_plot(
    data = baseline,
    trt_var = trt_var,
    event_var = outcome_var,
    time2event_var = time2outcome_var,
    w_meth = w_meth,
    out_est = out_est,
    horizon = horizon_days,
    unit = unit,
    manual_colors = manual_colors,
    trt_labels = c(control_label, treatment_label)
  )
  assign(paste0("out_KM_", outcome_var, "_", w_meth), out_KM)
}

#==============================================================================#
# 3. Figure 1 ------------------------------------------------------------------
#==============================================================================#
# Create Figures
# patchwork aligns the panels of the plot and the risk table automatically
figure_1 <- create_figure_1(KM_plot = get(paste0("out_KM_", outcome_var, "_IPTW"))$KM_plot,
                            KM_table = get(paste0("out_KM_", outcome_var, "_unweighted"))$KM_table)

ggplot2::ggsave(
  plot = figure_1,
  filename = paste0(results_path, "Main/Figure_1_KM_mortality.pdf"),
  width = 6,
  height = 6.5
)

#==============================================================================#
# 4. Results tables ------------------------------------------------------------
#==============================================================================#
# Supplemental Table for all outcomes and horizons
for (w_meth in w_meths) {
  # obtain correct estimates
  out_est <- get(paste0("out_est_", outcome_var, "_", w_meth))
  
  # build the results table using the shared helper (now in tables.R)
  results_df <- build_results_table(
    data = baseline,
    out_est = out_est,
    label = outcome_label,
    outcome_var = outcome_var,
    trt_var = trt_var,
    control_label = "Conservative_management",
    treatment_label = "Dialysis",
    w_meth = w_meth,
    unit = unit
  )
  
  assign(paste0("results_df_", w_meth), results_df)
}

# IPTW results table 
# (Main/Table_2_main_results.xlsx itself is written at the end of 07, 
# with the parts of 06 and 07)
openxlsx::write.xlsx(
  results_df_IPTW,
  rowNames = TRUE,
  file = paste0(results_path, "Other/Table_ATE_IPTW.xlsx")
)
out_est_IPTW <- get(paste0("out_est_", outcome_var, "_IPTW"))
est_names <- grep(
  "^(R0|R1|RD|RR|HR|RMST0|RMST1|dRMST)(_lower|_upper)?$",
  names(out_est_IPTW),
  value = TRUE
)
save_main_part(name = "ATE",
               part = list(
                 n      = c("0" = sum(baseline[[trt_var]] == 0),
                            "1" = sum(baseline[[trt_var]] == 1)),
                 events = c(
                   "0" = sum(baseline[[outcome_var]] == 1 &
                               baseline[[trt_var]] == 0),
                   "1" = sum(baseline[[outcome_var]] == 1 &
                               baseline[[trt_var]] == 1)
                 ),
                 est    = lapply(out_est_IPTW[est_names], as.numeric)
               ))
# eTable 14: generalizability (IPSW x IPTW)
openxlsx::write.xlsx(
  results_df_IPSW_IPTW,
  rowNames = TRUE,
  file = paste0(results_path, "Supplemental/eTable_14_generalizability_IPSW.xlsx")
)
# eTable 12: IPTW (ATE), SMR weights for the ATT and the ATU
openxlsx::write.xlsx(
  rbind(results_df_IPTW, results_df_SMR_ATT[-c(1, 2), ], results_df_SMR_ATU[-c(1, 2), ]),
  rowNames = TRUE,
  file = paste0(results_path, "Supplemental/eTable_12_ATE_ATT_ATU.xlsx")
)

#==============================================================================#
# 5. Save ----------------------------------------------------------------------
#==============================================================================#
# save cohort
save(
  listvar,
  catvar,
  contvar,
  non_normal_vars,
  competing_events_var,
  treatment_label,
  control_label,
  baseline,
  elig_cohort,
  model_PS,
  w_meths,
  trt_var,
  unit,
  manual_colors,
  file = file.path(
    data_path,
    paste0("cohort_with_models_", horizon_yrs, "y.Rdata")
  )
)
