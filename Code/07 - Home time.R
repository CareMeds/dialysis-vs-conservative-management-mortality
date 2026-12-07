################################################################################
#                                                                              #
#   Decision for dialysis versus conservative management                       #
#   PART 7 - Home time (multi-state model)                                     #
#                                                                              #
################################################################################
#
#  Purpose  Estimates the time spent at home, in-center (hospital or in-center
#           dialysis) and dead over the time horizon, for dialysis versus
#           conservative management, with a multi-state model that corrects
#           for confounding (IPTW) and censoring (imputation of the follow-up
#           after censoring), and bootstrap 95% CIs.
#  Input    cohort_with_models_<h>y.Rdata (05),
#           long_cohort_hosp_krt_<h>y.Rdata (02)
#  Output   Figure 2, Table 2 (with the parts of 05 and 06), eTable 6,
#           eMethods 2, home-time numbers for Main/Statistics_text.xlsx (12)
#
#  States   At home, Hospitalization, HD, PD, Death
#
#  Sections
#    0. Set-up and parameters
#    1. Fixed modeling choices
#    2. Long data (one row per state episode)
#    3. Main analysis
#    4. Bootstrap 95% CIs
#    5. Estimate tables (eTable 6)
#    6. Figure 2 and numbers for the text
#    7. Table 2
#
################################################################################

#==============================================================================#
# 0. Set-up and parameters -----------------------------------------------------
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
library(mstate)
library(survival)
library(openxlsx)
library(patchwork)

# load functions (create_weights, for the IPTW bootstrap only)
source("Code/utils/formatting.R")
source("Code/utils/weighting.R")
source("Code/utils/multistate_models.R")
source("Code/utils/saved_results.R")
source("Code/utils/plots.R")
source("Code/utils/tables.R")

# fast run on or off for this script: set in fast_run_scripts in Run all.R
fast_run <- isTRUE(get0("fast_run_scripts", ifnotfound = list())[["07"]])
# one file: Results/Other/Bootstrap_home_time_<horizon>y.Rdata
init_saved_results(name = "home_time")

# load data
load(file.path(
  data_path,
  paste0("cohort_with_models_", horizon_yrs, "y.Rdata")
))
load(file.path(
  data_path,
  paste0("long_cohort_hosp_krt_", horizon_yrs, "y.Rdata")
))

## Parameters ------------------------------------------------------------------
# number of imputations of the follow-up after censoring: M in the main
# analysis, M_bootstrap in each bootstrap replicate (pooled by averaging per
# patient)
M <- 10
M_bootstrap <- 2

# assumptions for the in-center days (see in_center_days in multistate_models.R;
# applied per state episode)
in_center_params <- list(
  # in-center HD treatments per week
  hd_sessions_per_week = 3,
  # PD training at the start of PD
  pd_training_days     = 5,
  # days between PD outpatient check-ups
  pd_visit_interval    = 30
)

#==============================================================================#
# 1. Fixed modeling choices ----
#==============================================================================#
# (same for the main analysis and every bootstrap replicate)
# every transition with data
transitions <- list(
  c("At home", "Hospitalization"),
  c("At home", "HD"),
  c("At home", "PD"),
  c("At home", "Death"),
  c("Hospitalization", "At home"),
  c("Hospitalization", "HD"),
  c("Hospitalization", "PD"),
  c("Hospitalization", "Death"),
  c("HD", "Hospitalization"),
  c("HD", "PD"),
  c("HD", "Death"),
  c("PD", "HD"),
  c("PD", "Hospitalization"),
  c("PD", "Death")
)

# transitions fit on dialysis-arm patients only (trt == 1); all others are
# stratified by trt x hospitalizations
dialysis_only <- c("HD -> PD", "PD -> HD")

#==============================================================================#
# 2. Long data: build baseline_long once ----
#==============================================================================#
# (resampled by LOPNR in each bootstrap replicate)
long_data <- build_baseline_long(
  long_cohort_hosp = long_cohort_hosp,
  long_cohort_krt = long_cohort_krt,
  baseline = baseline,
  transitions = transitions,
  dialysis_only = dialysis_only,
  horizon = horizon_days,
  event_var = outcome_var
)

# number of transitions per type (eMethods 2)
write.xlsx(long_data$transition_n_dt,
           file = paste0(results_path, "Supplemental/eMethods_2_transition_counts.xlsx"))

# states in reporting order (not alphabetical). States absent from the data are
# dropped
state_order <- c("At home", "Hospitalization", "HD", "PD", "Death")
state_cols <- state_order[state_order %in%
                            unique(long_data$baseline_long$state)]

# per-patient columns from add_in_center_per_patient() (multistate_models.R):
# in-center and home days with their components, and the same from the start of
# dialysis onward (0 if never started; used for the before / after split in the
# figure)
in_center_cols <- c(
  "In-center",
  "Time at home",
  "Home without dialysis",
  "Home on dialysis",
  "In-center hospitalized",
  "In-center dialysis",
  "Days after dialysis",
  "In-center after dialysis",
  "Hospital after dialysis"
)

# columns summarised in the estimate tables: the states plus in-center days
estimate_cols <- c(state_cols, in_center_cols)

# set cap for hospitalizations (e.g., 7)
cap_hosp <- long_data$cap_hosp

#==============================================================================#
# 3. Main analysis -------------------------------------------------------------
#==============================================================================#
# fit the transition models (IPTW-weighted), impute the follow-up after
# censoring (M times) and count the days per state for every patient
main_result <- fit_and_simulate(
  baseline              = baseline,
  baseline_long         = long_data$baseline_long,
  last_obs_dt           = long_data$last_obs_dt,
  observed_part         = long_data$observed_part,
  non_censored_part     = long_data$non_censored_part,
  cap_hosp              = cap_hosp,
  model_PS              = model_PS,
  id_name               = id_name,
  trt_var               = trt_var,
  horizon               = horizon_days,
  M                     = M,
  transitions           = transitions,
  dialysis_only         = dialysis_only,
  state_cols            = state_cols,
  in_center_cols        = in_center_cols,
  in_center_params      = in_center_params
)
days_per_patient         <- main_result$days_per_patient
days_per_patient_imputed <- main_result$days_per_patient_imputed
iptw_dt                  <- main_result$iptw_dt

#==============================================================================#
# 4. Bootstrap 95% CIs, confounding- and censoring-corrected estimate ----
#==============================================================================#
# each replicate resamples patients and repeats the whole estimation; failed
# replicates are skipped. Replicates give the percentile CI only, the point
# estimate uses the original data

# do this for all bootstraps - or load the saved results of a previous run
if (!fast_run) {
  bootstrap_results <- lapply(
    seq_len(n_bootstraps),
    run_one_bootstrap,
    baseline              = baseline,
    baseline_long         = long_data$baseline_long,
    last_obs_dt           = long_data$last_obs_dt,
    observed_part         = long_data$observed_part,
    non_censored_part     = long_data$non_censored_part,
    cap_hosp              = cap_hosp,
    model_PS              = model_PS,
    id_name               = id_name,
    trt_var               = trt_var,
    horizon               = horizon_days,
    M_bootstrap           = M_bootstrap,
    transitions           = transitions,
    dialysis_only         = dialysis_only,
    state_cols            = state_cols,
    in_center_cols        = in_center_cols,
    in_center_params      = in_center_params,
    elig_other            = elig_cohort[S == 0],
    imp_event_var         = outcome_var,
    imp_time2event_var    = time2outcome_var
  )
  
  # save the raw results (incl. failed replicates, so the failure count
  # below stays correct after loading)
  put_saved(key = "bootstrap_results", value = bootstrap_results)
} else {
  bootstrap_results <- get_saved(key = "bootstrap_results")
}

# number of bootstrap samples actually used (the saved number when loaded)
n_bootstraps_used <- length(bootstrap_results)

# capture number of failed bootstraps
failed <- vapply(bootstrap_results, is.null, logical(1))
cat(
  sprintf(
    "%d of %d bootstrap replicates failed and were skipped.\n",
    sum(failed),
    n_bootstraps_used
  )
)
bootstrap_results <- bootstrap_results[!failed]

## Percentile CIs --------------------------------------------------------------
# percentile CI per (trt, state, adjustment), merged with the real
# (non-bootstrapped) point estimate for each of the 4 adjustment levels
bootstrap_dt <- rbindlist(lapply(bootstrap_results, `[[`, "final"), idcol = "b")

estimate_ci_dt <- bootstrap_dt[, .(
  lower = quantile(value, 0.025, na.rm = TRUE),
  upper = quantile(value, 0.975, na.rm = TRUE)
), by = .(trt, state, adjustment)]

point_long <- compute_all_estimates(
  days_per_patient_imputed = days_per_patient_imputed,
  days_per_patient = days_per_patient,
  iptw_dt = iptw_dt,
  state_cols = estimate_cols
)
setnames(point_long, "value", "estimate")
estimate_ci_dt <- merge(point_long, estimate_ci_dt, 
                        by = c("trt", "state", "adjustment"))
setorder(estimate_ci_dt, trt, state)

## Share of in-center time due to dialysis versus hospitalization --------------
# share of in-center time in the dialysis arm due to dialysis vs hospitalization
# (manuscript text): ratio of weighted mean months per adjustment level,
# percentile CI over the bootstrap replicates; the two shares add up to 100%
# (in_center_share())
ic_share_point <- in_center_share(dt = estimate_ci_dt,
                                  value_col = "estimate",
                                  by_cols = "adjustment")
ic_share_boot  <- in_center_share(
  dt = bootstrap_dt,
  value_col = "value",
  by_cols = c("b", "adjustment")
)

ic_share_ci <- rbindlist(lapply(c("hospitalized", "dialysis"), function(part) {
  boot <- ic_share_boot[, .(
    lower = quantile(get(part), 0.025, na.rm = TRUE),
    upper = quantile(get(part), 0.975, na.rm = TRUE)
  ), by = adjustment]
  return(merge(ic_share_point[, .(adjustment, estimate = get(part))], boot,
               by = "adjustment")[, part := part])
}))

#==============================================================================#
# 5. Estimate tables (eTable 6) ------------------------------------------------
#==============================================================================#
# Excel tables in months (days / days_per_month): time at home (days alive -
# in-center days, incl. home on dialysis), time in-center (incl. hospital days)
# and time in hospital (days_per_month is set in Run all.R)
table_state_cols <- c("Time at home", "In-center", "Hospitalization")

# CI table: Dialysis / Conservative management / Difference per adjustment block
# (Difference is taken within each replicate in compute_all_estimates());
# estimates and CIs converted from days to months, 1 decimal
estimate_ci_months_dt <- copy(estimate_ci_dt)
split_state_cols <- c(
  "Home without dialysis",
  "Home on dialysis",
  "In-center hospitalized",
  "In-center dialysis"
)
estimate_ci_months_dt[state %in% c(table_state_cols, split_state_cols), `:=`(
  estimate = estimate / days_per_month,
  lower    = lower    / days_per_month,
  upper    = upper    / days_per_month
)]

## Write the tables ------------------------------------------------------------
# number of patients per arm for the column headers
n_dt <- days_per_patient[, .(N = uniqueN(LOPNR)), by = .(trt = as.character(trt))]

# primary (confounding and censoring adjusted) home-time rows for Table 2
# (written at the end of this script)
save_main_part(name = "home_time", 
               part = as.data.frame(estimate_ci_months_dt[adjustment == "Adjusted for confounding and censoring" &
                                                            state %in% c(table_state_cols, split_state_cols),
                                                          .(trt, state, estimate, lower, upper)]))

Bootstrap_CI_with_diff_dt <- build_home_time_table_dt(
  estimate_ci_months_dt = estimate_ci_months_dt,
  n_dt = n_dt,
  horizon_months = horizon_yrs * 12,
  digits = 1
)

# one sheet: the bootstrap CI table (its point estimates are the pooled
# estimates)
write.xlsx(
  list(Bootstrap_CI = Bootstrap_CI_with_diff_dt),
  file = paste0(results_path, "Supplemental/eTable_6_home_time.xlsx"),
  rowNames = FALSE
)

#==============================================================================#
# 6. Figure 2 and numbers for the text -----------------------------------------
#==============================================================================#

## Colours for the states (used by the bar figure) -----------------------------
# the bar figure only uses three colours, the first three of manual_colors:
# green for time at home, blue for in-center (the Hospitalization colour) and
# red for death
state_levels <- c("At home", "Hospitalization", "Death")
state_colors <- setNames(manual_colors[c(3, 2, 1)], state_levels)

## Figure 2: months at home / in-center / death over the horizon, by trt ----
# bars for CM and dialysis (home + in-center + death = horizon), plus a bar
# splitting dialysis home time into before / after dialysis start; adjusted
# estimates with bootstrap 95% CIs, months = days / 30.44. Built by
# create_time_bar_figure() in plots.R
p_time_bars <- create_time_bar_figure(
  estimate_ci_dt   = estimate_ci_dt,
  bootstrap_dt     = bootstrap_dt,
  days_per_patient = days_per_patient,
  state_cols       = state_cols,
  state_colors     = state_colors,
  adjustment_level = "Adjusted for confounding and censoring",
  days_per_month   = days_per_month,
  total_months     = horizon_yrs * 12,
  horizon_days     = horizon_days
)

ggplot2::ggsave(
  plot = p_time_bars,
  filename = paste0(results_path, "Main/Figure_2_home_time.pdf"),
  width = 10,
  height = 5,
  dpi = 300
)

## Numbers for the text --------------------------------------------------------
# estimates of the dialysis arm (confounding and censoring adjusted, in days)
dialysis_arm_days <- estimate_ci_dt[trt == 1 &
                                      adjustment ==
                                      "Adjusted for confounding and censoring",
                                    setNames(estimate, state)]

# in-center months of the dialysis arm (primary analysis), split into
# hospitalization and dialysis sessions
ic_months <- estimate_ci_months_dt[trt == 1 &
                                     adjustment ==
                                     "Adjusted for confounding and censoring" &
                                     state %in% c("In-center hospitalized",
                                                  "In-center dialysis")]

# numbers for the text (primary analysis): in-center months and shares with CI,
# eDiscussion shares
ic_primary <- ic_share_ci[adjustment ==
                            "Adjusted for confounding and censoring"]
save_main_part(name = "stats_home_time", part = rbind(
  stat_rows(
    names = paste0("Months of in-center time in the dialysis arm: ",
                   sub("In-center ", "", ic_months$state)),
    estimate = ic_months$estimate,
    lower = ic_months$lower,
    upper = ic_months$upper
  ),
  stat_rows(
    names = paste0("% of in-center time in the dialysis arm: ", ic_primary$part),
    estimate = ic_primary$estimate,
    lower = ic_primary$lower,
    upper = ic_primary$upper
  ),
  stat_rows(
    names = c(
      paste("eDiscussion: % of days alive after dialysis",
            "start spent at home"),
      paste(
        "eDiscussion: % of days alive after dialysis",
        "start spent in dialysis sessions"
      )
    ),
    estimate = 100 * c(dialysis_arm_days["Home on dialysis"], 
                       dialysis_arm_days["In-center dialysis"]) /
      dialysis_arm_days["Days after dialysis"]
  )
))

#==============================================================================#
# 7. Table 2 -------------------------------------------------------------------
#==============================================================================#
# Table 2 as in the proof (columns dialysis / CM / difference), from the parts
# saved by 05 ("ATE": n, events, IPTW mortality and RMST), 06
# ("time_to_dialysis": time alive with / without dialysis) and this script
# ("home_time")
main_parts <- load_main_parts()
openxlsx::write.xlsx(create_table_2(main_parts = main_parts, horizon_yrs = horizon_yrs),
                     rowNames = FALSE,
                     file = paste0(results_path, "Main/Table_2_main_results.xlsx"))
