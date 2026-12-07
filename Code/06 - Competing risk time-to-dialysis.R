################################################################################
#                                                                              #
#   Decision for dialysis versus conservative management                       #
#   PART 6 - Competing risk analysis for time-to-dialysis                      #
#                                                                              #
################################################################################
#
#  Purpose  Among patients who chose dialysis: probability over time of being
#           alive without dialysis, having started dialysis, or having died
#           before dialysis (multi-state / competing risk model, IPTW), and
#           the restricted mean time spent in each state.
#  Input    cohort_with_models_<h>y.Rdata (05), merged_ckd.Rdata (00)
#  Output   eFigure 7, time with/without dialysis for Table 2 (written in 07),
#           % alive without dialysis for Main/Statistics_text.xlsx (12)
#
#  States   1 = alive without dialysis (event free, start state)
#           2 = dialysis started
#           3 = died before dialysis
#
#  Sections
#    0. Set-up
#    1. State probabilities and restricted mean time per state
#    2. Bootstrap 95% CIs
#    3. Sanity check
#    4. Figure (eFigure 7)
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
library(mstate)
library(patchwork)
library(foreach)   # parallel computation
library(doRNG)     # handle parallel seeds
set.seed(1)        # set seed for parallel backend

# load functions
source("Code/utils/formatting.R")
source("Code/utils/weighting.R")
source("Code/utils/multistate_models.R")
source("Code/utils/saved_results.R")
source("Code/utils/plots.R")

# fast run on or off for this script: set in fast_run_scripts in Run all.R
fast_run <- isTRUE(get0("fast_run_scripts", ifnotfound = list())[["06"]])
# one file: Results/Other/Bootstrap_time_to_dialysis_<horizon>y.Rdata
init_saved_results(name = "time_to_dialysis")

# load data
load(file.path(data_path, "merged_ckd.Rdata"))
load(file.path(
  data_path,
  paste0("cohort_with_models_", horizon_yrs, "y.Rdata")
))

#==============================================================================#
# 1. State probabilities and restricted mean time per state --------------------
#==============================================================================#
# prepare data with patients who chose dialysis in long format
state_model_vars <- c(
  id_name,
  "event_KRT_inf",
  "time2event_KRT_inf",
  "event_death_inf",
  "time2event_death_inf",
  "sw_IPTW"
)
dialysis_arm_dt <- baseline[trt == 1, ..state_model_vars, with = FALSE]

# estimate state probabilities
state_prob_result <- state_probabilities(dt = dialysis_arm_dt, 
                                         horizon = horizon_days)

# create data frame for CI plot
state_prob_df <- data.frame(
  time = rep(state_prob_result$times, 3) / 365,
  state_prob = c(
    state_prob_result$state_prob$P11,
    state_prob_result$state_prob$P12,
    state_prob_result$state_prob$P13
  ),
  Event = rep(
    c("Event_free", "Dialysis", "Death"),
    each = nrow(state_prob_result$state_prob)
  )
)

#==============================================================================#
# 2. Bootstrap 95% CIs ---------------------------------------------------------
#==============================================================================#
# bootstrap 95% CI: resample all patients, impute CRP and re-estimate IPTW, then
# the state probabilities of the dialysis arm (saved or reloaded via fast_run)
boot_out <- run_or_load(key = "state_probabilities", expr = {
  state_prob_boot <- data.frame(time = state_prob_df$time)
  RMST_boot <- data.frame(RMST = c("Event_free", "Dialysis", "Death"))
  for (B in 1:n_bootstraps) {
    # create bootstrap sample
    boot_sample <- baseline[sample(1:nrow(baseline), replace = TRUE), ]
    
    # CRP imputed again, as in 03 (impute_crp_bootstrap(): together with a
    # resample of the eligible patients without a decision)
    boot_sample <- impute_crp_bootstrap(
      boot_data = boot_sample,
      model_PS = model_PS,
      event_var = outcome_var,
      time2event_var = time2outcome_var,
      trt_var = trt_var,
      elig_other = elig_cohort[S == 0]
    )
    
    # compute IPTW on bootstrap
    out_weights <- create_weights(
      data = boot_sample,
      id_name = id_name,
      model_PS = model_PS,
      w_meth = "IPTW",
      verbose = FALSE
    )
    boot_sample[["sw_IPTW"]] <- as.numeric(out_weights$data$w)
    
    # prepare data with patients who chose dialysis in long format
    boot_dialysis_arm_dt <- boot_sample[trt == 1, ..state_model_vars, 
                                        with = FALSE]
    
    # estimate state probabilities
    boot_state_prob_result <- state_probabilities(dt = boot_dialysis_arm_dt,
                                                  horizon = horizon_days)
    
    # save state probabilities for each bootstrap
    state_prob_boot[, paste0("boot_", B)] <-
      c(
        boot_state_prob_result$state_prob$P11,
        boot_state_prob_result$state_prob$P12,
        boot_state_prob_result$state_prob$P13
      )
    RMST_boot[, paste0("boot_", B)] <-
      unlist(boot_state_prob_result$RMST)
  }
  list(state_prob_boot = state_prob_boot, RMST_boot = RMST_boot)
})
state_prob_boot <- boot_out$state_prob_boot
RMST_boot <- boot_out$RMST_boot
state_prob_df$state_prob_lower <- apply(state_prob_boot[, -1], 1, 
                                        quantile, probs = 0.025)
state_prob_df$state_prob_upper <- apply(state_prob_boot[, -1], 1, 
                                        quantile, probs = 0.975)
RMST_lower <- apply(RMST_boot[, -1], 1, quantile, probs = 0.025)
RMST_upper <- apply(RMST_boot[, -1], 1, quantile, probs = 0.975)

## Results for Table 2 and the text --------------------------------------------
# alive without / with dialysis (months, dialysis arm) for Table 2 (written at
# the end of 07)
save_main_part(
  name = "time_to_dialysis",
  part = data.frame(
    state    = c("Without dialysis", "With dialysis"),
    estimate = c(
      state_prob_result$RMST$RMST_11,
      state_prob_result$RMST$RMST_12
    ),
    lower    = RMST_lower[1:2],
    upper    = RMST_upper[1:2]
  )
)

# % alive without dialysis at the time horizon (dialysis arm) for the text
p_dialysis_free_at_horizon <- tail(state_prob_df[state_prob_df$Event == "Event_free" &
                                                   state_prob_df$time == horizon_yrs, ], 1)
save_main_part(
  name = "stats_time_to_dialysis",
  part = stat_rows(
    names = paste0(
      "% of patients choosing dialysis alive without dialysis at ",
      horizon_yrs,
      " years"
    ),
    estimate = 100 * p_dialysis_free_at_horizon$state_prob,
    lower = 100 * p_dialysis_free_at_horizon$state_prob_lower,
    upper = 100 * p_dialysis_free_at_horizon$state_prob_upper
  )
)

#==============================================================================#
# 3. Sanity check --------------------------------------------------------------
#==============================================================================#
# RMST_death has to be the same as the KM RMST
km_fit_dialysis_arm <- survival::survfit(survival::Surv(get(time2outcome_var), 
                                                        get(outcome_var)) ~ 1, 
                                         data = baseline[trt == 1, ])
km_RMST <- summary(km_fit_dialysis_arm, rmean = horizon_days)$table["rmean"]

# check: P13 RMST "decision -> death" should be RMST of main analysis
km_RMST / days_per_month
state_prob_result$RMST$RMST_13

#==============================================================================#
# 4. Figure (eFigure 7) --------------------------------------------------------
#==============================================================================#

# left: state probability curves with 95% CIs, and the probabilities and
# restricted mean times at the horizon; right: stacked state probabilities
ggplot2::ggsave(
  plot = create_state_prob_figure(state_prob_df = state_prob_df,
                                  state_prob_result = state_prob_result,
                                  RMST_lower = RMST_lower,
                                  RMST_upper = RMST_upper,
                                  manual_colors = manual_colors,
                                  horizon_yrs = horizon_yrs),
  filename = paste0(results_path, "Supplemental/eFigure_7_competing_risk_dialysis.png"),
  width = 10,
  height = 5,
  dpi = 300
)
