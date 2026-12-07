################################################################################
#                                                                              #
#   Decision for dialysis versus conservative management                       #
#   PART 12 - Sensitivity analysis for positivity                              #
#                                                                              #
################################################################################
#
#  Purpose  Checks how sensitive the main result is to non-positivity (patients
#           outside the region where the propensity scores of both groups
#           overlap): overlap weights and three PS trimming methods (Crump,
#           Stürmer, Walker), each with re-estimated IPTW.
#  Input    cohort_with_models_<h>y.Rdata (05)
#  Output   eFigures 8 and 9, Main/Statistics_text.xlsx (with the parts of
#           04, 06 and 07)
#
#  Sections
#    0. Set-up
#    1. Estimates per weighting / trimming method
#    2. Propensity score distributions (eFigure 8)
#    3. Forest plot (eFigure 9)
#    4. Statistics in the text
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
fast_run <- isTRUE(get0("fast_run_scripts", ifnotfound = list())[["12"]])
# one file: Results/Other/Bootstrap_positivity_<horizon>y.Rdata
init_saved_results(name = "positivity")

# load data
load(file.path(
  data_path,
  paste0("cohort_with_models_", horizon_yrs, "y.Rdata")
))

# Save untrimmed data
baseline_untrimmed <- baseline
rm(baseline)

#==============================================================================#
# 1. Estimates per weighting / trimming method ---------------------------------
#==============================================================================#
# for each method: sample and weights, number of patients outside the common PS
# range, SMD imbalance, PS distribution plots, and RD, dRMST and HR with
# bootstrap 95% CIs Define main survival model formula
survival_model <- survival::Surv(get(time2outcome_var), get(outcome_var)) ~ trt

trim_meths <- c("unweighted", "IPTW", "overlap", "Crump", "Stürmer", "Walker")

# Initialize summary table
summary_table <- data.frame(
  analysis_name = character(),
  N = numeric(),
  Excluded = numeric(),
  Nonoverlap = numeric(),
  Imbalance = numeric(),
  RD = numeric(),
  RD_lower = numeric(),
  RD_upper = numeric(),
  dRMST = numeric(),
  dRMST_lower = numeric(),
  dRMST_upper = numeric(),
  HR = numeric(),
  HR_lower = numeric(),
  HR_upper = numeric(),
  stringsAsFactors = FALSE
)

for (trim_meth in trim_meths) {
  cat("Trimming method:", trim_meth, "\n")
  # Use untrimmed data for common_range, IPTW, and overlap methods
  if (trim_meth %in% c("Crump", "Stürmer", "Walker")) {
    # Apply trimming and reweight IPTW
    baseline_for_trim_meth <- trim_propensity_scores(
      data = baseline_untrimmed,
      id_name = id_name,
      trt_var = trt_var,
      w_meth = "IPTW",
      model_PS = model_PS,
      catvar = catvar,
      contvar = contvar,
      trim_meth = trim_meth
    )$overlap$data
  } else{
    baseline_for_trim_meth <- baseline_untrimmed
  }
  
  # Identify non-overlap patients even after trimming
  nonoverlap <- trim_propensity_scores(
    data = baseline_for_trim_meth,
    id_name = id_name,
    trt_var = trt_var,
    w_meth = "unweighted",
    model_PS = model_PS,
    catvar = catvar,
    contvar = contvar,
    trim_meth = "common_range"
  )$nonoverlap
  
  # define sample and weights
  if (trim_meth == "unweighted") {
    # extract weights
    weights_meth <- rep(1, nrow(baseline_for_trim_meth))
    
    # use untrimmed sample
    baseline <- copy(baseline_untrimmed)
  } else if (trim_meth == "IPTW" | trim_meth == "overlap") {
    # extract weights
    weights_meth <- baseline_untrimmed[[paste0("sw_", trim_meth)]]
    
    # use untrimmed sample
    baseline <- copy(baseline_untrimmed)
  } else if (trim_meth == "Crump" |
             trim_meth == "Stürmer" |
             trim_meth == "Walker") {
    # extract re-estimated weights
    weights_meth <- baseline_for_trim_meth$w
    
    # use trimmed and re-estimated PS
    baseline <- copy(baseline_for_trim_meth)
  }
  
  # create baseline table of non overlap
  table_one <- create_baseline_table(
    data = baseline,
    id_name = id_name,
    weights = weights_meth,
    vars = listvar,
    categoricalVars = catvar,
    continuousVars = contvar,
    IQRVars = non_normal_vars,
    treatmentColumn = trt_var,
    treatmentLabel = treatment_label,
    controlLabel = control_label,
    tableCaption = ""
  )
  
  # Create PS distribution plot
  unweighted_fig_ps <- create_ps_distribution_plot(
    data = baseline,
    PS_varname = "ps",
    trt_varname = trt_var,
    PS_title_hist = trim_meth,
    PS_title_scaled_hist = trim_meth,
    xlab = ifelse(trim_meth == tail(trim_meths, 1), TRUE, FALSE),
    ylab = TRUE,
    palette = manual_colors[1:2]
  )
  assign(paste0("fig_unweighted_ps_", trim_meth), unweighted_fig_ps)
  
  weighted_fig_ps <- create_ps_distribution_plot(
    data = baseline,
    PS_varname = "ps",
    trt_varname = trt_var,
    weights = weights_meth,
    PS_title_hist = trim_meth,
    PS_title_scaled_hist = trim_meth,
    xlab = ifelse(trim_meth == tail(trim_meths, 1), TRUE, FALSE),
    ylab = TRUE,
    palette = manual_colors[1:2]
  )
  assign(paste0("fig_weighted_ps_", trim_meth), weighted_fig_ps)
  
  # compute estimates on the untrimmed data: trimming (and re-weighting) is done
  # inside, also in each bootstrap replicate, so the data are not trimmed twice
  out_est <- run_or_load(
    key = trim_meth,
    expr = compute_estimates_with_CI(
      data = baseline_untrimmed,
      id_name = id_name,
      unit = unit,
      horizon = horizon_days,
      elig_cohort = elig_cohort,
      model_PS = model_PS,
      event_var = outcome_var,
      competing_event_var = competing_events_var,
      time2event_var = time2outcome_var,
      trt_var = trt_var,
      w_meth = ifelse(
        trim_meth == "Crump" |
          trim_meth == "Stürmer" |
          trim_meth == "Walker",
        "IPTW",
        trim_meth
      ),
      trim_meth = ifelse(
        trim_meth == "Crump" |
          trim_meth == "Stürmer" |
          trim_meth == "Walker",
        trim_meth,
        "no_trimming"
      ),
      catvar = catvar,
      contvar = contvar,
      n_bootstraps = n_bootstraps,
      bootstrap_seed = 1
    )
  )
  
  # Append summary statistics for current trimming method
  summary_table <- rbind(
    summary_table,
    data.frame(
      analysis_name = trim_meth,
      N = nrow(baseline),
      Excluded = nrow(baseline_untrimmed) - nrow(baseline),
      Nonoverlap = nrow(nonoverlap),
      Imbalance = sum(table_one$smd_table > 0.1),
      RD = out_est$RD * 100,
      RD_lower = out_est$RD_lower * 100,
      RD_upper = out_est$RD_upper * 100,
      dRMST = out_est$dRMST,
      dRMST_lower = out_est$dRMST_lower,
      dRMST_upper = out_est$dRMST_upper,
      HR = out_est$HR,
      HR_lower = out_est$HR_lower,
      HR_upper = out_est$HR_upper
    )
  )
}

#==============================================================================#
# 2. Propensity score distributions (eFigure 8) --------------------------------
#==============================================================================#
# histograms and scaled histograms of the propensity scores across the trimming
# methods, one histogram pair (A, B) per weighting/trimming analysis
ps_distribution_plot <- create_ps_distribution_figure(
  ps_figs = list(
    "1. Total population"   = fig_unweighted_ps_unweighted,
    "2. IPTW"               = fig_weighted_ps_IPTW,
    "3. Overlap weighting"  = fig_weighted_ps_overlap,
    "4. Crump trimming"     = fig_unweighted_ps_Crump,
    "5. Crump trimming"     = fig_weighted_ps_Crump,
    "6. Stürmer trimming"   = fig_unweighted_ps_Stürmer,
    "7. Stürmer trimming"   = fig_weighted_ps_Stürmer,
    "8. Walker trimming"    = fig_unweighted_ps_Walker,
    "9. Walker trimming"    = fig_weighted_ps_Walker
  )
)

# Save
ggplot2::ggsave(
  plot = ps_distribution_plot,
  filename = paste0(results_path, "Supplemental/eFigure_8_PS_distributions.png"),
  width = 20,
  height = 20,
  dpi = 300
)

#==============================================================================#
# 3. Forest plot (eFigure 9) ---------------------------------------------------
#==============================================================================#
# create forest plots of subgroup analysis (the unweighted row is dropped)
summary_table <- summary_table[-1, ]
summary_table$analysis_name <- c(
  "Main analysis",
  "Overlap weighting",
  "Crump trimming",
  "Stürmer trimming",
  "Walker trimming"
)

# range over the positivity analyses (overlap weighting and trimming) for the
# text
positivity_results <- summary_table[summary_table$analysis_name !=
                                      "Main analysis", ]
save_main_part(name = "stats_positivity", part = stat_rows(
  names = c(
    "Positivity analyses: smallest risk difference (pp)",
    "Positivity analyses: largest risk difference (pp)",
    "Positivity analyses: smallest HR",
    "Positivity analyses: largest HR"
  ),
  estimate = c(
    min(positivity_results$RD),
    max(positivity_results$RD),
    min(positivity_results$HR),
    max(positivity_results$HR)
  )
))
nonoverlap_forest <- create_forest_plot_all_measures(dt = setDT(summary_table),
                                                     print_metrics = c("N", 
                                                                       "Nonoverlap"))
ggplot2::ggsave(
  plot = nonoverlap_forest$combined_plot,
  filename = paste0(results_path, "Supplemental/eFigure_9_forest_plot_positivity.png"),
  width = 11,
  height = 8,
  dpi = 300
)

#==============================================================================#
# 4. Statistics in the text: parts of 04, 06, 07 and this script ---------------
#==============================================================================#
write_statistics_text()
