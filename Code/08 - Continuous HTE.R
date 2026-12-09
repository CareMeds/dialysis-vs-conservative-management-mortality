################################################################################
#                                                                              #
#   Decision for dialysis versus conservative management                       #
#   PART 8 - Continuous heterogeneous treatment effect estimation              #
#                                                                              #
################################################################################
#
#  Purpose  Fits a mortality risk model in all eligible patients, validates it
#           internally, and estimates how the effect of choosing dialysis
#           varies with age and predicted mortality risk (RD, dRMST, RR
#           and HR on a continuous scale, bootstrap 95% CIs), in the full
#           cohort and in patients with a Davies score >= 2.
#  Input    cohort_with_models_<h>y.Rdata (05)
#  Output   Figure 3, eFigures M3-1, M3-3 and 10, eTables 4, 7 and 9,
#           cohort_with_prob_<h>y.Rdata (used by 09-13)
#
#  Sections
#    0. Set-up
#    1. Risk model at the time horizon
#    2. Internal validation of the risk model
#    3. Linearity of age and risk (eTable 4)
#    4. Continuous HTE: estimates and bootstraps
#    5. Continuous HTE: figures and tables
#    6. Save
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
library(survival)
library(rms)
library(foreach)   # parallel computation
library(doRNG)     # handle parallel seeds
set.seed(1)        # set seed for parallel backend

# load functions
source("Code/utils/formatting.R")
source("Code/utils/weighting.R")
source("Code/utils/hte.R")
source("Code/utils/saved_results.R")
source("Code/utils/plots.R")
source("Code/utils/tables.R")

# fast run on or off for this script: set in fast_run_scripts in Run all.R
fast_run <- isTRUE(get0("fast_run_scripts", ifnotfound = list())[["08"]])
# one file: Results/Other/Bootstrap_HTE_<horizon>y.Rdata
init_saved_results(name = "HTE")

# load data
load(file.path(
  data_path,
  paste0("cohort_with_models_", horizon_yrs, "y.Rdata")
))

# bootstraps (validation, HTE) are saved or reloaded via fast_run; tables and
# figures always run. run_validation: 
# TRUE = internal validation of the risk model 
# (optimism-corrected calibration and AUC, eFigures M3-2/M3-3); 
# FALSE = skip it 
run_validation <- TRUE 

#==============================================================================#
# 1. Risk model at the time horizon --------------------------------------------
#==============================================================================#
# Cox model for death within the time horizon, fitted in all eligible patients
# (elig_cohort), with predictors from an external model
# use external predictors identified by Chava 
# (CRP: imputed where missing, log_crp = log(crp_imp + 1) from 03)
risk_predictors <- c("age", "egfr2021", "cancer", "dm", "ihd", "vhd", "pvd",
                     "female", "albumin", "log(crp_imp + 1)")
risk_model_cox <- fit_risk_model_survival(data = elig_cohort,
                                          predictors = risk_predictors)

# save table
table_risk <- risk_model_table(
  model_cox  = risk_model_cox,
  predictor_labels = c(
    "   Age (per 1 year)",
    "   eGFR (per 1 ml/min/1.73 m²)",
    "   Malignancies",
    "   Diabetes mellitus",
    "   Ischemic heart disease",
    "   Valvular heart disease",
    "   Peripheral vascular disease",
    "   Female vs. male",
    "   Albumin (per 1 g/dL)",
    "   CRP (log-transformed, per unit increase)"
  ),
  horizon      = horizon_days
)

## Hazard ratio plot (eFigure M3-1) and calibration-in-the-large check ---------
# create plot on hazard scale
elig_datadist <- rms::datadist(elig_cohort)
options(datadist = "elig_datadist")
risk_model_rms <- fit_risk_model_rms(data = elig_cohort,
                                     predictors = risk_predictors)
print(create_risk_model_hr_plot(risk_model_rms = risk_model_rms))

# check: observed (KM) vs average predicted risk at the horizon
km_elig <- survival::survfit(survival::Surv(elig_cohort[[time2outcome_var]], 
                                            elig_cohort[[outcome_var]]) ~ 1)
elig_cohort$lp_risk <- predict(risk_model_cox, 
                               newdata = elig_cohort,
                               type = "lp")
elig_cohort$pred_risk <- PredictionTools::fun.event(h0 = table_risk$h0, 
                                                    lp = elig_cohort$lp_risk)
cat(
  "Observed:",
  1 - summary(km_elig, times = horizon_days)$surv,
  "\n Predicted:",
  mean(elig_cohort$pred_risk),
  "\n"
)

# save the plot
png(
  filename = paste0(results_path, "Supplemental/eFigure_M3-1_risk_model_hazard_scale.png"),
  width = 3000,
  height = 1500,
  res = 300
)
print(create_risk_model_hr_plot(risk_model_rms = risk_model_rms))
dev.off()

#==============================================================================#
# 2. Internal validation of the risk model (eFigures M3-2 and M3-3) ------------
#==============================================================================#
# bootstrap optimism correction: the model is refitted in each bootstrap sample
# and evaluated both in that sample and in the original data; optimism =
# mean(original - bootstrap)
if (run_validation) {
  # scored on the untruncated follow-up (_inf): Score() needs time > horizon for
  # AUC controls, which truncated follow-up hardly has; the model is fitted on
  # the truncated outcome
  perf_event_var      <- sub("_[0-9]+y$", "_inf", outcome_var)
  perf_time2event_var <- sub("_[0-9]+y$", "_inf", time2outcome_var)
  
  ## Initialise storage --------------------------------------------------------
  n_bootstraps_elig <- n_bootstraps
  n_iter <- n_bootstraps_elig + 1L          # iteration 1 = original sample
  # fast_run: only the original sample (iteration 1, for the calibration plots);
  # the bootstrap metrics are loaded below
  n_iter_run <- if (fast_run)
    1L
  else
    n_iter
  
  metrics <- list(
    orig = data.frame(
      elig_Intercept = numeric(n_iter),
      elig_Slope     = numeric(n_iter),
      elig_AUC       = numeric(n_iter),
      trt_Intercept  = numeric(n_iter),
      trt_Slope      = numeric(n_iter),
      trt_AUC        = numeric(n_iter)
    ),
    boot = data.frame(
      elig_Intercept = numeric(n_iter),
      elig_Slope     = numeric(n_iter),
      elig_AUC       = numeric(n_iter),
      trt_Intercept  = numeric(n_iter),
      trt_Slope      = numeric(n_iter),
      trt_AUC        = numeric(n_iter)
    )
  )
  
  # the model output of the original sample is stored, the calibration plots are
  # built from it below
  cal_inputs <- list()
  
  ## Main loop -----------------------------------------------------------------
  for (B in seq_len(n_iter_run)) {
    is_original <- (B == 1L)
    
    # 1. draw samples
    if (is_original) {
      boot_elig    <- elig_cohort
      boot_trt_dec <- baseline
    } else {
      boot_elig    <- elig_cohort[sample(nrow(elig_cohort), replace = TRUE), ]
      boot_trt_dec <- baseline[sample(nrow(baseline), replace = TRUE), ]
      # CRP imputed again in each bootstrap sample, as in 03
      # (impute_crp_bootstrap()): boot_elig (all eligible patients) on its own,
      # boot_trt_dec together with a resample of the eligible patients without a
      # decision
      boot_elig    <- impute_crp_bootstrap(
        boot_data = boot_elig,
        model_PS = model_PS,
        event_var = outcome_var,
        time2event_var = time2outcome_var,
        trt_var = trt_var
      )
      boot_trt_dec <- impute_crp_bootstrap(
        boot_data = boot_trt_dec,
        model_PS = model_PS,
        event_var = outcome_var,
        time2event_var = time2outcome_var,
        trt_var = trt_var,
        elig_other = elig_cohort[S == 0]
      )
    }
    
    # 2. fit risk model on bootstrap sample
    boot_risk_model <- fit_risk_model_rms(data = boot_elig,
                                          predictors = risk_predictors)
    
    # 3. evaluate on original sample (apparent for B = 1, optimism for B > 1)
    elig_orig <- compute_measures(
      risk_model = boot_risk_model,
      data = elig_cohort,
      plot = is_original,
      event_var = perf_event_var,
      time2event_var = perf_time2event_var
    )
    trt_orig  <- compute_measures(
      risk_model = boot_risk_model,
      data = baseline,
      plot = is_original,
      event_var = perf_event_var,
      time2event_var = perf_time2event_var
    )
    
    if (is_original) {
      cal_inputs$elig <- elig_orig
      cal_inputs$trt  <- trt_orig
    }
    
    # 4. evaluate on bootstrap sample (needed only for optimism correction)
    if (!is_original) {
      elig_boot <- compute_measures(
        risk_model = boot_risk_model,
        data = boot_elig,
        event_var = perf_event_var,
        time2event_var = perf_time2event_var
      )
      trt_boot  <- compute_measures(
        risk_model = boot_risk_model,
        data = boot_trt_dec,
        event_var = perf_event_var,
        time2event_var = perf_time2event_var
      )
    }
    
    # 5. store results
    metrics$orig[B, ] <- c(extract_metrics(m = elig_orig),
                           extract_metrics(m = trt_orig))
    
    if (!is_original) {
      metrics$boot[B, ] <- c(extract_metrics(m = elig_boot),
                             extract_metrics(m = trt_boot))
    }
  }
  
  # save the validation metrics (aggregate per iteration), or load them in a
  # fast run
  if (fast_run) {
    metrics <- get_saved(key = "validation_metrics")
  } else {
    put_saved(key = "validation_metrics", value = metrics)
  }
  
  # calibration plots (original sample) from the stored model output
  cal_plots <- list(
    elig = calibration_plot(out_measures = cal_inputs$elig),
    trt  = calibration_plot(out_measures = cal_inputs$trt)
  )
  
  ## Compute optimism (rows 2:n = bootstrap iterations) ------------------------
  # metrics$boot[1, ] is never filled (all zeros) — optimism correctly uses [-1,
  # ]
  optimism   <- colMeans(metrics$orig[-1, ] - metrics$boot[-1, ])
  apparent   <- metrics$orig[1, ]
  orig_boots <- metrics$orig[-1, ]
  
  ## Build and save calibration plots ------------------------------------------
  for (cal_cohort in list(list(prefix = "elig", label = "elig"),
                          list(prefix = "trt", label = "trt"))) {
    annotated <- annotate_cal_plot(
      cal_plot_obj  = cal_plots[[cal_cohort$prefix]],
      apparent_vals = cohort_apparent(prefix = cal_cohort$prefix),
      boot_vals     = cohort_boots(prefix = cal_cohort$prefix),
      optimism_vals = cohort_optimism(prefix = cal_cohort$prefix)
    )
    
    save_cal_plot(
      cal_plot_obj   = cal_plots[[cal_cohort$prefix]],
      annotated_plot = annotated,
      filename       = paste0("eFigure_M3-3_calibration_", cal_cohort$label, ".png")
    )
  }
}

#==============================================================================#
# 3. Linearity of age and risk (eTable 4) --------------------------------------
#==============================================================================#

## Treatment x age -------------------------------------------------------------
# IPTW-weighted Cox model with a treatment x age interaction (age linear)
fit_age_linear <- fit_ITE_model(data = baseline, 
                                weights_var = "sw_IPTW",
                                trt_var = trt_var,
                                modifier = "age")
ITE_model_age <- risk_model_table(
  model_cox  = fit_age_linear,
  predictor_labels = c("   Dialysis", "   Age", "   Dialysis * age"),
  horizon      = horizon_days
)

## Treatment x linear predictor of the risk model ------------------------------
baseline$lp_risk <- predict(risk_model_cox, newdata = baseline)
fit_lp_linear <- fit_ITE_model(data = baseline, 
                               weights_var = "sw_IPTW",
                               trt_var = trt_var,
                               modifier = "lp_risk")
ITE_model_lp <- risk_model_table(
  model_cox  = fit_lp_linear,
  predictor_labels = c("   Dialysis", 
                       "   Linear predictor", 
                       "   Dialysis * Linear predictor"),
  horizon      = horizon_days
)

## Save eTable 4 ---------------------------------------------------------------
risk_and_ITE_model_table <- create_etable_4(table_risk = table_risk,
                                            ITE_model_age = ITE_model_age,
                                            ITE_model_lp = ITE_model_lp)
openxlsx::write.xlsx(
  risk_and_ITE_model_table,
  file = paste0(results_path, "Supplemental/eTable_4_linearity_age_risk.xlsx"),
  rowNames = FALSE
)

#==============================================================================#
# 4. Continuous HTE: estimates and bootstraps ----------------------------------
#==============================================================================#
# per analysis (1 = full cohort, 2 = Davies score >= 2) and bootstrap sample (B
# = 1 is the original sample): re-estimate IPTW and compute RD, dRMST, RR and HR
# across age and predicted risk from a weighted Cox model with a treatment
# x effect modifier interaction. Objects are named <effect
# modifier>_<measure>_<analysis>, e.g. age_RD_1 predicted risk grid from 20% to
# 90% (40% included as a grid point)
pred_risk_grid_limits <- c(0.2, 0.4, 0.9)

# set names of metrics
effect_measures <- c("RD", "dRMST", "RR", "HR")

# set subgroups
analysis_subsets <- c("baseline", "baseline[Davies_score >= 2]")

if (!fast_run) {
  for (nr_analysis in 1:2) {
    cat("Perform analysis on",
        ifelse(nr_analysis == 1, "full data\n", "Davies >= 2 data\n"))
    
    # determine LP and survival probability using risk model
    analysis_data <- eval(parse(text = analysis_subsets[nr_analysis]))
    analysis_data$lp_risk <- predict(risk_model_cox,
                                     newdata = analysis_data,
                                     type = "lp")
    analysis_data$pred_risk <- PredictionTools::fun.event(h0 = table_risk$h0,
                                                          lp = analysis_data$lp_risk)
    
    # reset seed so whether the validation is recomputed or loaded does not
    # impact results
    set.seed(1)
    # compute estimates across 100 risk points
    for (B in 1:(n_bootstraps + 1)) {
      if (B == 1) {
        # Original sample
        boot_sample <- analysis_data
      } else{
        # create bootstrap sample
        boot_sample <- analysis_data[sample(1:nrow(analysis_data), 
                                            replace = TRUE), ]
        # CRP imputed again, as in 03 (impute_crp_bootstrap(): together with a
        # resample of the eligible patients without a decision); the linear
        # predictor and predicted risk of the (fixed) risk model follow the new
        # values
        boot_sample <- impute_crp_bootstrap(
          boot_data = boot_sample,
          model_PS = model_PS,
          event_var = outcome_var,
          time2event_var = time2outcome_var,
          trt_var = trt_var,
          elig_other = elig_cohort[S == 0]
        )
        boot_sample[, log_crp := log(crp_imp + 1)]
        boot_sample$lp_risk <- predict(risk_model_cox, 
                                       newdata = boot_sample, 
                                       type = "lp")
        boot_sample$pred_risk <- PredictionTools::fun.event(h0 = table_risk$h0, 
                                                            lp = boot_sample$lp_risk)
      }
      
      # re-estimate weights
      boot_weights_out <- create_weights(
        data = boot_sample,
        id_name = id_name,
        model_PS = model_PS,
        w_meth = "IPTW",
        catvar = catvar,
        contvar = contvar,
        verbose = FALSE
      )
      boot_sample$sw_IPTW <- boot_weights_out$data$w
      
      # check SMDs
      if (B == 1) {
        table_one_weighted <- create_baseline_table(
          data = boot_weights_out$data,
          id_name = id_name,
          weights = boot_weights_out$data$w,
          vars = listvar,
          categoricalVars = catvar,
          continuousVars = contvar,
          IQRVars = non_normal_vars,
          treatmentColumn = trt_var,
          treatmentLabel = treatment_label,
          controlLabel = control_label,
          tableCaption = paste("Subgroup", 2)
        )
        cat("Number of SMDs > 0.1: ",
            sum(table_one_weighted$smd_table > 0.1),
            "\n")
      }
      
      # compute HTE across age
      show_test <- ifelse(B == 1, TRUE, FALSE)
      age_df <- compute_HTE(
        data = boot_sample,
        unit = unit,
        horizon = horizon_days,
        event_var = outcome_var,
        time2event_var = time2outcome_var,
        effect_modifier = "age",
        effect_modifier_range = seq(65, 95, 1),
        add_interaction = TRUE,
        test_relative_HTE = show_test
      )
      
      
      # compute HTE across predicted risk
      # get corresponding linear predictor
      lp_grid_limits <- log(-log(1 - pred_risk_grid_limits) / table_risk$h0)
      pred_risk_df <- compute_HTE(
        data = boot_sample,
        unit = unit,
        horizon = horizon_days,
        event_var = outcome_var,
        time2event_var = time2outcome_var,
        effect_modifier = "lp_risk",
        effect_modifier_range = sort(c(
          seq(lp_grid_limits[1], lp_grid_limits[3], length.out = 99),
          lp_grid_limits[2]
        )),
        add_interaction = TRUE,
        test_relative_HTE = show_test
      )
      
      # save results
      if (B == 1) {
        # report effect modifier using probabilities and not linear predictor
        pred_risk_df$effect_modifier_range <- PredictionTools::fun.event(h0 = table_risk$h0,
                                                                         lp = pred_risk_df$effect_modifier_range)
        summary(pred_risk_df$effect_modifier_range)
        
        # create seperate dt for each estimate
        hte_by_modifier <- list(age = age_df,
                                pred_risk = pred_risk_df)
        for (df_name in names(hte_by_modifier)) {
          # set colnames of dt to effect_modifier_range
          for (metric in effect_measures) {
            var_name <- paste0(df_name, "_", metric)
            assign(var_name, 
                   hte_by_modifier[[df_name]][, c("effect_modifier_range", 
                                                  metric)])
          }
          
          # set p-value
          p_raw <- unique(hte_by_modifier[[df_name]]$p_for_HTE)
          p_fmt <- ifelse(p_raw < 0.001, "<0.001", sprintf("%.3f", p_raw))
          assign(paste0("p_value_", df_name), p_fmt)
        }
      } else{
        # bootstrapped sample
        age_RD[, paste0("boot_", B - 1)] <- age_df$RD
        age_RR[, paste0("boot_", B - 1)] <- age_df$RR
        age_dRMST[, paste0("boot_", B - 1)] <- age_df$dRMST
        age_HR[, paste0("boot_", B - 1)] <- age_df$HR
        
        pred_risk_RD[, paste0("boot_", B - 1)] <- pred_risk_df$RD
        pred_risk_RR[, paste0("boot_", B - 1)] <- pred_risk_df$RR
        pred_risk_dRMST[, paste0("boot_", B - 1)] <- pred_risk_df$dRMST
        pred_risk_HR[, paste0("boot_", B - 1)] <- pred_risk_df$HR
      }
    }
    
    # add nr_analysis to dt
    for (df_name in names(hte_by_modifier)) {
      for (metric in effect_measures) {
        var_name <- paste0(df_name, "_", metric)
        assign(paste0(var_name, "_", nr_analysis), get(var_name))
      }
      assign(paste0("p_value_", df_name, "_", nr_analysis),
             get(paste0("p_value_", df_name)))
    }
  }
  
  # save everything the figures and tables below need: per analysis (suffix _1 =
  # full data, _2 = Davies >= 2) the estimates with a column per bootstrap
  # sample and the p-value for the interaction
  effect_modifier_names <- c("age", "pred_risk")
  hte_grid <- expand.grid(
    em = effect_modifier_names,
    metric = effect_measures,
    nr = 1:2,
    stringsAsFactors = FALSE
  )
  hte_objects <- unique(c(
    paste0(hte_grid$em, "_", hte_grid$metric, "_", hte_grid$nr),
    paste0("p_value_", hte_grid$em, "_", hte_grid$nr)
  ))
  put_saved(key = "HTE_estimates", value = mget(hte_objects))
} else {
  # restores the same objects (age_RD_1, p_value_age_1, ...)
  list2env(get_saved(key = "HTE_estimates"), envir = environment())
}

#==============================================================================#
# 5. Continuous HTE: figures and tables (Figure 3, eFigure 10) -----------------
#==============================================================================#
# per analysis: histograms of the effect modifier by treatment, effect plots
# with bootstrap 95% CIs, and the table rows of eTables 7 and 9

# eTable rows per analysis (blocks), per effect modifier
hte_blocks <- list(age = list(), pred_risk = list())
for (nr_analysis in 1:2) {
  # effect plots with histogram of this analysis, per effect modifier
  hte_plots <- list()
  for (effect_modifier in c("age", "pred_risk")) {
    # create histogram of variable stratified by treatment
    analysis_data <- eval(parse(text = analysis_subsets[nr_analysis]))
    analysis_data$lp_risk <- predict(risk_model_cox, 
                                     newdata = analysis_data, 
                                     type = "lp")
    analysis_data$pred_risk <- PredictionTools::fun.event(h0 = table_risk$h0,
                                                          lp = analysis_data$lp_risk)
    
    hist_stratified <- create_histogram_stratified(
      dt = analysis_data,
      var_name = effect_modifier,
      trt_name = trt_var,
      manual_colors = manual_colors
    )
    
    # estimates with percentile 95% CIs, per effect measure
    estimates_list <- list()
    for (measure in effect_measures) {
      # Retrieve the object from the environment
      df_name <- paste0(effect_modifier, "_", measure, "_", nr_analysis)
      estimates_df <- get(df_name)
      
      # percentile 95% CI over the bootstrap columns (the first two columns are
      # the effect modifier and the original estimate)
      estimates_df[, paste0(measure, "_lower")] <- apply(estimates_df[, -c(1:2)],
                                                         1,
                                                         quantile,
                                                         probs = 0.025,
                                                         na.rm = TRUE)
      estimates_df[, paste0(measure, "_upper")] <- apply(estimates_df[, -c(1:2)],
                                                         1,
                                                         quantile,
                                                         probs = 0.975,
                                                         na.rm = TRUE)
      estimates_list[[measure]] <- estimates_df
    }
    
    ## Effect plots with histogram ---------------------------------------------
    hte_plots[[effect_modifier]] <- create_hte_effect_hist_plots(
      estimates_list = estimates_list,
      hist_stratified = hist_stratified,
      effect_modifier = effect_modifier,
      nr_analysis = nr_analysis,
      horizon_yrs = horizon_yrs
    )
    
    ## Table rows ----------------------------------------------------------------
    # rows of eTables 7 and 9 with the interaction p-value of the whole block
    hte_blocks[[effect_modifier]] <- c(hte_blocks[[effect_modifier]], list(
      create_hte_table_block(
        estimates_list = estimates_list,
        effect_modifier = effect_modifier,
        nr_analysis = nr_analysis,
        p_val = get(paste0("p_value_", effect_modifier, "_", nr_analysis))
      )
    ))
  }
  
  ## Combine the panels and save the figure ------------------------------------
  ggplot2::ggsave(
    plot = create_hte_figure(hte_plots = hte_plots, horizon_yrs = horizon_yrs),
    filename = paste0(
      results_path,
      ifelse(
        nr_analysis == 1,
        "Main/Figure_3_HTE_age_risk.pdf",
        "Supplemental/eFigure_10_HTE_Davies_2plus.png"
      )
    ),
    width = 20,
    height = 15,
    dpi = 300
  )
}

## Save eTables 7 and 9 --------------------------------------------------------
openxlsx::write.xlsx(
  create_hte_table(blocks = hte_blocks$age, modifier_label = "Age"),
  rowNames = FALSE,
  file = paste0(results_path, "Supplemental/eTable_7_HTE_age.xlsx")
)
openxlsx::write.xlsx(
  create_hte_table(blocks = hte_blocks$pred_risk, modifier_label = "Predicted risk"),
  rowNames = FALSE,
  file = paste0(results_path, "Supplemental/eTable_9_HTE_predicted_risk.xlsx")
)

#==============================================================================#
# 6. Save ----------------------------------------------------------------------
#==============================================================================#
# save variables used by the later scripts
save(
  listvar,
  catvar,
  contvar,
  non_normal_vars,
  outcome_var,
  time2outcome_var,
  competing_events_var,
  treatment_label,
  control_label,
  baseline,
  model_PS,
  elig_cohort,
  w_meths,
  trt_var,
  unit,
  manual_colors,
  table_risk,
  risk_predictors,
  ITE_model_lp,
  file = file.path(
    data_path,
    paste0("cohort_with_prob_", horizon_yrs, "y.Rdata")
  )
)
