################################################################################
#                                                                              #
#   Utils - treatment_effects.R                                                #
#   Average treatment effects with bootstrap 95% CIs (05, 12, 13)              #
#                                                                              #
################################################################################
#
#  Estimates per treatment group over time (day 0 to the horizon):
#    R0, R1          cumulative risk (Aalen-Johansen / Kaplan-Meier, weighted)
#    RD, RR          risk difference and risk ratio (R1 - R0, R1 / R0)
#    RMST0, RMST1    restricted mean survival time, dRMST = RMST1 - RMST0
#    HR              hazard ratio from a (weighted) Cox model
#
#  Sections and functions
#    1. ATE (05)
#        fu_quantiles(), compute_absolute_risk_at_multiple_times(),
#        compute_risk_at_multiple_times(), compute_estimates_with_CI()
#
################################################################################

#==============================================================================#
# 1. ATE (05) ------------------------------------------------------------------
#==============================================================================#

#------------------------------------------------------------------------------#
# fu_quantiles()
#   Median (IQR) potential follow-up time in months with the reverse
#   Kaplan-Meier method.
#------------------------------------------------------------------------------#
fu_quantiles <- function(dt, days_per_month = 30.44) {
  q <- quantile(prodlim::prodlim(
    # status = death; reverse = TRUE then treats censoring as the event (reverse
    # KM). (1 - event_death_inf) together with reverse = TRUE would reverse
    # twice and give the median survival instead of the median potential
    # follow-up
    prodlim::Hist(time2event_death_inf / days_per_month, event_death_inf) ~ 1,
    data = dt,
    reverse = TRUE
  ))
  # q is survival probability: q = 0.75 gives the 25th percentile time
  return(c(
    median = q$quantile[q$q == 0.5],
    p25 = q$quantile[q$q == 0.75],
    p75 = q$quantile[q$q == 0.25]
  ))
}

#------------------------------------------------------------------------------#
# compute_absolute_risk_at_multiple_times()
#   Cumulative incidence (estimate = "absolute_risk") or numbers at risk
#   (estimate = "numbers_at_risk") per treatment group on every day, from a
#   (weighted) multi-state survfit; with competing_event_var, the competing
#   event is state 2. Returns: one row per stratum and day (strata, time,
#   estimate).
#------------------------------------------------------------------------------#
compute_absolute_risk_at_multiple_times <- function(data,
                                                    id_name,
                                                    elig_cohort,
                                                    event_var,
                                                    competing_event_var,
                                                    time2event_var,
                                                    trt_var,
                                                    model_PS,
                                                    model_S,
                                                    w_meth,
                                                    catvar,
                                                    contvar,
                                                    estimate) {
  # Set some variables depending on whether to estimate absolute risk
  # or numbers at risk
  if (estimate == "absolute_risk") {
    state_selection <- "1"
    estimate_colname <- "estimate"
    baseline_estimate <- 0
  } else if (estimate == "numbers_at_risk") {
    state_selection <- "(s0)"
    estimate_colname <- "n.risk"
    baseline_estimate <- NA
  } else {
    print("Type of estimate is not supported!")
  }
  
  # Change column names for competing events (ce)
  dat.ce <- data
  dat.ce$event_main <- data[[event_var]]
  dat.ce$time2event_ce <- data[[time2event_var]]
  dat.ce$trt_ce <- data[[trt_var]]
  
  if (w_meth != "unweighted") {
    out_weights <- create_weights(
      data = data,
      id_name = id_name,
      elig_cohort = elig_cohort,
      model_PS = model_PS,
      model_S = model_S,
      w_meth = w_meth,
      catvar = catvar,
      contvar = contvar,
      verbose = FALSE
    )
    dat.ce$weights_ce <- out_weights$data$w
  }
  
  # Change event variable to represent censoring. 0 is censoring (lowest is seen
  # as censoring), 1 the event, and 2 competing event. If competing event is
  # none, we don't need to do this to compute a normal cumulative incidence
  # curve.
  if (competing_event_var != "none") {
    dat.ce$event_competing <- data[[competing_event_var]]
    dat.ce <- dat.ce |>
      dplyr::mutate(event_ce = ifelse(event_main == 1, 1,
                                      ifelse(event_competing == 1, 2, 0)))
  } else {
    dat.ce <- dat.ce |> dplyr::mutate(event_ce = event_main)
  }
  
  # Aalen-Johansen estimate of the cumulative incidence per arm: with the event
  # as a factor (0 = censored), Surv() fits a multi-state model (type = "mstate"
  # is implied, so it is not needed)
  if (w_meth == "unweighted") {
    model <- survival::survfit(
      survival::Surv(time2event_ce, as.factor(event_ce)) ~
        as.factor(trt_ce),
      data = dat.ce
    )
  } else {
    model <- survival::survfit(
      survival::Surv(time2event_ce, as.factor(event_ce)) ~
        as.factor(trt_ce),
      weights = dat.ce$weights_ce,
      data = dat.ce
    )
  }
  
  # Create preliminary dataset with estimates
  dat.risk <- model |>
    # Change fit2 list to dataframe
    broom::tidy() |>
    # Keep only events
    dplyr::filter(state == state_selection) |>
    # Rename column of estimate
    dplyr::mutate(estimate = !!dplyr::sym(estimate_colname)) |>
    # Select only relevant variables
    dplyr::select(time, strata, estimate)
  
  # Get time 0 numbers
  time.0 <- data.frame(
    strata = unique(dat.risk$strata),
    time = 0,
    estimate = baseline_estimate
  )
  
  # For loop to get closets number at risk to each timepoint on the x axis
  dat.table <- dat.risk |>
    # Add time 0 to the dataset
    dplyr::bind_rows(time.0) |>
    # Group by strata
    dplyr::group_by(strata) |>
    # Sort on ascending time and keep only latest timepoint for each chunk
    dplyr::arrange(time) |>
    # Fill in missing chunks (sometimes no events are observed in a chunk)
    dplyr::right_join(tidyr::expand(dat.risk, strata, time = seq(0, max(time))),
                      by = c("strata", "time")) |>
    # For added empty intervals, use estimates of previous timepoint
    dplyr::arrange(time) |>
    tidyr::fill(estimate, .direction = "down") |>
    dplyr::ungroup()
  
  return(dat.table)
}

#------------------------------------------------------------------------------#
# compute_risk_at_multiple_times()
#   Absolute and relative effect measures on every day up to the horizon, after
#   optional trimming (trim_meth) and with the weights of w_meth.
#   Returns: one row per day with R0, R1, RD, RR, RMST0, RMST1 (in days), dRMST
#   and HR.
#------------------------------------------------------------------------------#
compute_risk_at_multiple_times <- function(data,
                                           id_name,
                                           horizon,
                                           elig_cohort,
                                           model_PS,
                                           model_S,
                                           event_var,
                                           competing_event_var = "none",
                                           time2event_var,
                                           trt_var,
                                           w_meth,
                                           trim_meth = NULL,
                                           catvar,
                                           contvar) {
  ## Trimming ------------------------------------------------------------------
  if (trim_meth != "no_trimming") {
    data <- trim_propensity_scores(
      data = data,
      id_name = id_name,
      trt_var = trt_var,
      trim_meth = trim_meth,
      w_meth = "IPTW",
      model_PS = model_PS,
      catvar = catvar,
      contvar = contvar
    )$overlap$data
  }
  
  ## Absolute risks ------------------------------------------------------------
  dat.table <- compute_absolute_risk_at_multiple_times(
    data = data,
    id_name = id_name,
    elig_cohort = elig_cohort,
    event_var = event_var,
    competing_event_var = competing_event_var,
    time2event_var = time2event_var,
    trt_var = trt_var,
    model_PS = model_PS,
    model_S = model_S,
    w_meth = w_meth,
    catvar = catvar,
    contvar = contvar,
    estimate = "absolute_risk"
  ) |>
    # Pivot data to wide format, only keeping strata and estimate
    dplyr::select(strata, time, estimate) |>
    # take the trt_level from the stratum label
    dplyr::mutate(trt_level = sub(".*=", "", as.character(strata))) |>
    dplyr::select(time, trt_level, estimate) |>
    tidyr::pivot_wider(
      names_from = trt_level,
      values_from = estimate,
      names_prefix = "R"
    ) # add R to make R0 and R1
  
  ## Relative risks ------------------------------------------------------------
  # define model variable
  model_formula <- as.formula(paste0(
    "survival::Surv(",
    time2event_var,
    ", ",
    event_var,
    ") ~ ",
    trt_var
  ))
  
  if (w_meth == "unweighted") {
    # unadjusted analysis
    fit_args <- list(formula = model_formula,
                     data = data,
                     robust = TRUE)
  } else{
    # adjusted analysis
    weights_meth <- create_weights(
      data = data,
      id_name = id_name,
      elig_cohort = elig_cohort,
      model_PS = model_PS,
      model_S = model_S,
      w_meth = w_meth,
      catvar = catvar,
      contvar = contvar,
      verbose = FALSE
    )$data$w
    
    # omit those with weights equal to zero
    keep <- weights_meth > 0
    
    # fit weighted model
    fit_args <- list(
      formula = model_formula,
      data = data[keep],
      robust = TRUE,
      weights = weights_meth[keep]
    )
  }
  
  # Fit cox model
  Cox_fit <- do.call(survival::coxph, fit_args)
  HR <- exp(coef(Cox_fit))
  
  # Compute risk differences, risk ratios, RMST, and HR
  dat.table <- dat.table |>
    dplyr::mutate(
      R1 = R1,
      R0 = R0,
      RD = R1 - R0,
      RR = ifelse(R0 == 0, 0, R1 / R0),
      RMST0 = cumsum(1 - R0),
      RMST1 = cumsum(1 - R1),
      dRMST = RMST1 - RMST0,
      HR = HR
    )
  
  # If RR is undefined, set to zero
  dat.table[is.na(dat.table$RR), "RR"] <- 0
  
  return(dat.table)
}

#------------------------------------------------------------------------------#
# compute_estimates_with_CI()
#   Point estimates (risks, RD, RR, RMST, HR) at the horizon with bootstrap 95%
#   CIs; weights (and trimming) and the CRP imputation are repeated in each
#   replicate. RMSTs are given in `unit`.
#   Returns: list with the estimates and their _lower / _upper limits, plus
#   est_full and
#            est_CI_full (estimates and CIs on every day up to the horizon).
#------------------------------------------------------------------------------#
compute_estimates_with_CI <- function(data,
                                      id_name,
                                      unit = "months",
                                      horizon,
                                      days_per_month = 30.44,
                                      elig_cohort = NULL,
                                      model_PS,
                                      model_S = NULL,
                                      event_var,
                                      competing_event_var,
                                      time2event_var,
                                      trt_var,
                                      w_meth,
                                      trim_meth = NULL,
                                      catvar,
                                      contvar,
                                      n_bootstraps = 100,
                                      bootstrap_seed = 1) {
  # compute point estimates at multiple times
  est_full <- compute_risk_at_multiple_times(
    data = data,
    id_name = id_name,
    horizon = horizon,
    elig_cohort = elig_cohort,
    model_PS = model_PS,
    model_S = model_S,
    event_var = event_var,
    competing_event_var = competing_event_var,
    time2event_var = time2event_var,
    trt_var = trt_var,
    w_meth = w_meth,
    trim_meth = trim_meth,
    catvar = catvar,
    contvar = contvar
  )
  
  # compute point estimate
  est <- est_full |>
    dplyr::filter(time == round(horizon))
  
  ## 95% CI at multiple time points --------------------------------------------
  # Percentile 95% CIs of the effect measures on every day, from n_bootstraps
  # replicates run in parallel (doRNG seeds: reproducible). Each replicate
  # resamples the patients, imputes the missing CRP again
  # (impute_crp_bootstrap(), as in 03; event_var / time2event_var are the
  # outcome of the imputation model) and re-estimates the weights. Failed
  # replicates and replicates with non-finite estimates are reported and
  # skipped. Result: per day two rows (conf.low, conf.high) with the limits of
  # every measure.
  
  # Define columns to check
  cols_to_check <- c("R0", "R1", "RD", "RR", "RMST0", "RMST1", "dRMST", "HR")
  
  # 1. Register a parallel backend: 8 workers (fewer on a computer with fewer
  # cores), so that the copies of the data fit in memory; the results do not
  # depend on the number of workers (doRNG)
  num_cores <- min(8, parallel::detectCores() - 1)
  cl <- parallel::makeCluster(num_cores)
  doParallel::registerDoParallel(cl)
  
  # 2. SET THE SEED (Crucial for doRNG)
  # This ensures every bootstrap sample is reproducible
  registerDoRNG(seed = bootstrap_seed)
  
  # eligible patients without a decision, imputed together with each replicate
  # of the patients with a decision (as in 03, where CRP is imputed in all
  # eligible patients)
  elig_other <- if (!is.null(elig_cohort)) {
    data.table::as.data.table(elig_cohort)[S == 0]
  } else {
    NULL
  }
  
  # 3. Execute the bootstrap loop
  # Creates bootsamples and runs the model to each sample
  # perform in parallel
  bootsamps <- foreach::foreach(
    boot = 1:n_bootstraps,
    .packages = c("dplyr", "data.table"),
    .export = c(
      "filter_terms_from_formula",
      "create_weights",
      "trim_propensity_scores",
      "compute_risk_at_multiple_times",
      "compute_absolute_risk_at_multiple_times",
      "crp_imputation_predictors",
      "impute_crp",
      "impute_crp_bootstrap"
    )
  ) %dorng% {
    tryCatch({
      # resample eligible cohort and baseline; 
      # CRP is imputed again in the replicate
      if (w_meth %in% c("IPSW", "IPSW_IPTW")) {
        elig_b <- setDT(elig_cohort[sample(.N, .N, replace = TRUE)])
        # a resample of all eligible patients: imputed on its own
        elig_b <- impute_crp_bootstrap(
          boot_data = elig_b,
          model_PS = model_PS,
          event_var = event_var,
          time2event_var = time2event_var,
          trt_var = trt_var
        )
        ds_b   <- elig_b[S == 1]
      } else {
        elig_b <- elig_cohort
        ds_b   <- setDT(data[sample(.N, .N, replace = TRUE)])
        # imputed together with a resample of the eligible patients without a
        # decision (on its own when there is no elig_cohort)
        ds_b   <- impute_crp_bootstrap(
          boot_data = ds_b,
          model_PS = model_PS,
          event_var = event_var,
          time2event_var = time2event_var,
          trt_var = trt_var,
          elig_other = elig_other
        )
      }
      
      # Compute absolute risks in weighted subpopulation
      output <- compute_risk_at_multiple_times(
        data = ds_b,
        id_name = id_name,
        horizon = horizon,
        elig_cohort = elig_b,
        model_PS = model_PS,
        model_S = model_S,
        event_var = event_var,
        competing_event_var = competing_event_var,
        time2event_var = time2event_var,
        trt_var = trt_var,
        w_meth = w_meth,
        trim_meth = trim_meth,
        catvar = catvar,
        contvar = contvar
      )
      
      # Identify exactly which columns and rows have non-finite values ---
      invalid_detail <- output |>
        dplyr::mutate(row_index = dplyr::row_number()) |>
        tidyr::pivot_longer(
          cols = dplyr::all_of(cols_to_check),
          names_to = "column",
          values_to = "value"
        ) |>
        dplyr::filter(!is.finite(value)) |>
        dplyr::select(row_index, time, column, value)
      
      if (nrow(invalid_detail) > 0) {
        return(list(
          error = sprintf(
            "Boot %d: Non-finite values in %d cell(s) across column(s): %s",
            boot,
            nrow(invalid_detail),
            paste(unique(invalid_detail$column), collapse = ", ")
          ),
          invalid_cells = invalid_detail,
          # exact rows/cols that are bad
          output = output                   # full output for inspection
        ))
      }
      
      # Tag successful bootstraps with their index for traceability
      output$boot_id <- boot
      output
      
    }, error = function(e) {
      return(list(
        error = paste0("Boot ", boot, " crashed: ", e$message),
        invalid_cells = NULL,
        output = NULL
      ))
    })
  }
  
  # 4. Stop the parallel backend and clean up
  parallel::stopCluster(cl)
  registerDoSEQ() # Returns R to sequential processing mode
  
  ## Error reporting -----------------------------------------------------------
  # Separate the successes from the errors
  errors <- Filter(function(x)
    return("error" %in% names(x)), bootsamps)
  successes <- Filter(function(x)
    return(!"error" %in% names(x)), bootsamps)
  
  n_failed  <- length(errors)
  n_total   <- n_bootstraps
  
  if (n_failed > 0) {
    message(sprintf(
      "\n--- Bootstrap Failure Report: %d / %d failed ---",
      n_failed,
      n_total
    ))
    
    for (err in errors) {
      message("\n", err$error)
      
      # Print per-column breakdown of non-finite values if available
      if (!is.null(err$invalid_cells) &&
          nrow(err$invalid_cells) > 0) {
        message("  Non-finite breakdown by column:")
        col_summary <- err$invalid_cells |>
          dplyr::group_by(column) |>
          dplyr::summarise(
            n_bad_rows   = dplyr::n(),
            bad_at_times = paste(sort(unique(time)), collapse = ", "),
            value_types  = paste(unique(
              dplyr::case_when(
                is.nan(value) ~ "NaN",
                is.infinite(value) ~ ifelse(value > 0, "Inf", "-Inf"),
                is.na(value) ~ "NA"
              )
            ), collapse = ", "),
            .groups = "drop"
          )
        print(as.data.frame(col_summary), row.names = FALSE)
        
        message("  Full output from this bootstrap:")
        print(as.data.frame(err$output))
      }
    }
    
    # Aggregated summary across all failures
    message(paste(
      "\n--- Aggregated column failure counts",
      "across all failed bootstraps ---"
    ))
    all_invalid_cells <- dplyr::bind_rows(lapply(errors, `[[`, "invalid_cells"))
    if (nrow(all_invalid_cells) > 0) {
      agg_summary <- all_invalid_cells |>
        dplyr::group_by(column) |>
        dplyr::summarise(total_bad_cells = dplyr::n(), .groups = "drop") |>
        dplyr::arrange(dplyr::desc(total_bad_cells))
      print(as.data.frame(agg_summary), row.names = FALSE)
    }
  }
  
  ## Combine successes and compute CIs -----------------------------------------
  totalboot <- dplyr::bind_rows(successes) |>
    dplyr::arrange(time)
  
  # Calculate confidence intervals at multiple time points
  totalboot <- totalboot |>
    dplyr::group_by(time) |>
    dplyr::reframe(dplyr::across(
      .cols = dplyr::all_of(cols_to_check),
      ~ quantile(.x, probs = c(0.025, 0.975), na.rm = TRUE)
    ),
    name = c("conf.low", "conf.high")) |>
    dplyr::ungroup()
  
  est_CI_full <- totalboot
  
  # compute 95% CI at horizon
  est_CI <- est_CI_full |>
    dplyr::filter(time == round(horizon))
  low_CI <- est_CI |>
    dplyr::filter(name == "conf.low")
  high_CI <- est_CI |>
    dplyr::filter(name == "conf.high")
  
  # set unit for RMST
  if (unit == "years") {
    div.fact <- 365.25
  } else if (unit == "months") {
    div.fact <- days_per_month
  } else if (unit == "days") {
    div.fact <- 1
  }
  
  return(
    list(
      R0 = as.numeric(est$R0),
      R0_lower = as.numeric(low_CI$R0),
      R0_upper = as.numeric(high_CI$R0),
      R1 = as.numeric(est$R1),
      R1_lower = as.numeric(low_CI$R1),
      R1_upper = as.numeric(high_CI$R1),
      RD = as.numeric(est$RD),
      RD_lower = as.numeric(low_CI$RD),
      RD_upper = as.numeric(high_CI$RD),
      RR = as.numeric(est$RR),
      RR_lower = as.numeric(low_CI$RR),
      RR_upper = as.numeric(high_CI$RR),
      RMST0 = as.numeric(est$RMST0) / div.fact,
      RMST0_lower = as.numeric(low_CI$RMST0) / div.fact,
      RMST0_upper = as.numeric(high_CI$RMST0) / div.fact,
      RMST1 = as.numeric(est$RMST1) / div.fact,
      RMST1_lower = as.numeric(low_CI$RMST1) / div.fact,
      RMST1_upper = as.numeric(high_CI$RMST1) / div.fact,
      dRMST = as.numeric(est$dRMST) / div.fact,
      dRMST_lower = as.numeric(low_CI$dRMST) / div.fact,
      dRMST_upper = as.numeric(high_CI$dRMST) / div.fact,
      HR = as.numeric(est$HR),
      HR_lower = as.numeric(low_CI$HR),
      HR_upper = as.numeric(high_CI$HR),
      est_full = est_full,
      est_CI_full = est_CI_full
    )
  )
}
