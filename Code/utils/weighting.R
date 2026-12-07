################################################################################
#                                                                              #
#   Utils - weighting.R                                                        #
#   CRP imputation, propensity scores, weights and trimming                    #
#                                                                              #
################################################################################
#
#  Weighting methods (w_meth)
#    unweighted   w = 1
#    IPTW         stabilized inverse probability of treatment weights (ATE)
#    IPSW         inverse probability of selection weights: patients with a
#    decision
#                 weighted to all eligible patients (model_S)
#    IPSW_IPTW    IPSW x IPTW (generalizability of the ATE)
#    SMR_ATT      standardized mortality ratio weights for the ATT
#    SMR_ATU      standardized mortality ratio weights for the ATU
#    overlap      overlap weights
#    Fine_ATE /   fine stratification weights (not used in the paper)
#    Fine_ATT
#
#  Trimming methods (trim_meth)
#    common_range  PS outside the range shared by both groups
#    Crump         PS outside (0.1, 0.9)
#    Stürmer       PS below the 5th percentile in the treated or above the 95th
#                  percentile in the untreated
#    Walker        preference score outside (0.3, 0.7)
#
#  Sections and functions
#    1. Weights (03)
#        crp_imputation_predictors(), impute_crp(), filter_terms_from_formula(),
#        create_weights()
#    2. Descriptives (04)
#        factors_to_numeric()
#    3. ATE (05)
#        trim_propensity_scores(), impute_crp_bootstrap()
#
################################################################################

#==============================================================================#
# 1. Weights (03) --------------------------------------------------------------
#==============================================================================#

#------------------------------------------------------------------------------#
# crp_imputation_predictors()
#   Predictors of the CRP imputation model taken from the propensity score
#   model: every variable of model_PS except the treatment and CRP itself.
#------------------------------------------------------------------------------#
crp_imputation_predictors <- function(model_PS, trt_var = "trt") {
  return(setdiff(all.vars(model_PS), c(trt_var, "crp", "crp_imp", "log_crp")))
}

#------------------------------------------------------------------------------#
# impute_crp()
#   Single imputation of CRP (mice, pmm on log(CRP + 1)) with the model_PS
#   variables, decision group (trt 1/0/NA) and outcome (event, Nelson-Aalen
#   hazard; White & Royston 2009). seed = NA uses the current random stream
#   (bootstrap). Returns: crp_imp in the order of data (observed values
#   unchanged).
#------------------------------------------------------------------------------#
impute_crp <- function(data,
                       model_PS,
                       event_var,
                       time2event_var,
                       trt_var = "trt",
                       seed = NA) {
  data <- data.table::as.data.table(data)
  predictors <- crp_imputation_predictors(model_PS = model_PS, trt_var = trt_var)
  # nothing to impute
  if (!anyNA(data$crp))
    return(data$crp)
  
  # imputation data: predictors, decision group, outcome and log(CRP + 1) (to be
  # imputed)
  trt <- data[[trt_var]]
  imp_data <- data.frame(
    data[, predictors, with = FALSE],
    decision_group = factor(data.table::fifelse(is.na(trt), "none", 
                                                as.character(trt))),
    event = data[[event_var]],
    cumhaz = mice::nelsonaalen(data.frame(time = data[[time2event_var]], 
                                          status = data[[event_var]]), 
                               time, 
                               status),
    log_crp1 = log(data$crp + 1)
  )
  
  # predictive mean matching for CRP; one iteration is enough when CRP is the
  # only incomplete variable (the iterations only matter when several variables
  # are imputed in turn)
  method <- mice::make.method(imp_data)
  method[["log_crp1"]] <- "pmm"
  n_incomplete <- sum(colSums(is.na(imp_data)) > 0)
  imp <- mice::mice(
    imp_data,
    m = 1,
    method = method,
    maxit = if (n_incomplete == 1)
      1
    else
      5,
    seed = seed,
    printFlag = FALSE
  )
  log_crp1_completed <- mice::complete(imp, 1)$log_crp1
  
  # back to the CRP scale; observed values are kept as they are
  return(data.table::fifelse(is.na(data$crp),
                             exp(log_crp1_completed) - 1, 
                             data$crp))
}

#------------------------------------------------------------------------------#
# filter_terms_from_formula()
#   Removes every right-hand side term that contains one of exclude_vars from a
#   formula.
#------------------------------------------------------------------------------#
filter_terms_from_formula <- function(formula, exclude_vars) {
  # Extract the LHS and RHS of the formula
  lhs <- formula[[2]]
  rhs <- xfun::attr2(terms(formula), "term.labels")
  
  # Filter RHS terms
  filtered_rhs <- rhs[!sapply(rhs, function(term) {
    return(any(sapply(exclude_vars, function(var)
      return(
        grepl(var, term)
      ))))
  })]
  
  # Recreate the formula with the original LHS and filtered RHS
  return(stats::reformulate(filtered_rhs, response = lhs))
}

#------------------------------------------------------------------------------#
# create_weights()
#   Fits the propensity score model (logistic; variables with a single level in
#   data are dropped) and computes the weights of w_meth. elig_cohort and
#   model_S are needed for IPSW and IPSW_IPTW only.
#   Returns: list with data (with ps and w), dist (weight histograms if verbose,
#   else NA),
#            coef_ps, lower_ps and upper_ps (PS model coefficients with Wald 95%
#            CI).
#------------------------------------------------------------------------------#
create_weights <- function(data,
                           id_name,
                           trt_var = "trt",
                           elig_cohort = NULL,
                           model_PS,
                           model_S = NULL,
                           w_meth = "IPTW",
                           catvar = NULL,
                           contvar = NULL,
                           verbose = TRUE) {
  ## Propensity score model ----------------------------------------------------
  # extract data
  data <- copy(data)
  data$trt <- data[, ..trt_var]
  
  # Remove categorical variables with a single level from the ps formula
  all_vars <- all.vars(model_PS)[-1]  # drop outcome
  
  # Use table() for both factors and non-factors - captures zero-count levels in
  # factors
  vars_with_single_level <- all_vars[sapply(all_vars, function(v) {
    x <- data[[v]]
    x_clean <- x[!is.na(x)]
    tbl <- table(x_clean)
    non_zero_levels <- sum(tbl > 0)
    return(non_zero_levels < 2)
  })]
  if (length(vars_with_single_level) != 0) {
    cat("Excluded variables from propensity score model: ",
        vars_with_single_level,
        "\n")
  }
  model_PS_updated <- filter_terms_from_formula(formula = model_PS, 
                                                exclude_vars = vars_with_single_level)
  
  # fit logistic regression for PS
  denom.fit <- suppressWarnings(stats::glm(
    model_PS_updated,
    family = stats::binomial(),
    data = data
  ))
  # return coefficients of propensity score model
  coef_ps <- coef(denom.fit)
  # Wald intervals beta_hat +/- 1.96*SE(beta_hat) sufficient for large samples
  ci_ps <- confint.default(denom.fit)
  
  # variance inflation factor
  # print(car::vif(denom.fit, type="terms"))
  
  ## Weights per method --------------------------------------------------------
  # attach ps
  data[, ps := as.numeric(stats::predict(denom.fit, type = "response"))]
  
  # IPTW (stabilized), IPSW and IPSW x IPTW
  if (w_meth == "unweighted") {
    data$w <- rep(1, nrow(data))
  } else if (w_meth == "IPTW" |
             w_meth == "IPSW" | w_meth == "IPSW_IPTW") {
    # numerator of weights
    numer.fit <- stats::glm(trt ~ 1, family = binomial(), data = data)
    pred_num <- stats::predict(numer.fit, type = "response")
    
    # calculation of Stablized weights (mean of all weights == 1)
    # weighted pseudopopulation will be as large as original population
    IPTW_weights <- ifelse(data$trt == 0, ((1 - pred_num) / (1 - data$ps)),
                           (pred_num / data$ps))
    
    # predict probability of being in eligible cohort for each individual in the
    # analysis data
    if (w_meth == "IPSW" | w_meth == "IPSW_IPTW") {
      # fit selection model (as you already did)
      fit_S <- stats::glm(model_S, family = binomial(), data = elig_cohort)
      
      # get P(S = 1 | X) for everyone
      pred_S <- stats::predict(fit_S, newdata = elig_cohort, type = "response")
      
      # one weight per patient, keyed by ID
      IPSW_dt <- data.table::data.table(LOPNR = elig_cohort[[id_name]][elig_cohort$S == 1], 
                                        IPSW = 1 / pred_S[elig_cohort$S == 1])
      
      # attach to the analysis data by ID
      order_weights <- match(data[[id_name]], IPSW_dt$LOPNR)
      IPSW_weights <- IPSW_dt$IPSW[order_weights]
    }
    
    # final weight
    data[, w := switch(
      w_meth,
      IPTW    = IPTW_weights,
      IPSW    = IPSW_weights,
      IPSW_IPTW = IPTW_weights * IPSW_weights
    )]
  } else if (w_meth == "SMR_ATT") {
    # STANDARDIZED MORTALITY RATIO FOR ATT
    data$w <- ifelse(data$trt == 0, (data$ps / (1 - data$ps)), 1)
  } else if (w_meth == "SMR_ATU") {
    # STANDARDIZED MORTALITY RATIO FOR ATU
    data$w <- ifelse(data$trt == 0, 1, ((1 - data$ps) / data$ps))
  } else if (w_meth == "Fine_ATE") {
    # FINE STRATIFICATION ATE
    psfinestrat <- WeightIt::weightit(
      stats::as.formula(trt ~ 1),
      data = data,
      method = NULL,
      estimand = "ATE",
      stabilize = TRUE,
      focal = NULL,
      by = NULL,
      s.weights = NULL,
      ps = data$ps,
      moments = NULL,
      int = FALSE,
      subclass = 50,
      missing = NULL,
      verbose = FALSE,
      include.obj = FALSE
    )
    
    data$w <- psfinestrat[["weights"]]
  } else if (w_meth == "Fine_ATT") {
    # FINE STRATIFICATION ATT
    psfinestrat <- WeightIt::weightit(
      stats::as.formula(trt ~ 1),
      data = data,
      method = NULL,
      estimand = "ATT",
      stabilize = TRUE,
      focal = NULL,
      by = NULL,
      s.weights = NULL,
      ps = data$ps,
      moments = NULL,
      int = FALSE,
      subclass = 50,
      missing = NULL,
      verbose = FALSE,
      include.obj = FALSE
    )
    
    data$w <- psfinestrat[["weights"]]
  } else if (w_meth == "overlap") {
    # overlap weights
    data$w <- ifelse(
      data$trt == 0,
      # control
      data$ps,
      # treated
      1 - data$ps
    )
  }
  
  ## Distribution of the weights (verbose = TRUE) ------------------------------
  if (w_meth != "" & verbose) {
    # distribution of weights
    h_overall = create_histogram(x = data$w,
                                 title = paste("Overall distribution of",
                                               w_meth))
    
    data0 <- data[trt == 0, "w"]
    h0 = create_histogram(x = data0$w,
                          title = paste("Distribution of", w_meth, "within A0"))
    
    data1 <- data[trt == 1, "w"]
    h1 = create_histogram(x = data1$w,
                          title = paste("Distribution of", w_meth, "within A1"))
    
    # Combine plots (wrap_plots: works without library(patchwork))
    dist <- patchwork::wrap_plots(h_overall, h0, h1, nrow = 1)
    
    # create table of summary statistics
    print("Summary statistics of weights")
    
    # Overall summary
    results_overall <- data[, .(
      Min = min(w, na.rm = TRUE),
      Q1 = quantile(w, 0.25, na.rm = TRUE),
      Median = median(w, na.rm = TRUE),
      Mean = mean(w, na.rm = TRUE),
      Q3 = quantile(w, 0.75, na.rm = TRUE),
      Max = max(w, na.rm = TRUE)
    )]
    results_overall[, trt := "Overall"]
    
    # Stratified summary
    results_strat <- data[, .(
      Min = min(w, na.rm = TRUE),
      Q1 = quantile(w, 0.25, na.rm = TRUE),
      Median = median(w, na.rm = TRUE),
      Mean = mean(w, na.rm = TRUE),
      Q3 = quantile(w, 0.75, na.rm = TRUE),
      Max = max(w, na.rm = TRUE)
    ), by = trt]
    
    # Combine and reorder columns so 'trt' is first
    results <- data.table::rbindlist(list(results_overall, results_strat),
                                     use.names = TRUE,
                                     fill = TRUE)
    # (the treatment column is always called trt here: data$trt is made from
    # trt_var above)
    data.table::setcolorder(results, c("trt", setdiff(names(results), "trt")))
    print(results)
  } else{
    dist <- NA
  }
  
  return(list(
    data = data,
    dist = dist,
    coef_ps = coef_ps,
    lower_ps = ci_ps[, 1],
    upper_ps = ci_ps[, 2]
  ))
}

#==============================================================================#
# 2. Descriptives (04) ---------------------------------------------------------
#==============================================================================#

#------------------------------------------------------------------------------#
# factors_to_numeric()
#   Makes binary factors numeric (0/1) and, with expand = TRUE, multi-level
#   factors dummies (one column per level), e.g. to compute means and SDs for
#   the SMDs in 04; the data itself keeps its factors (made in 02). Returns a
#   numeric data.table: continuous, binary, dummies.
#------------------------------------------------------------------------------#
factors_to_numeric <- function(dt, catvar, contvar, expand = TRUE) {
  if (expand) {
    # count number of levels for each variable
    n_levels <- sapply(dt[, ..catvar], nlevels)
    binary_fac <- catvar[n_levels == 2]
    
    # create dummies for variables with more than two levels
    multi_fac  <- catvar[n_levels > 2]
    dummy_list <- lapply(multi_fac, function(v) {
      mm <- model.matrix(~ get(v) - 1, data = dt)
      colnames(mm) <- paste0(v, "_", sub("^get\\(v\\)", "", colnames(mm)))
      return(as.data.table(mm))
    })
  } else{
    binary_fac <- catvar
    dummy_list <- list()
  }
  
  # make binary variables numeric
  bin_dt <- dt[, lapply(.SD, function(x)
    return(as.numeric(x) - 1)), .SDcols = binary_fac]
  
  # combine continuous, binary, and multiple levels variables
  dt_num <- cbind(dt[, ..contvar], bin_dt, do.call(cbind, dummy_list))
  
  return(dt_num)
}

#==============================================================================#
# 3. ATE (05) ------------------------------------------------------------------
#==============================================================================#

#------------------------------------------------------------------------------#
# trim_propensity_scores()
#   Trims on the PS (common range, Crump, Stürmer or Walker) and re-estimates PS
#   and weights in the trimmed sample (unless w_meth = "unweighted").
#   Returns: list with overlap (the patients kept; with re-estimated weights:
#   the output of
#            create_weights()) and nonoverlap (the patients trimmed).
#------------------------------------------------------------------------------#
trim_propensity_scores <- function(data,
                                   id_name,
                                   trt_var = "trt",
                                   w_meth = "unweighted",
                                   model_PS,
                                   catvar,
                                   contvar,
                                   trim_meth = "common_range") {
  # extract data
  data <- copy(data)
  data$trt <- data[, ..trt_var]
  
  # compute propensity scores
  data$ps <- create_weights(
    data = data,
    id_name = id_name,
    model_PS = model_PS,
    w_meth = w_meth,
    catvar = catvar,
    contvar = contvar,
    verbose = FALSE
  )$data$ps
  
  if (trim_meth == "common_range") {
    # Get min and max PS for each group
    ps_control <- data[trt == 0]
    # w_control <- eval(parse(text = paste0("ps_control$", PS_varname)))
    control_min <- min(ps_control$ps)
    control_max <- max(ps_control$ps)
    
    ps_treatment <- data[trt == 1]
    # w_treatment <- eval(parse(text = paste0("ps_treatment$", PS_varname)))
    treatment_min <- min(ps_treatment$ps)
    treatment_max <- max(ps_treatment$ps)
    
    # Find non-overlapping region
    low_region_control <- ps_control[ps < max(treatment_min, control_min)]
    low_region_treatment <- ps_treatment[ps < max(treatment_min, control_min)]
    high_region_control <- ps_control[ps > min(treatment_max, control_max)]
    high_region_treatment <- ps_treatment[ps > min(treatment_max, control_max)]
    nonoverlap <- dplyr::bind_rows(
      low_region_control,
      low_region_treatment,
      high_region_control,
      high_region_treatment
    )
    
    # Trimming non-overlapping region
    overlap <- data[(ps >= max(control_min, treatment_min)) &
                      (ps <= min(control_max, treatment_max))]
  } else if (trim_meth == "Crump") {
    # PS between 0.1 and 0.9
    nonoverlap <- data[ps <= 0.1 | ps >= 0.9]
    overlap <- data[ps > 0.1 & ps < 0.9]
  } else if (trim_meth == "Stürmer") {
    # fifth PS percentile in the treated
    PS_5_treated <- quantile(data$ps[data$trt == 1], prob = 0.05)
    # 95th PS percentile in the untreated
    PS_95_untreated <- quantile(data$ps[data$trt == 0], prob = 0.95)
    
    # define nonoverlap and overlap region
    nonoverlap <- data[ps <= PS_5_treated | ps >= PS_95_untreated]
    overlap <- data[ps > PS_5_treated & ps < PS_95_untreated]
  } else if (trim_meth == "Walker") {
    # preference score is defined as the logit of the PS minus the logit of the
    # treatment prevalence
    trt_prev <- sum(data$trt == 1) / nrow(data)
    data$pref_score <- plogis(qlogis(data$ps) - qlogis(trt_prev))
    
    # define nonoverlap and overlap region
    nonoverlap <- data[pref_score <= 0.3 | pref_score >= 0.7]
    overlap <- data[pref_score > 0.3 & pref_score < 0.7]
  }
  
  if (w_meth != "unweighted") {
    # re-estimate weights in overlap region
    overlap <- create_weights(
      data = overlap,
      id_name = id_name,
      model_PS = model_PS,
      w_meth = w_meth,
      catvar = catvar,
      contvar = contvar,
      verbose = FALSE
    )
  }
  
  return(list(overlap = overlap, nonoverlap = nonoverlap))
}

#------------------------------------------------------------------------------#
# impute_crp_bootstrap()
#   Repeats the CRP imputation of 03 in a bootstrap replicate: boot_data is
#   imputed together with a resample of elig_other (eligible patients without a
#   decision; NULL if boot_data already resamples all eligible patients).
#   Returns boot_data with crp_imp.
#------------------------------------------------------------------------------#
impute_crp_bootstrap <- function(boot_data,
                                 model_PS,
                                 event_var,
                                 time2event_var,
                                 trt_var = "trt",
                                 elig_other = NULL) {
  boot_data <- data.table::copy(data.table::as.data.table(boot_data))
  if (is.null(elig_other) || nrow(elig_other) == 0) {
    boot_data[, crp_imp := impute_crp(
      data = boot_data,
      model_PS = model_PS,
      event_var = event_var,
      time2event_var = time2event_var,
      trt_var = trt_var
    )]
    return(boot_data[])
  }
  # impute the bootstrap sample stacked on a resample of the patients without a
  # decision, then keep the values of the bootstrap sample (its rows come first)
  cols <- unique(c(
    "crp",
    crp_imputation_predictors(model_PS = model_PS, trt_var = trt_var),
    trt_var,
    event_var,
    time2event_var
  ))
  other_b <- data.table::as.data.table(elig_other)[sample(nrow(elig_other), 
                                                          replace = TRUE),
                                                   cols, with = FALSE]
  # patients without a decision have no treatment
  other_b[, (trt_var) := NA]
  stacked <- rbind(boot_data[, cols, with = FALSE], other_b)
  crp_all <- impute_crp(
    data = stacked,
    model_PS = model_PS,
    event_var = event_var,
    time2event_var = time2event_var,
    trt_var = trt_var
  )
  boot_data[, crp_imp := crp_all[seq_len(nrow(boot_data))]]
  return(boot_data[])
}
