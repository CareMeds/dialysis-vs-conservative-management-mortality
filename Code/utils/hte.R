################################################################################
#                                                                              #
#   Utils - hte.R                                                              #
#   Risk model, its performance and HTE (08-10)                                #
#                                                                              #
################################################################################
#
#  Sections and functions
#    1. Continuous HTE (08)
#        fit_risk_model_survival(), fit_risk_model_rms(), compute_measures(),
#        extract_metrics(), cohort_apparent(), cohort_boots(),
#        cohort_optimism(), fit_ITE_model(), compute_HTE()
#    2. Illustration of HTE measures (10)
#        dRMST_from_HR()
#
################################################################################

#==============================================================================#
# 1. Continuous HTE (08) -------------------------------------------------------
#==============================================================================#

#------------------------------------------------------------------------------#
# fit_risk_model_survival()
#   The same risk model as fit_risk_model_rms(), fitted with survival::coxph
#   (Breslow ties), for risk_model_table(), predict() and basehaz().
#   predictors: the model terms as text, set in the calling script. event_var
#   and time2event_var default to the settings of the calling script.
#   Returns: the coxph fit.
#------------------------------------------------------------------------------#
fit_risk_model_survival <- function(data,
                                    predictors,
                                    event_var = outcome_var,
                                    time2event_var = time2outcome_var) {
  risk_formula <- stats::as.formula(paste0(
    "survival::Surv(", time2event_var, ", ", event_var, ") ~ ",
    paste(predictors, collapse = " + ")
  ))
  risk_model_survival <- survival::coxph(
    risk_formula,
    data = data,
    method = "breslow"
  )
  
  return(risk_model_survival)
}

#------------------------------------------------------------------------------#
# fit_risk_model_rms()
#   Risk model (rms::cph, Breslow ties) for event_var within time2event_var,
#   fitted in data. predictors: the model terms as text (e.g. "age",
#   "log(crp_imp + 1)"), set in the calling script. event_var and
#   time2event_var default to the settings of the calling script.
#   Returns: the rms::cph fit (x, y kept).
#------------------------------------------------------------------------------#
fit_risk_model_rms <- function(data,
                               predictors,
                               event_var = outcome_var,
                               time2event_var = time2outcome_var) {
  risk_formula <- stats::as.formula(paste0(
    "survival::Surv(", time2event_var, ", ", event_var, ") ~ ",
    paste(predictors, collapse = " + ")
  ))
  risk_model_rms <- rms::cph(
    risk_formula,
    data   = data,
    method = "breslow",
    y      = TRUE,
    x      = TRUE
  )

  return(risk_model_rms)
}

#------------------------------------------------------------------------------#
# compute_measures()
#   Performance of a risk model at the horizon with pseudo-values
#   (riskRegression::Score): AUC, calibration intercept and slope (GEE on the
#   cloglog scale) and, with plot = TRUE, a loess-smoothed calibration curve.
#   horizon, event_var and time2event_var default to the settings of the calling
#   script. Returns: list with Intercept, Slope, AUC, smooth_pseudos and
#   pseudos.
#------------------------------------------------------------------------------#
compute_measures <- function(risk_model,
                             data,
                             plot = FALSE,
                             horizon = horizon_days,
                             event_var = outcome_var,
                             time2event_var = time2outcome_var) {
  # psuedovalues
  # null.model = FALSE: by default Score() adds a "Null model" (the Kaplan-Meier
  # risk for everyone), whose rows would also enter the calibration
  # intercept/slope and the loess curve
  Score <- riskRegression::Score(
    object = list("model" = risk_model),
    formula = stats::as.formula(paste0(
      "Surv(", time2event_var, ", ", event_var, ") ~ 1"
    )),
    cens.method = "pseudo",
    data = data,
    times = horizon,
    conf.int = TRUE,
    null.model = FALSE,
    plots = "calibration"
  )
  
  # discriminiation, pseudo gave similar values than ipcw
  AUC <- Score$AUC$score[["AUC"]]
  
  # calibration intercept
  pseudos <- data.frame(Score$Calibration$plotframe)
  pseudos$cll_pred <- log(-log(1 - pseudos$risk))
  fit_cal_int <- geepack::geese(
    pseudovalue ~ offset(cll_pred),
    data = pseudos,
    id = riskRegression_ID,
    scale.fix = TRUE,
    family = gaussian,
    mean.link = "cloglog",
    corstr = "independence",
    jack = TRUE
  )
  Intercept <- summary(fit_cal_int)$mean$estimate
  
  # calibration slope
  fit_cal_slope <- geepack::geese(
    pseudovalue ~ offset(cll_pred) + cll_pred,
    data = pseudos,
    id = riskRegression_ID,
    scale.fix = TRUE,
    family = gaussian,
    mean.link = "cloglog",
    corstr = "independence",
    jack = TRUE
  )
  Slope <- 1 + summary(fit_cal_slope)$mean["cll_pred", ]$estimate
  
  # smooth pseudo values for calibration plot
  if (plot) {
    smooth_pseudos <- predict(stats::loess(
      pseudovalue ~ risk,
      data = pseudos,
      degree = 1,
      span = 0.5
    ),
    se = TRUE)
  } else {
    smooth_pseudos <- NA
  }
  
  return(
    list(
      Intercept = Intercept,
      Slope = Slope,
      AUC = AUC,
      smooth_pseudos = smooth_pseudos,
      pseudos = pseudos
    )
  )
}

#------------------------------------------------------------------------------#
# extract_metrics()
#   Named metrics (Intercept, Slope, AUC) from compute_measures() output.
#------------------------------------------------------------------------------#
extract_metrics <- function(m) {
  return(c(
    Intercept = m$Intercept,
    Slope = m$Slope,
    AUC = m$AUC
  ))
}

# helpers to subset the validation metrics by cohort prefix ("elig" or "trt");
# they use apparent, orig_boots and optimism from the calling script (08)
#------------------------------------------------------------------------------#
# cohort_apparent()
#   Apparent (original sample) intercept, slope and AUC for one cohort prefix.
#------------------------------------------------------------------------------#
cohort_apparent <- function(prefix) {
  return(c(
    Intercept = apparent[[paste0(prefix, "_Intercept")]],
    Slope     = apparent[[paste0(prefix, "_Slope")]],
    AUC       = apparent[[paste0(prefix, "_AUC")]]
  ))
}

#------------------------------------------------------------------------------#
# cohort_boots()
#   Bootstrap values of intercept, slope and AUC for one cohort prefix.
#------------------------------------------------------------------------------#
cohort_boots <- function(prefix) {
  return(data.frame(
    Intercept = orig_boots[[paste0(prefix, "_Intercept")]],
    Slope     = orig_boots[[paste0(prefix, "_Slope")]],
    AUC       = orig_boots[[paste0(prefix, "_AUC")]]
  ))
}

#------------------------------------------------------------------------------#
# cohort_optimism()
#   Optimism of intercept, slope and AUC for one cohort prefix.
#------------------------------------------------------------------------------#
cohort_optimism <- function(prefix) {
  return(c(
    Intercept = optimism[[paste0(prefix, "_Intercept")]],
    Slope     = optimism[[paste0(prefix, "_Slope")]],
    AUC       = optimism[[paste0(prefix, "_AUC")]]
  ))
}

#------------------------------------------------------------------------------#
# fit_ITE_model()
#   Weighted Cox model (Breslow ties) with treatment, the effect modifier and
#   their interaction: trt_var * modifier. weights_var: the column of data with
#   the weights (e.g. "sw_IPTW"); with non-integer weights coxph uses the robust
#   (sandwich) variance. event_var and time2event_var default to the settings
#   of the calling script. Returns: the coxph fit (x, y kept).
#------------------------------------------------------------------------------#
fit_ITE_model <- function(data,
                          weights_var,
                          trt_var,
                          modifier,
                          event_var = outcome_var,
                          time2event_var = time2outcome_var) {
  ITE_formula <- stats::as.formula(paste0(
    "survival::Surv(", time2event_var, ", ", event_var, ") ~ ",
    trt_var, " * ", modifier
  ))
  # weights as the column name itself, so they are always taken from data
  ITE_model_survival <- eval(bquote(survival::coxph(
    ITE_formula,
    data = data,
    method = "breslow",
    weights = .(as.name(weights_var)),
    x = TRUE,
    y = TRUE
  )))
  
  return(ITE_model_survival)
}

#------------------------------------------------------------------------------#
# compute_HTE()
#   Effect measures across values of one effect modifier, from an IPTW-weighted
#   Cox model with trt x effect modifier (add_interaction = TRUE) or trt +
#   effect modifier. For each value in effect_modifier_range: risks under both
#   treatments at the horizon, RD (in percentage points), RR, dRMST (in `unit`) and HR;
#   p_for_HTE is the p-value of the interaction.
#------------------------------------------------------------------------------#
compute_HTE <- function(data,
                        unit = "months",
                        horizon, 
                        days_per_month = 30.44,
                        event_var,
                        time2event_var,
                        effect_modifier = "lp_risk",
                        effect_modifier_range,
                        add_interaction = TRUE,
                        test_absolute_HTE = TRUE,
                        test_relative_HTE = TRUE) {
  # 0. Set formula
  data <- copy(data)
  data[, `:=`
       (
         effect_modifier = as.numeric(get(effect_modifier)),
         trt = as.numeric(trt) - 1,
         time = get(time2event_var),
         event = get(event_var)
       )]
  # if (effect_modifier == "female") {
  #   data[, effect_modifier := effect_modifier - 1]
  # }
  
  # 1. Fit model using rms (ensures rcs is handled correctly)
  out <- paste0("survival::Surv(", time2event_var, ", ", event_var, ") ~ trt")
  benefit_magnification <- as.formula(paste0(out, " + effect_modifier"))
  fit_effect_modification <- survival::coxph(
    as.formula(paste0(out, " * effect_modifier")),
    data = data,
    weights = data$sw_IPTW,
    robust = TRUE,
    x = TRUE,
    y = TRUE
  )
  
  # select model to compute measures for
  if (add_interaction) {
    fit <- fit_effect_modification
  } else {
    fit <- survival::coxph(
      benefit_magnification,
      data = data,
      weights = data$sw_IPTW,
      robust = TRUE,
      x = TRUE,
      y = TRUE
    )
  }
  
  # 2. Define prediction grid
  pred_grid_0 <- data.frame(
    trt = 0,
    effect_modifier = effect_modifier_range
    # `trt*effect_modifier` = 0
  )
  pred_grid_1 <- data.frame(
    trt = 1,
    effect_modifier = effect_modifier_range
    # `trt*effect_modifier` = effect_modifier_range
  )
  
  # 3. Generate Survival Objects
  sf_0 <- survival::survfit(fit, newdata = pred_grid_0)
  sf_1 <- survival::survfit(fit, newdata = pred_grid_1)
  
  # 4. Absolute Risk (at specific horizon)
  # 1 - S(t) = Probability of event occurring
  risk_0 <- as.numeric(1 - summary(sf_0, times = horizon)$surv)
  risk_1 <- as.numeric(1 - summary(sf_1, times = horizon)$surv)
  
  # 5. Restricted Mean Survival Time (RMST)
  # Extracting the restricted mean (area under S(t))
  s0_tab <- summary(sf_0, rmean = horizon)$table
  s1_tab <- summary(sf_1, rmean = horizon)$table
  
  # Handle potential column naming variance (*rmean vs rmean)
  if (unit == "years") {
    div.fact <- 365.25
  } else if (unit == "months") {
    div.fact <- days_per_month
  } else if (unit == "days") {
    div.fact <- 1
  }
  RMST_0 <- as.numeric(s0_tab[, "rmean"]) / div.fact
  RMST_1 <- as.numeric(s1_tab[, "rmean"]) / div.fact
  
  # 6. Hazard Ratio (HR)
  # For interaction models with splines, it is safest to predict the
  # log(HR) as the difference in Linear Predictors (LP)
  lp_0 <- predict(fit, newdata = pred_grid_0, type = "lp")
  lp_1 <- predict(fit, newdata = pred_grid_1, type = "lp")
  HR   <- exp(lp_1 - lp_0)
  
  # Print tests
  if (test_relative_HTE) {
    p_for_HTE <- summary(fit_effect_modification)$coefficients["trt:effect_modifier",
                                                               "Pr(>|z|)"]
  } else {
    p_for_HTE <- NA
  }
  
  # 7. Consolidate results
  return(
    data.frame(
      effect_modifier_range = effect_modifier_range,
      risk_0 = risk_0,
      risk_1 = risk_1,
      RD     = (risk_1 - risk_0) * 100,
      RR     = risk_1 / risk_0,
      dRMST  = RMST_1 - RMST_0,
      HR     = HR,
      p_for_HTE = p_for_HTE
    )
  )
}

#==============================================================================#
# 2. Illustration of HTE measures (10) -----------------------------------------
#==============================================================================#

#------------------------------------------------------------------------------#
# dRMST_from_HR()
#   RMST difference (treated - control) up to tau from the control mortality
#   risk at tau and a hazard ratio, assuming exponential survival (used for
#   eFigure M4).
#------------------------------------------------------------------------------#
dRMST_from_HR <- function(mortality_risk, hr, tau = 1) {
  lambda      <- -log(1 - mortality_risk) / tau
  rmst_ctrl   <- (1 - exp(-lambda * tau)) / lambda
  lambda_t    <- lambda * hr
  rmst_treat  <- (1 - exp(-lambda_t * tau)) / lambda_t
  return(rmst_treat - rmst_ctrl)
}
