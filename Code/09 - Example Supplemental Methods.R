################################################################################
#                                                                              #
#   Decision for dialysis versus conservative management                       #
#   PART 9 - Example ITE calculation for one patient (eMethods 3)              #
#                                                                              #
################################################################################
#
#  Purpose  Works out, step by step and by hand, the predicted risk and the
#           individual treatment effect (RD, dRMST, HR) of one patient, and
#           checks every step against predict() / survfit().
#  Input    cohort_with_prob_<h>y.Rdata (08)
#  Output   Other/Table_example_patient_eMethods3.xlsx
#
#  Sections
#    0. Set-up
#    1. Select patient
#    2. Predicted risk (risk model)
#    3. Individual treatment effect (ITE model)
#    4. Save the worked example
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

# load library
library(data.table)

# load functions
source("Code/utils/hte.R")
source("Code/utils/tables.R")

# load data
load(file.path(
  data_path,
  paste0("cohort_with_prob_", horizon_yrs, "y.Rdata")
))

#==============================================================================#
# 1. Select patient ------------------------------------------------------------
#==============================================================================#
# predictor values of the patient for the risk model and the ITE model (trt,
# linear predictor of the risk model and their product)
nr_patient <- 1
patients_risk <- baseline[, c("age",
                              "egfr2021",
                              "cancer",
                              "dm",
                              "ihd",
                              "vhd",
                              "pvd",
                              "female",
                              "albumin",
                              "log_crp")]
patient_risk <- as.numeric(as.matrix(patients_risk[nr_patient, ]))
patients_ITE <- baseline[, c("trt", "lp_risk")]
patient_ITE <- as.numeric(as.matrix(patients_ITE[nr_patient, ]))
patient_ITE <- c(patient_ITE, patient_ITE[1] * patient_ITE[2])

#==============================================================================#
# 2. Predicted risk (risk model) -----------------------------------------------
#==============================================================================#
# lp = sum(coef * (x - mean(x))); risk = 1 - exp(-H0(horizon) * exp(lp))
elig_surv_outcome <- survival::Surv(elig_cohort[[time2outcome_var]], 
                                    elig_cohort[[outcome_var]])

# extract coefficients
coef_risk <- table_risk$coef

# extract means
centers_risk <- table_risk$centers

# manual calculation linear predictor
manual_lp_risk <- sum(coef_risk * (patient_risk - centers_risk))
manual_lp_risk

# check using predict
# risk_predictors: the predictors of the risk model, saved by 08
risk_model <- fit_risk_model_survival(data = elig_cohort,
                                      predictors = risk_predictors)
predict(risk_model, newdata = baseline[nr_patient, ], type = "lp")

# baseline hazard
bh_risk <- survival::basehaz(risk_model)
# cumulative hazard at the last event time at or before the horizon (as in
# risk_model_table)
h0_risk <- bh_risk$hazard[max(which(bh_risk$time <= horizon_days))]
h0_risk
table_risk$h0

# predicted probability
manual_prob_risk <- 1 - exp(-h0_risk * exp(manual_lp_risk))
manual_prob_risk

# check with function
PredictionTools::fun.event(h0 = h0_risk, lp = manual_lp_risk)

#==============================================================================#
# 3. Individual treatment effect (ITE model) -----------------------------------
#==============================================================================#
# risk under dialysis (trt = 1) and under conservative management (trt = 0, the
# counterfactual) from the IPTW-weighted ITE model; RD, dRMST and HR are their
# contrasts

## Under dialysis --------------------------------------------------------------
# ITE model
coef_ITE <- ITE_model_lp$coef

# centers
centers_ITE <- ITE_model_lp$centers

# manual calculation linear predictor
manual_lp_ITE <- sum(coef_ITE * (patient_ITE - centers_ITE))
manual_lp_ITE

# check using predict
ITE_model <- fit_ITE_model(data = baseline, 
                           weights_var = "sw_IPTW",
                           trt_var = trt_var,
                           modifier = "lp_risk")
predict(ITE_model, newdata = baseline[nr_patient, ], type = "lp")

# baseline hazard
bh_ITE <- survival::basehaz(ITE_model)
h0_ITE <- bh_ITE$hazard[max(which(bh_ITE$time <= horizon_days))]
h0_ITE
ITE_model_lp$h0

# predicted probability
manual_prob_ITE <- 1 - exp(-h0_ITE * exp(manual_lp_ITE))
manual_prob_ITE

# check with function
PredictionTools::fun.event(h0 = h0_ITE, lp = manual_lp_ITE)

# check with original code
newdata_dialysis <- data.frame(trt = as.factor(1), lp_risk = patient_ITE[2])
surv_dialysis <- survival::survfit(ITE_model, newdata = newdata_dialysis)
risk_dialysis <- 1 - summary(surv_dialysis, times = horizon_days)$surv

## Under conservative management (counterfactual) ------------------------------
# counterfactual patient
patient_ITE_counterfactual <- data.frame(trt = 0,
                                         lp_risk = patient_ITE[2],
                                         `trt * lp_risk` = 0)

# counterfactual lp
manual_lp_ITE_counterfactual <- sum(coef_ITE * (patient_ITE_counterfactual -
                                                  centers_ITE))
manual_lp_ITE_counterfactual

# check lp
patient_ITE_counterfactual$trt <- as.factor(patient_ITE_counterfactual$trt)
predict(ITE_model, newdata = patient_ITE_counterfactual, type = "lp")
patient_ITE_counterfactual$trt <- 0

# counterfactual predicted probability
manual_prob_ITE_counterfactual <- 1 - exp(-h0_ITE *
                                            exp(manual_lp_ITE_counterfactual))
manual_prob_ITE_counterfactual

# check with function
PredictionTools::fun.event(h0 = h0_ITE, lp = manual_lp_ITE_counterfactual)

# check with original code
newdata_cm <- data.frame(trt = as.factor(0), lp_risk = patient_ITE[2])
surv_cm <- survival::survfit(ITE_model, newdata = newdata_cm)
risk_cm <- 1 - summary(surv_cm, times = horizon_days)$surv

## Treatment effects -----------------------------------------------------------
# risk difference
RD <- manual_prob_ITE - manual_prob_ITE_counterfactual
RD

# check
as.numeric(risk_dialysis - risk_cm)

# dRMST
rmst_dialysis <- as.numeric(summary(surv_dialysis, 
                                    rmean = horizon_days)$table["rmean"]) / days_per_month
rmst_cm <- as.numeric(summary(surv_cm, 
                              rmean = horizon_days)$table["rmean"]) / days_per_month

# hazard ratio
HR <- exp(manual_lp_ITE - manual_lp_ITE_counterfactual)
HR

# check
exp(ITE_model_lp$coef["trt1"])

#==============================================================================#
# 4. Save the worked example ---------------------------------------------------
#==============================================================================#
# save the worked example to Excel (one row per step)
example_patient <- create_example_patient_table(
  patient = baseline[nr_patient, ],
  coef_risk = coef_risk,
  patient_risk = patient_risk,
  centers_risk = centers_risk,
  manual_lp_risk = manual_lp_risk,
  h0_risk = h0_risk,
  manual_prob_risk = manual_prob_risk,
  coef_ITE = coef_ITE,
  patient_ITE = patient_ITE,
  centers_ITE = centers_ITE,
  manual_lp_ITE = manual_lp_ITE,
  h0_ITE = h0_ITE,
  manual_prob_ITE = manual_prob_ITE,
  patient_ITE_counterfactual = patient_ITE_counterfactual,
  manual_lp_ITE_counterfactual = manual_lp_ITE_counterfactual,
  manual_prob_ITE_counterfactual = manual_prob_ITE_counterfactual,
  RD = RD,
  rmst_dialysis = rmst_dialysis,
  rmst_cm = rmst_cm,
  HR = HR
)
openxlsx::write.xlsx(
  example_patient,
  file = paste0(results_path, "Supplemental/eMethods_3_example_patient.xlsx")
)
