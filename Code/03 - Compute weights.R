################################################################################
#                                                                              #
#   Decision for dialysis versus conservative management                       #
#   PART 3 - Compute weights                                                   #
#                                                                              #
################################################################################
#
#  Purpose  Imputes missing CRP, fits the propensity score (PS) model and the
#           selection (transportability) model, and computes the weights for
#           all weighting methods used in the analyses.
#  Input    analysis_data_cohort.Rdata, analysis_data_elig_cohort.Rdata (02)
#  Output   cohort_with_weights_<h>y.Rdata (baseline with weights sw_<method>,
#           elig_cohort, models and variable lists used by 04-13)
#           eTable 5 (weight summaries), PS model coefficients (Results/Other)
#
#  Sections
#    0. Set-up and variable lists
#    1. Propensity score model
#    2. Single imputation of missing CRP
#    3. IPTW weights and PS model diagnostics
#    4. Weights for all weighting methods
#    5. Save
#
################################################################################

#==============================================================================#
# 0. Set-up and variable lists -------------------------------------------------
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

# load functions
source("Code/utils/formatting.R")
source("Code/utils/weighting.R")
source("Code/utils/plots.R")
source("Code/utils/tables.R")

# load data
load(file.path(data_path, "analysis_data_elig_cohort.Rdata"))
elig_cohort <- cohort_final
load(file.path(data_path, "analysis_data_cohort.Rdata"))
baseline <- cohort_final

# follow-up end for the chosen time horizon (02 makes one per horizon, e.g.
# followup_end_2y)
followup_end_var <- paste0("followup_end_", horizon_yrs, "y")
elig_cohort[, followup_end := get(followup_end_var)]
baseline[, followup_end := get(followup_end_var)]

# define trt_var (id_name is set in Run all.R)
trt_var <- "trt"

# CRP not measured in the past year (1 = missing), for the full descriptive
# tables only
elig_cohort[, missing_crp := factor(as.integer(is.na(crp)), levels = c(0, 1))]
baseline[, missing_crp := factor(as.integer(is.na(crp)), levels = c(0, 1))]

## Variable lists for the baseline tables --------------------------------------
# Set variables to include in the baseline table
# (only used for tables and SMDs, not in the weighting models; male shows both
# sexes as rows)
listvar_main <- c(
  "age",
  "female",
  "male",
  "Davies_score",
  "egfr2021",
  "egfr_cat",
  "sbp",
  "dbp",
  "calcium_total",
  "phosphate",
  "albumin",
  "hb",
  "cancer",
  "ihd",
  "pvd",
  "hf",
  "dm",
  "psycho",
  "hyperten",
  "aki",
  "bblock",
  "calblock",
  "diuretic",
  "rasi",
  "lipid",
  "phosbinder",
  "esa",
  "antiplatelet",
  "anticoag",
  "iron_cat",
  "n_hospital",
  "edu"
)

# all variables of the full baseline table (eTables)
listvar <- c(
  "age",
  "age_cat",
  "female",
  "male",
  "Davies_score",
  "Davies_score_cat",
  "region",
  "clinic_level",
  "calendar_year_cat",
  "egfr2021",
  "egfr_cat",
  "sbp",
  "sbp_cat",
  "dbp",
  "dbp_cat",
  "calcium_total",
  "phosphate",
  "albumin",
  "hb",
  "crp",
  "missing_crp",
  "prd_cat",
  "cancer",
  "ihd",
  "pvd",
  "hf",
  "dm",
  "scvd",
  "copd",
  "cirr",
  "psycho",
  "acs",
  "hyperten",
  "vhd",
  "cevd",
  "af",
  "arrh",
  "lung",
  "thrombo",
  "liver",
  "fracture",
  "aki",
  "bblock",
  "calblock",
  "diuretic",
  "rasi",
  "lipid",
  "phosbinder",
  "esa",
  "vitamind",
  "digoxin",
  "vasodilator",
  "antiplatelet",
  "anticoag",
  "iron_cat",
  "n_hospital",
  "n_cvd_hospital",
  "edu"
)

# define which variables are continuous and which are categorical
contvar <- c(
  "age",
  "egfr2021",
  "Davies_score",
  "sbp",
  "dbp",
  "calcium_total",
  "phosphate",
  "albumin",
  "hb",
  "crp",
  "n_hospital",
  "n_cvd_hospital"
)
catvar <- listvar[!listvar %in% contvar]

# define labels
treatment_label <- "Dialysis"
control_label <- "Conservative management"
non_normal_vars <- c("age",
                     "Davies_score",
                     "egfr2021",
                     "crp",
                     "n_hospital",
                     "n_cvd_hospital")

#==============================================================================#
# 1. Propensity score model ----------------------------------------------------
#==============================================================================#
# logistic model for the decision for dialysis (trt = 1) versus conservative
# management; age and eGFR enter as quadratic polynomials and as categories,
# plus three interactions CRP enters as log(CRP + 1), with its missing values
# imputed (crp_imp, see the imputation below)
model_PS <- trt ~ rms::pol(age, 2) + age_cat +
  female +
  rms::pol(egfr2021, 2) + egfr_cat +
  Davies_score_cat +
  calendar_year_cat +
  sbp + sbp_cat +
  dbp + dbp_cat +
  calcium_total +
  phosphate +
  albumin +
  hb +
  log(crp_imp + 1) +
  prd_cat +
  cancer +
  ihd +
  pvd +
  hf +
  dm +
  scvd +
  copd +
  cirr +
  psycho +
  acs +
  hyperten +
  vhd +
  cevd +
  af +
  arrh +
  lung +
  thrombo +
  liver +
  fracture +
  aki +
  bblock +
  calblock +
  diuretic +
  rasi +
  lipid +
  phosbinder +
  esa +
  vitamind +
  digoxin +
  vasodilator +
  antiplatelet +
  anticoag +
  n_hospital +
  n_cvd_hospital +
  edu +
  iron_cat +
  clinic_level +
  region +
  vasodilator:rms::pol(age, 2) +
  region:rms::pol(age, 2) +
  region:age_cat + 
  aki:rms::pol(egfr2021, 2)

#==============================================================================#
# 2. Single imputation of missing CRP ------------------------------------------
#==============================================================================#
# missing CRP imputed once in all eligible patients (mice, pmm on log(CRP + 1))
# with the other 50 confounders, decision group (dialysis/CM/none) and outcome
# (event, Nelson-Aalen hazard). Models use crp_imp, tables crp; every bootstrap
# repeats it (impute_crp_bootstrap())
elig_cohort[, crp_imp := impute_crp(
  data = elig_cohort,
  model_PS = model_PS,
  event_var = outcome_var,
  time2event_var = time2outcome_var,
  trt_var = trt_var,
  seed = 1
)]

# the patients with a decision (baseline) are also in elig_cohort, on the same
# day: same value
elig_row_of_baseline <- match(baseline$LOPNR, elig_cohort$LOPNR)
baseline[, crp_imp := elig_cohort$crp_imp[elig_row_of_baseline]]

# log-transformed imputed CRP (predictor in the external risk model of 08);
# replaces the log_crp of 02, which is NA when CRP is missing
elig_cohort[, log_crp := log(crp_imp + 1)]
baseline[, log_crp := log(crp_imp + 1)]

#==============================================================================#
# 3. IPTW weights and PS model diagnostics -------------------------------------
#==============================================================================#
out_weights <- create_weights(
  data = baseline,
  id_name = id_name,
  trt_var = trt_var,
  model_PS = model_PS,
  w_meth = "IPTW",
  verbose = FALSE
)

# add weights to data
baseline <- out_weights$data

# check if SMDs after weighting below 0.1
table_one <- create_baseline_table(
  data = baseline,
  id_name = id_name,
  weights = baseline$w,
  vars = listvar,
  categoricalVars = catvar,
  continuousVars = contvar,
  IQRVars = non_normal_vars,
  treatmentColumn = trt_var,
  treatmentLabel = treatment_label,
  controlLabel = control_label,
  tableCaption = ""
)
cat("Number of SMDs > 0.1: \n")
print(table_one$smd_table[which(table_one$smd_table > 0.1)])

## Coefficients of the PS model ------------------------------------------------
# save coefficients of PS model
coef_PS_overall <- out_weights$coef_ps
ps_coef_table <- create_ps_coef_table(out_weights = out_weights)
openxlsx::write.xlsx(
  ps_coef_table,
  rowNames = TRUE,
  file = paste0(results_path, "Other/Table_Propensity_Score_Model.xlsx")
)

## Model checks ----------------------------------------------------------------
# variance inflation factor
car::vif(glm(model_PS, family = "binomial", data = baseline), type = "terms")

# C-statistic of propensity score model is 0.86
pROC::auc(pROC::roc(
  baseline$trt,
  predict(glm(
    model_PS, family = "binomial", data = baseline
  )),
  levels = c(0, 1),
  direction = "<"
))

#==============================================================================#
# 4. Weights for all weighting methods -----------------------------------------
#==============================================================================#
# IPTW (ATE), overlap, IPSW and IPSW x IPTW (generalizability), SMR (ATT and
# ATU); the selection model has the same terms as the PS model, without the
# interactions
w_meths <- c("unweighted",
             "IPTW",
             "overlap",
             "IPSW",
             "IPSW_IPTW",
             "SMR_ATT",
             "SMR_ATU")
model_S <- update(model_PS, S ~ . -
                    vasodilator:rms::pol(age, 2) -
                    region:rms::pol(age, 2) -
                    region:age_cat -
                    aki:rms::pol(egfr2021, 2))
for (w_meth in w_meths[-1]) {
  out_weights <- create_weights(
    data = baseline,
    id_name = id_name,
    trt_var = trt_var,
    elig_cohort = elig_cohort,
    model_PS = model_PS,
    model_S = model_S,
    w_meth = w_meth,
    catvar = catvar,
    contvar = contvar,
    verbose = FALSE
  )
  baseline[[paste0("sw_", w_meth)]] <- as.numeric(out_weights$data$w)
}

## Summary of the weights (eTable 5) -------------------------------------------
# Summarize statistics on weights across methods
weight_summary <- create_weight_summary_table(data = baseline, w_meths = w_meths[-1])

# Write to Excel (one worksheet)
openxlsx::write.xlsx(
  x = weight_summary,
  file = file.path(results_path, "Supplemental/eTable_5_weight_summary.xlsx"),
  rowNames = FALSE,
  overwrite = TRUE
)

# sw_IPSW = 1 for patients without a decision
# gives NA for S = 0 rows
baseline_row_of_elig <- match(elig_cohort$LOPNR, baseline$LOPNR)
elig_cohort[, sw_IPSW := data.table::fifelse(is.na(baseline_row_of_elig), 1, 
                                             baseline$sw_IPSW[baseline_row_of_elig])]

#==============================================================================#
# 5. Save ----------------------------------------------------------------------
#==============================================================================#
# save cohort
save(
  listvar,
  listvar_main,
  catvar,
  contvar,
  non_normal_vars,
  treatment_label,
  control_label,
  baseline,
  model_PS,
  model_S,
  elig_cohort,
  w_meths,
  trt_var,
  file = file.path(
    data_path,
    paste0("cohort_with_weights_", horizon_yrs, "y.Rdata")
  )
)
