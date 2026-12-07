################################################################################
#                                                                              #
#   Decision for dialysis versus conservative management                       #
#   PART 4 - Descriptive statistics                                            #
#                                                                              #
################################################################################
#
#  Purpose  Describes the cohort: time until dialysis, baseline tables (before
#           and after weighting), covariate balance (love plots) and counts
#           for the text (treatment switches, dialysis starts, transplants).
#  Input    cohort_with_weights_<h>y.Rdata (03), merged_ckd.Rdata (00)
#  Output   Table 1, eTables 2, 10 and 13, eFigures 5, 6 and 11,
#           descriptive numbers for Main/Statistics_text.xlsx (written in 12)
#
#  Sections
#    0. Set-up
#    1. Time until dialysis (eFigure 6)
#    2. Baseline tables: set-up
#    3. Balance: decision registered versus all eligible (eFigure 11)
#    4. Baseline tables (Table 1, eTables 2, 10 and 13)
#    5. Balance before and after IPTW (eFigure 5)
#    6. Kidney transplantation during follow-up
#    7. Treatment switches and numbers for the text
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

# load functions
source("Code/utils/data_preparation.R")
source("Code/utils/formatting.R")
source("Code/utils/weighting.R")
source("Code/utils/saved_results.R")
source("Code/utils/plots.R")
source("Code/utils/tables.R")

# load data
load(file.path(
  data_path,
  paste0("cohort_with_weights_", horizon_yrs, "y.Rdata")
))
load(file.path(data_path, "merged_ckd.Rdata"))

# SMDs and love plots without male (it repeats female)
smd_vars <- setdiff(listvar, "male")

#==============================================================================#
# 1. Time until dialysis (eFigure 6) -------------------------------------------
#==============================================================================#
# first dialysis start (any modality except transplantation) of every patient in
# the cohort
dialysis_start_dt <- merged_ckd[!is.na(krt_startdate) &
                                  !is.na(krt_modality) &
                                  krt_modality != "TX", c(id_name, 
                                                          "krt_startdate",
                                                          "krt_modality"),
                                with = FALSE][, unique(.SD)]

# merge with cohort
time_to_dialysis_dt <- merge(baseline,
                             dialysis_start_dt, 
                             by = id_name, 
                             all.x = TRUE)

# compute time to dialysis
time_to_dialysis_dt[, `:=`(
  time_until_dialysis = lubridate::time_length(lubridate::interval(visit_date, 
                                                                   krt_startdate),
                                               "years"),
  time_until_dialysis_days = lubridate::time_length(lubridate::interval(visit_date, 
                                                                        krt_startdate),
                                                    "days"),
  time_until_HD = fifelse(
    krt_modality == "HD",
    lubridate::time_length(lubridate::interval(visit_date, 
                                               krt_startdate), "years"),
    NA
  ),
  time_until_PD = fifelse(
    krt_modality == "PD",
    lubridate::time_length(lubridate::interval(visit_date, 
                                               krt_startdate), "years"),
    NA
  )
)]

# one row per patient with the first dialysis start and its modality
first_dialysis_dt <- time_to_dialysis_dt[, {
  first_row <- if (all(is.na(time_until_dialysis_days)))
    NA_integer_
  else
    which.min(time_until_dialysis_days)
  .(
    trt                 = trt[1],
    first_dia_days      = time_until_dialysis_days[first_row],
    first_dia_years     = time_until_dialysis[first_row],
    first_modality      = krt_modality[first_row],
    # mutually exclusive status at the time horizon
    status_horizon      = fcase(
      (
        time_until_dialysis_days[first_row] <= horizon_days &
          time_until_dialysis_days[first_row] <= get(time2outcome_var)[1]
      ) %in%
        TRUE,
      "started dialysis",
      get(outcome_var)[1] %in% 1,
      "died before dialysis",
      default = "no dialysis, alive/censored"
    )
  )
}, by = id_name]

# death over the full follow-up (eFigure 6 footnote)
first_dialysis_dt[baseline, died_ever := !is.na(DODSDAT), on = id_name]

# first start per patient, overall and per modality
dialysis_arm_dt <- time_to_dialysis_dt[trt == 1]
time_to_dialysis_long <- rbind(first_dialysis_dt[trt == 1 &
                                                   !is.na(first_dia_years),
                                                 .(LOPNR, 
                                                   type = "All Dialysis", 
                                                   time_years = first_dia_years)],
                               dialysis_arm_dt[!is.na(time_until_HD),
                                               .(type = "Hemodialysis",
                                                 time_years = min(time_until_HD)), 
                                               by = LOPNR], 
                               dialysis_arm_dt[!is.na(time_until_PD), 
                                               .(type = "Peritoneal Dialysis",
                                                 time_years = min(time_until_PD)), 
                                               by = LOPNR])[is.finite(time_years)]

## Histogram -------------------------------------------------------------------
# panel A: full follow-up; panel B: zoomed in on the time horizon
# suppress warnings produced by zoomed histogram
suppressWarnings(
  ggplot2::ggsave(
    plot = create_time_to_dialysis_histogram(time_to_dialysis_long = time_to_dialysis_long,
                                             horizon_yrs = horizon_yrs),
    filename = paste0(results_path, "Supplemental/eFigure_6_time_to_dialysis.png"),
    width = 10,
    height = 8,
    dpi = 300
  )
)

#==============================================================================#
# 2. Baseline tables: set-up ---------------------------------------------------
#==============================================================================#
registered_label <- "Decision registered"
not_registered_label <- "Decision not registered"

# row labels per table section (JAMA style, as Table 1); section sizes are
# derived from these lists. An unnamed section gets no header row. The rows
# follow listvar (full tables) and listvar_main (Table 1); a categorical
# variable with more than two levels is a row followed by one row per level
row_label_sections <- list(
  c(
    "Participants, No.",
    "Age, median (IQR), y",
    "Age category, y",
    "65-69",
    "70-74",
    "75-79",
    "≥80"
  ),
  "Sex" = c(
    "Female",
    "Male"
  ),
  c(
    "Davies comorbidity score, median (IQR)",
    "Davies comorbidity score category",
    "<2",
    "2-3",
    "≥4",
    "Region",
    "Örebro/Uppsala",
    "Other regions",
    "Södra",
    "Stockholm",
    "Västra",
    "Clinic level",
    "Local",
    "Regional",
    "Academic",
    "Calendar year",
    "2007-2012",
    "2013-2017",
    "2018-2024"
  ),
  "eGFR measures" = c(
    "eGFR, mL/min/1.73 m², median (IQR)",
    "eGFR category",
    "<10",
    "10-14",
    "15-20"
  ),
  "Clinical and laboratory measures" = c(
    "Systolic blood pressure, mean (SD), mm Hg",
    "Systolic blood pressure category, mm Hg",
    "<120",
    "120-139",
    "140-159",
    "≥160",
    "Diastolic blood pressure, mean (SD), mm Hg",
    "Diastolic blood pressure category, mm Hg",
    "<80",
    "80-89",
    "90-99",
    "≥100",
    "Total calcium, mean (SD), mg/dL",
    "Phosphorus, mean (SD), mg/dL",
    "Albumin, mean (SD), g/dL",
    "Hemoglobin, mean (SD), g/dL",
    "C-reactive protein, median (IQR), mg/L",
    "C-reactive protein not measured in the past year",
    "Primary kidney disease",
    "Diabetic nephropathy",
    "Hypertensive nephropathy",
    "Other"
  ),
  "Comorbidities" = c(
    "Malignant neoplasm",
    "Ischemic heart disease",
    "Peripheral vascular disease",
    "Heart failure",
    "Diabetes",
    "Systemic collagen vascular disease",
    "Chronic obstructive pulmonary disease",
    "Cirrhosis",
    "Psychiatric illness",
    "Acute coronary syndrome",
    "Hypertension",
    "Valvular heart disease",
    "Other cerebrovascular disease",
    "Atrial fibrillation",
    "Other arrhythmias",
    "Other lung disease",
    "Venous thromboembolism",
    "Liver disease",
    "Fracture",
    "Acute kidney injury"
  ),
  "Medications" = c(
    "β-Blocker",
    "Calcium channel blockers",
    "Diuretics",
    "Renin-angiotensin system inhibitors",
    "Lipid-lowering agents",
    "Phosphate binder",
    "Erythropoietin-stimulating agents",
    "Vitamin D",
    "Digoxin",
    "Vasodilator",
    "Antiplatelet agents",
    "Anticoagulants",
    "Iron supplementation",
    "None",
    "Intravenous",
    "Oral"
  ),
  c(
    "Hospitalizations in previous year, median (IQR)",
    "Cardiovascular hospitalizations in previous year, median (IQR)",
    "Education on treatment decision"
  )
)

# Table 1 (listvar_main)
row_label_sections_main <- list(
  c(
    "Participants, No.",
    "Age, median (IQR), y"
  ),
  "Sex" = c(
    "Female",
    "Male"
  ),
  c(
    "Davies comorbidity score, median (IQR)"
  ),
  "eGFR measures" = c(
    "eGFR, mL/min/1.73 m², median (IQR)",
    "eGFR category",
    "<10",
    "10-14",
    "15-20"
  ),
  "Clinical and laboratory measures, mean (SD)" = c(
    "Systolic blood pressure, mm Hg",
    "Diastolic blood pressure, mm Hg",
    "Total calcium, mg/dL",
    "Phosphorus, mg/dL",
    "Albumin, g/dL",
    "Hemoglobin, g/dL"
  ),
  "Comorbidities" = c(
    "Malignant neoplasm",
    "Ischemic heart disease",
    "Peripheral vascular disease",
    "Heart failure",
    "Diabetes",
    "Psychiatric illness",
    "Hypertension",
    "Acute kidney injury"
  ),
  "Medications" = c(
    "β-Blocker",
    "Calcium channel blockers",
    "Diuretics",
    "Renin-angiotensin system inhibitors",
    "Lipid-lowering agents",
    "Phosphate binder",
    "Erythropoietin-stimulating agents",
    "Antiplatelet agents",
    "Anticoagulants",
    "Iron supplementation",
    "None",
    "Intravenous",
    "Oral"
  ),
  c(
    "Hospitalizations in previous year, median (IQR)",
    "Education on treatment decision"
  )
)

# sw_IPSW = 1 for patients without a registered decision
baseline_row_of_elig <- match(elig_cohort$LOPNR, baseline$LOPNR)
elig_cohort[, sw_IPSW := data.table::fifelse(is.na(baseline_row_of_elig), 1,
                                             baseline$sw_IPSW[baseline_row_of_elig])]

#==============================================================================#
# 3. Balance: decision registered versus all eligible (eFigure 11) -------------
#==============================================================================#
# SMD of each covariate between the patients with a registered decision (S = 1)
# and all eligible patients, before and after IPSW (transportability weights)

# set colors
manual_colors <- RColorBrewer::brewer.pal(n = 4, name = "Set1")

# variable names in the love plots (same order as smd_vars)
love_plot_labels <- c(
  "Age",
  "Age category",
  "Female",
  "Davies score",
  "Davies score category",
  "Region",
  "Clinic level",
  "Calendar year category",
  "eGFR",
  "eGFR category",
  "SBP",
  "SBP category",
  "DBP",
  "DBP category",
  "Total calcium",
  "Phosphorus",
  "Albumin",
  "Haemoglobin",
  "C-reactive protein",
  "C-reactive protein not measured",
  "Primary kidney disease",
  "Malignancy",
  "Ischemic heart disease",
  "Peripheral vascular disease",
  "Heart failure",
  "Diabetes mellitus",
  "Systemic collagen vascular disease",
  "COPD",
  "Cirrhosis",
  "Psychiatric illness",
  "Acute coronary syndrome",
  "Hypertension",
  "Valvular heart disease",
  "Other cerebrovascular disease",
  "Atrial fibrillation",
  "Other arrhythmias",
  "Other lung disease",
  "Venous thromboembolism",
  "Liver disease",
  "Fracture",
  "Acute kidney injury",
  "Beta blockers",
  "Calcium channel blockers",
  "Diuretic",
  "Renin-angiotensin system inhibitors",
  "Lipid lowering agents",
  "Phosphate binder",
  "Erythropoietin stimulating agents",
  "Vitamin D",
  "Digoxin",
  "Vasodilator",
  "Antiplatelet agents",
  "Anticoagulants",
  "Iron",
  "Hospitalizations in previous year",
  "Cardiovascular hospitalizations in previous year",
  "Education"
)

## SMDs ------------------------------------------------------------------------
# the SMDs are computed from (weighted) means and SDs, which need numbers: the
# factors made in 02 (and missing_crp, made in 03) are turned into 0/1 here, in
# a numeric copy used only for the SMDs. This is not done in 02: the models and
# tables need the factors, and catvar, contvar and the weights come from 03.
# Columns: one per variable (love plot; a categorical variable with more than
# two levels as its level number) and one 0/1 column per level of these
# variables (eTable 13)
level_cols <- setdiff(names(factors_to_numeric(dt = elig_cohort,
                                               catvar = catvar,
                                               contvar = contvar)),
                      listvar)
# per table row of eTable 13 (without the number of participants): the column
# of the variable, or NA (no SMD) followed by its level columns
row_cols <- unlist(lapply(listvar, function(v) {
  if (nlevels(elig_cohort[[v]]) > 2) {
    return(c(NA, paste0(v, "_", levels(elig_cohort[[v]]))))
  }
  return(v)
}))
smd_cols <- c(listvar, level_cols)

# eligible patients: means and SDs of the target population
elig_cohort_num <- cbind(
  factors_to_numeric(dt = elig_cohort, catvar = catvar, contvar = contvar,
                     expand = FALSE),
  factors_to_numeric(dt = elig_cohort, catvar = catvar, 
                     contvar = contvar)[, ..level_cols]
)
# na.rm: CRP can be missing (not required for eligibility); its SMD uses the
# patients with a CRP
means_all <- colMeans(elig_cohort_num[, ..smd_cols], na.rm = TRUE)
sd_all <- apply(elig_cohort_num[, ..smd_cols], 2, sd, na.rm = TRUE)

# patients with a decision: means before and after weighting (IPSW), overall and
# per group
baseline_num <- cbind(
  factors_to_numeric(dt = baseline, catvar = c(catvar, trt_var), 
                     contvar = contvar, expand = FALSE),
  factors_to_numeric(dt = baseline, catvar = catvar, 
                     contvar = contvar)[, ..level_cols]
)
means <- colMeans(baseline_num[, ..smd_cols], na.rm = TRUE)
means_treated <- colMeans(baseline_num[trt == 1, ..smd_cols], na.rm = TRUE)
means_untreated <- colMeans(baseline_num[trt == 0, ..smd_cols], na.rm = TRUE)
wmeans <- apply(baseline_num[, ..smd_cols],
                2,
                weighted.mean,
                w = as.numeric(baseline[, "sw_IPSW"][[1]]),
                na.rm = TRUE)
wmeans_treated <- apply(baseline_num[trt == 1, ..smd_cols],
                        2,
                        weighted.mean,
                        w = as.numeric(baseline[trt == 1, "sw_IPSW"][[1]]),
                        na.rm = TRUE)
wmeans_untreated <- apply(baseline_num[trt == 0, ..smd_cols],
                          2,
                          weighted.mean,
                          w = as.numeric(baseline[trt == 0, "sw_IPSW"][[1]]),
                          na.rm = TRUE)

# balance before weighting
SMD_elig <- abs(means - means_all) / sd_all
SMD_elig_treated <- abs(means_treated - means_all) / sd_all
SMD_elig_untreated <- abs(means_untreated - means_all) / sd_all

# balance after weighting
SMD_elig_wt <- abs(wmeans - means_all) / sd_all
SMD_elig_treated_wt <- abs(wmeans_treated - means_all) / sd_all
SMD_elig_untreated_wt <- abs(wmeans_untreated - means_all) / sd_all

# save table (love plot: one SMD per variable, without male)
SMD_eligs_dt <- data.frame(
  SMD_elig = SMD_elig[smd_vars],
  untreated_unweighted = SMD_elig_untreated[smd_vars],
  treated_unweighted = SMD_elig_treated[smd_vars],
  SMD_elig_IPSW = SMD_elig_wt[smd_vars],
  untreated_weighted = SMD_elig_untreated_wt[smd_vars],
  treated_weighted = SMD_elig_treated_wt[smd_vars]
)
rownames(SMD_eligs_dt) <- love_plot_labels

## Love plot -------------------------------------------------------------------
# without the CRP missingness indicator (kept in the tables)
SMD_eligs_dt <- SMD_eligs_dt[rownames(SMD_eligs_dt) != "C-reactive protein not measured", ]
# save plot
SMD_eligs_dt <- SMD_eligs_dt[order(SMD_eligs_dt$SMD_elig_IPSW,
                                   decreasing = TRUE), ]
ggplot2::ggsave(
  plot = love_plot(
    SMDs_dt = SMD_eligs_dt,
    SMD_names = c("SMD_elig", "SMD_elig_IPSW"),
    plotColors = manual_colors[1:2],
    xlab_title = paste0("SMD (Decision registered vs all eligible)"),
    xmax = 1
  ),
  filename = paste0(results_path, "Supplemental/eFigure_11_love_plot_IPSW.png"),
  width = 15,
  height = 15,
  dpi = 300
)

#==============================================================================#
# 4. Baseline tables (Table 1, eTables 2, 10 and 13) ---------------------------
#==============================================================================#
# per weighting method:
#   - unweighted and IPTW: main table (Table 1), HD versus PD (eTable 10), and
#     the full eligibility cohort (eTable 13, unweighted)
#   - IPSW: full eligibility cohort weighted to all eligible (eTable 13)
#   - all but IPSW and IPSW x IPTW: full table (eTable 2) and SMDs for the love
#     plot

# Create baseline table without weighting and with the four methods of weighting
baseline_tables <- create_baseline_tables(
  baseline = baseline,
  elig_cohort = elig_cohort,
  id_name = id_name,
  trt_var = trt_var,
  w_meths = w_meths,
  listvar = listvar,
  listvar_main = listvar_main,
  catvar = catvar,
  contvar = contvar,
  non_normal_vars = non_normal_vars,
  treatment_label = treatment_label,
  control_label = control_label,
  registered_label = registered_label,
  not_registered_label = not_registered_label,
  row_label_sections = row_label_sections,
  row_label_sections_main = row_label_sections_main,
  SMD_elig = SMD_elig[row_cols],
  SMD_elig_wt = SMD_elig_wt[row_cols]
)

## Write the tables ------------------------------------------------------------
# the header rows and row labels are part of the tables (layout of Table 1)
# Table 1: main variables, unweighted next to IPTW
openxlsx::write.xlsx(baseline_tables$table_1, rowNames = FALSE, colNames = FALSE,
                     file = paste0(results_path, "Main/Table_1_baseline_characteristics.xlsx"))
# eTable 2: all variables, unweighted next to IPTW
openxlsx::write.xlsx(baseline_tables$etable_2, rowNames = FALSE, colNames = FALSE,
                     file = paste0(results_path, "Supplemental/eTable_2_baseline_all_variables.xlsx"))
# eTable 10: HD versus PD, unweighted next to IPTW
openxlsx::write.xlsx(baseline_tables$etable_10, rowNames = FALSE, colNames = FALSE,
                     file = paste0(results_path, "Supplemental/eTable_10_baseline_HD_vs_PD.xlsx"))
# eTable 13: decision registered versus not registered, unweighted next to IPSW
openxlsx::write.xlsx(baseline_tables$etable_13, rowNames = FALSE, colNames = FALSE,
                     file = paste0(results_path, "Supplemental/eTable_13_baseline_IPSW.xlsx"))

#==============================================================================#
# 5. Balance before and after IPTW (eFigure 5) ---------------------------------
#==============================================================================#
SMDs_dt <- cbind(SMD_unweighted = baseline_tables$smds$unweighted,
                 SMD_IPTW = baseline_tables$smds$IPTW)
rownames(SMDs_dt) <- love_plot_labels
# without the CRP missingness indicator (kept in the tables)
SMDs_dt <- SMDs_dt[rownames(SMDs_dt) != "C-reactive protein not measured", ]
SMDs_dt <- SMDs_dt[order(SMDs_dt[, "SMD_IPTW"], decreasing = TRUE), ]
ggplot2::ggsave(
  plot = love_plot(
    SMDs_dt = SMDs_dt,
    SMD_names = c("SMD_unweighted", "SMD_IPTW"),
    plotColors = manual_colors,
    xlab_title = paste0("SMD (", treatment_label, " vs. ", control_label, ")"),
    xmax = 1
  ),
  filename = paste0(results_path, "Supplemental/eFigure_5_love_plot_IPTW.png"),
  width = 15,
  height = 15,
  dpi = 300
)

#==============================================================================#
# 6. Kidney transplantation during follow-up -----------------------------------
#==============================================================================#
# time from the decision to a kidney transplantation (counted in section 7)
transplant_dt <- merged_ckd[LOPNR %in% baseline$LOPNR &
                              krt_modality == "TX" &
                              !is.na(krt_startdate), .(LOPNR,
                                                       krt_startdate, 
                                                       krt_modality)][, unique(.SD)]
baseline_TX <- merge(baseline, transplant_dt, all.x = TRUE, by = id_name)
baseline_TX[, time_until_TX := krt_startdate - visit_date]

#==============================================================================#
# 7. Treatment switches and numbers for the text -------------------------------
#==============================================================================#

## Treatment switches ----------------------------------------------------------
# a switch: a second (or third) decision within 2 years of the first that
# changes between dialysis and conservative management

# two decisions
# 1. extract relevant variables
two_decisions_dt <- merged_ckd[LOPNR %in% baseline$LOPNR &
                                 !is.na(decision_date1) &
                                 !is.na(decision_date2) &
                                 !is.na(decision_modality1) &
                                 !is.na(decision_modality2), .(LOPNR,
                                                               decision_date1,
                                                               decision_date2,
                                                               decision_modality1,
                                                               decision_modality2)]
# 2. keep unique rows and ensure ordered by date within patient
two_decisions_dt <- two_decisions_dt[, unique(.SD)][order(LOPNR, decision_date1)]
# 3. keep only if second decision is within 2 years of first
two_decisions_dt <- two_decisions_dt[decision_date2 <= add_period(date = decision_date1, 
                                                                  years = 2)]
# 4. keep only if modality changes
two_decisions_dt <- two_decisions_dt[, `:=`(
  decision_modality1_new = fifelse(decision_modality1 == "Konservativ behandling", 0, 1),
  decision_modality2_new = fifelse(decision_modality2 == "Konservativ behandling", 0, 1)
)][decision_modality1_new != decision_modality2_new]
baseline[, switch_2_decisions := fifelse(baseline$LOPNR %in% two_decisions_dt$LOPNR, 1, 0)]

# three decisions
# 1. extract relevant variables
three_decisions_dt <- merged_ckd[LOPNR %in% baseline$LOPNR &
                                   !is.na(decision_date1) &
                                   !is.na(decision_date2) &
                                   !is.na(decision_date3) &
                                   !is.na(decision_modality1) &
                                   !is.na(decision_modality2) &
                                   !is.na(decision_modality3), .(
                                     LOPNR,
                                     decision_date1,
                                     decision_date2,
                                     decision_date3,
                                     decision_modality1,
                                     decision_modality2,
                                     decision_modality3
                                   )]
# 2. keep unique rows and ensure ordered by date within patient
three_decisions_dt <- three_decisions_dt[, unique(.SD)][order(LOPNR,
                                                              decision_date1)]
# 3. keep only if second and third decision are within 2 years of first
three_decisions_dt <- three_decisions_dt[decision_date2 <= add_period(date = decision_date1, 
                                                                      years = 2) &
                                           decision_date3 <= add_period(date = decision_date1, 
                                                                        years = 2)]
# 4. keep only if modality changes
three_decisions_dt <- three_decisions_dt[, `:=`(
  decision_modality1_new = fifelse(decision_modality1 == "Konservativ behandling", 0, 1),
  decision_modality2_new = fifelse(decision_modality2 == "Konservativ behandling", 0, 1),
  decision_modality3_new = fifelse(decision_modality3 == "Konservativ behandling", 0, 1)
)][decision_modality1_new != decision_modality2_new &
     decision_modality2_new != decision_modality3_new]
baseline[, switch_3_decisions := fifelse(baseline$LOPNR %in% three_decisions_dt$LOPNR, 1, 0)]

## Numbers for the text --------------------------------------------------------
# patient counts (one row per patient)
dialysis_arm_first <- first_dialysis_dt[trt == 1]
cm_arm_first <- first_dialysis_dt[trt == 0]

stats_descriptives <- data.frame(
  names = c(
    "# eligible individuals",
    "% eligible individuals without a recorded treatment decision",
    "Maximum time until dialysis",
    "# patients choosing dialysis",
    "# treatment switches for dialysis",
    "% treatment switches for dialysis",
    "# treatment switches for conservative management",
    "% treatment switches for conservative management",
    paste0(
      "# patients that chose dialysis starting dialysis within ",
      horizon_yrs,
      " years"
    ),
    paste0(
      "% patients that chose dialysis starting dialysis within ",
      horizon_yrs,
      " years"
    ),
    paste0(
      "# patients that chose dialysis starting dialysis within ",
      horizon_yrs,
      " years, first modality PD"
    ),
    paste0(
      "# patients that chose dialysis starting dialysis within ",
      horizon_yrs,
      " years, first modality HD"
    ),
    "% of those starting dialysis, first modality PD",
    "% of those starting dialysis, first modality HD",
    "# patients that chose dialysis starting dialysis within 3 months",
    "# patients that chose dialysis starting dialysis between 3-6 months",
    "# patients that chose dialysis starting dialysis between 6-12 months",
    paste0(
      "# patients that chose dialysis starting dialysis between 12-",
      horizon_yrs * 12,
      " months"
    ),
    paste0(
      "# patients that chose dialysis but died before starting dialysis ",
      "within ",
      horizon_yrs,
      " years"
    ),
    paste0(
      "% patients that chose dialysis but died before starting dialysis ",
      "within ",
      horizon_yrs,
      " years"
    ),
    paste0(
      "# patients that chose dialysis with no dialysis and alive/censored at ",
      horizon_yrs,
      " years"
    ),
    "# patients choosing conservative management",
    paste0(
      "# patients that chose CM starting dialysis within ",
      horizon_yrs,
      " years"
    ),
    paste0(
      "% patients that chose CM starting dialysis within ",
      horizon_yrs,
      " years"
    ),
    paste0(
      "# patients that chose CM starting dialysis within ",
      horizon_yrs,
      " years, first modality HD"
    ),
    paste0(
      "# patients that chose CM starting dialysis within ",
      horizon_yrs,
      " years, first modality PD"
    ),
    paste0(
      "# patients that chose CM who died before starting dialysis within ",
      horizon_yrs,
      " years"
    ),
    paste0(
      "% patients that chose CM who died before starting dialysis within ",
      horizon_yrs,
      " years"
    ),
    "# patients that chose CM starting dialysis ever (full follow-up)",
    paste(
      "eFigure 6: # patients that chose dialysis never starting dialysis",
      "(full follow-up)"
    ),
    paste(
      "eFigure 6: # patients that chose dialysis who died before starting",
      "dialysis (full follow-up)"
    ),
    paste0(
      "Number of transplantations in ",
      horizon_yrs,
      " years after dialysis decision:"
    ),
    paste0(
      "% transplantations in ",
      horizon_yrs,
      " years after dialysis decision:"
    ),
    paste0(
      "Number of transplantations in ",
      horizon_yrs,
      " years after CM decision:"
    )
  ),
  counts = c(
    elig_cohort[, uniqueN(LOPNR)],
    elig_cohort[, .(no_decision = all(is.na(trt))),
                by = LOPNR][, mean(no_decision) * 100],
    max(dialysis_arm_dt$time_until_dialysis, na.rm = TRUE),
    nrow(dialysis_arm_first),
    sum(baseline$switch_2_decisions == 1 & baseline$trt == 1),
    sum(baseline$switch_2_decisions == 1 &
          baseline$trt == 1) / sum(baseline$trt == 1) * 100,
    sum(baseline$switch_2_decisions == 1 & baseline$trt == 0),
    sum(baseline$switch_2_decisions == 1 &
          baseline$trt == 0) / sum(baseline$trt == 0) * 100,
    dialysis_arm_first[status_horizon == "started dialysis", .N],
    dialysis_arm_first[status_horizon == "started dialysis", .N] /
      nrow(dialysis_arm_first) * 100,
    dialysis_arm_first[status_horizon == "started dialysis" &
                         first_modality == "PD", .N],
    dialysis_arm_first[status_horizon == "started dialysis" &
                         first_modality == "HD", .N],
    dialysis_arm_first[status_horizon == "started dialysis", 
                       mean(first_modality == "PD") * 100],
    dialysis_arm_first[status_horizon == "started dialysis", 
                       mean(first_modality == "HD") * 100],
    dialysis_arm_first[status_horizon == "started dialysis" &
                         first_dia_years <= 3 / 12, .N],
    dialysis_arm_first[status_horizon == "started dialysis" &
                         first_dia_years > 3 / 12 &
                         first_dia_years <= 0.5, .N],
    dialysis_arm_first[status_horizon == "started dialysis" &
                         first_dia_years > 0.5 &
                         first_dia_years <= 1, .N],
    dialysis_arm_first[status_horizon == "started dialysis" &
                         first_dia_years > 1, .N],
    dialysis_arm_first[status_horizon == "died before dialysis", .N],
    dialysis_arm_first[status_horizon == "died before dialysis", .N] /
      nrow(dialysis_arm_first) * 100,
    dialysis_arm_first[status_horizon == "no dialysis, alive/censored", .N],
    nrow(cm_arm_first),
    cm_arm_first[status_horizon == "started dialysis", .N],
    cm_arm_first[status_horizon == "started dialysis", .N] /
      nrow(cm_arm_first) * 100,
    cm_arm_first[status_horizon == "started dialysis" &
                   first_modality == "HD", .N],
    cm_arm_first[status_horizon == "started dialysis" &
                   first_modality == "PD", .N],
    cm_arm_first[status_horizon == "died before dialysis", .N],
    cm_arm_first[status_horizon == "died before dialysis", .N] /
      nrow(cm_arm_first) * 100,
    cm_arm_first[!is.na(first_dia_days), .N],
    dialysis_arm_first[is.na(first_dia_days), .N],
    dialysis_arm_first[is.na(first_dia_days), sum(died_ever)],
    nrow(unique(baseline_TX[baseline_TX$trt == 1 &
                              as.numeric(baseline_TX$time_until_TX) > 0 &
                              as.numeric(baseline_TX$time_until_TX) <
                              horizon_days, id_name, with = FALSE])),
    nrow(unique(baseline_TX[baseline_TX$trt == 1 &
                              as.numeric(baseline_TX$time_until_TX) > 0 &
                              as.numeric(baseline_TX$time_until_TX) <
                              horizon_days, id_name, with = FALSE])) /
      sum(baseline$trt == 1) * 100,
    nrow(unique(baseline_TX[baseline_TX$trt == 0 &
                              as.numeric(baseline_TX$time_until_TX) > 0 &
                              as.numeric(baseline_TX$time_until_TX) <
                              horizon_days, id_name, with = FALSE]))
  )
)
# numbers for the text; Main/Statistics_text.xlsx is written at the end of 12,
# with those of 06, 07 and 12
save_main_part(
  name = "stats_descriptives",
  part = stat_rows(names = stats_descriptives$names, 
                   estimate = stats_descriptives$counts)
)
