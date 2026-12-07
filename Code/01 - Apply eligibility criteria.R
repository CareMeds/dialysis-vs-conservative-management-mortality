################################################################################
#                                                                              #
#   Decision for dialysis versus conservative management                       #
#   PART 1 - Apply eligibility criteria                                        #
#                                                                              #
################################################################################
#
#  Purpose  Finds the days on which each patient is eligible (criteria 1-6,
#           each can only shorten the windows of the one before), and builds
#           - the analysis cohort: decision on an eligible day (S = 1)
#           - the eligibility cohort: the analysis cohort plus one random
#             eligible day for patients without a decision (S = 0)
#  Input    merged_ckd.Rdata (from 00), inpatient and outpatient diagnoses
#  Output   cohort.Rdata (elig_cohort, cohort), eFigure 2 (flow chart)
#
#  Eligibility windows
#    Each row that meets a criterion opens a window [elig_from, elig_until_k];
#    criterion k can only shorten the window of criterion k - 1:
#      1. eGFR < 20                          -> elig_until_1
#      2. age >= 80, or 65-79 with Davies>=2 -> elig_until_2
#      3. all required labs in past year     -> elig_until_3
#      4. no prior KRT or transplantation    -> elig_until_4
#      5. no HIV or dementia                 -> elig_until_5
#      6. no palliative care / nursing home  -> elig_until_6
#
#  Rows
#    A window runs from a row until the day before the next row, so rows are
#    added on every day on which eligibility can change without a visit (section
#    1):
#      - the 65th and 80th birthday (age criterion)
#      - the first birthday after each creatinine measurement (eGFR drops with
#        age)
#      - ages 65-79: each Davies comorbidity diagnosis (score can rise, also
#        when a cancer starts counting) and the day after the 36 months of each
#        cancer diagnosis (cancer stops counting, score can drop)
#
#  Sections
#    0. Set-up
#    1. Add rows on the days eligibility can change
#    2. Criterion 1: eGFR < 20
#    3. Criterion 2: age and Davies comorbidity score
#    4. Criterion 3: lab measurements
#    5. Criterion 4: no prior dialysis or transplantation
#    6. Criterion 5: no HIV or dementia
#    7. Davies comorbidities of patients aged 80+
#    8. Criterion 6: no palliative care or nursing home
#    9. Expand to eligible days
#   10. Analysis cohort and eligibility cohort
#   11. Flow chart and save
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
library(data.table)

# cohort entry (day 0) is allowed from start_date to end_date (both set in Run
# all.R)

# load functions
source("Code/utils/data_preparation.R")
source("Code/utils/plots.R")

# load data
load(file.path(data_path, "merged_ckd.Rdata"))
snr_inpatient <- readRDS("Z:/SNR_Swedish_Renal_Registry/Data/raw data tables/snr_inpatient.rds")
snr_outpatient <- readRDS("Z:/SNR_Swedish_Renal_Registry/Data/raw data tables/snr_outpatient.rds")

# set data.table
setDT(snr_inpatient)
setDT(snr_outpatient)

# set dates (stored as text yyyymmdd in the raw tables); incomplete dates, e.g.
# only the year registered, become NA
snr_inpatient[, c("INDATUMA", "UTDATUMA") := lapply(.SD,
                                                    as.IDate, 
                                                    format = "%Y%m%d"),
              .SDcols = c("INDATUMA", "UTDATUMA")]
snr_outpatient[, INDATUMA := as.IDate(INDATUMA, format = "%Y%m%d")]

#==============================================================================#
# 1. Add rows on the days eligibility can change -------------------------------
#==============================================================================#
# eligibility can change on days without a visit (turning 65/80, a birthday that
# lowers the eGFR, a change in the Davies score), so rows are added on those
# days and get the patient information (only rows before death and on or before
# the study end)

## 1.1 65th and 80th birthday --------------------------------------------------
# a 29 February birthday falls on 1 March in a non-leap year, the day
# calculate_age() gives the new age
patients <- unique(merged_ckd[, .(LOPNR, birthdate)])
bday_dates <- rbind(patients[, .(LOPNR,
                                 visit_date = add_period(
                                   date = birthdate,
                                   years = 65,
                                   roll_to_first = TRUE
                                 ))], patients[, .(LOPNR,
                                                   visit_date = add_period(
                                                     date = birthdate,
                                                     years = 80,
                                                     roll_to_first = TRUE
                                                   ))])
merged_ckd_bday <- add_date_rows(
  dt = merged_ckd,
  new_dates = bday_dates,
  id_name = id_name,
  date_name = "visit_date",
  birthdate_name = "birthdate",
  death_name = "DODSDAT",
  study_end = end_date
)

## 1.2 First birthday after each creatinine measurement ------------------------
# date of the creatinine measurement to end eligibility one year after the
# measurement
merged_ckd_bday[, screa_date := fifelse(!is.na(screa), 
                                        visit_date,
                                        as.IDate(NA))]

# eGFR depends on age: also add a row on the first birthday after each
# creatinine measurement (birthdate + (age on the measurement day + 1) years),
# if the measurement still counts on it (within one year), so the eGFR below
# changes on that birthday
egfr_bday_dates <- merged_ckd_bday[!is.na(screa_date),
                                   .(LOPNR,
                                     screa_date,
                                     visit_date = add_period(
                                       date = birthdate,
                                       years = age + 1L,
                                       roll_to_first = TRUE
                                       ))][visit_date <= add_period(date = screa_date,
                                                                    years = 1),
                                           .(LOPNR, visit_date)]
merged_ckd_egfr_bday <- add_date_rows(
  dt = merged_ckd_bday,
  new_dates = egfr_bday_dates,
  id_name = id_name,
  date_name = "visit_date",
  birthdate_name = "birthdate",
  death_name = "DODSDAT",
  study_end = end_date
)

## 1.3 Days on which the Davies score can change (ages 65-79) ------------------
# the Davies score only matters at ages 65-79 (criterion 2). Comorbidities count
# from [-inf, 0] and cancer from [-36, 0] months, so the score can
#   - rise on the day of a Davies comorbidity diagnosis (a cancer starts
#     counting), and
#   - drop on the day after the 36 months of a cancer diagnosis (it stops
#     counting)
Davies_comorbidities <- c("cancer",
                          "ihd",
                          "pvd",
                          "hf",
                          "dm",
                          "scvd",
                          "copd",
                          "cirr",
                          "psycho")

# inpatient and outpatient diagnoses of the patients with rows at ages 65-79,
# before end_date (also before start_date: they can open a window that runs into
# start_date)
IDs_65_80 <- merged_ckd_egfr_bday[age >= 65 &
                                    age < 80, unique(LOPNR)]
diagnoses_65_80 <- get_diagnoses(
  inpatient_dt = snr_inpatient,
  outpatient_dt = snr_outpatient,
  ids = IDs_65_80,
  max_date_dict = data.table(LOPNR = IDs_65_80, max_date = end_date)
)

# dates of the diagnoses: a list with one dictionary (LOPNR, visit_date) per
# Davies comorbidity, e.g. Davies_diagnosis_dates[["hf"]] holds every heart
# failure diagnosis
Davies_diagnosis_dates <- lapply(setNames(Davies_comorbidities, 
                                          Davies_comorbidities), 
                                 function(comorbidity)
  return(
    diagnosis_dates(diagnoses = diagnoses_65_80, comorbidity = comorbidity)
  ))

# periods in which a cancer counts: from the diagnosis day (cancer_start) until
# 36 months later (cancer_end)
cancer_dt <- cancer_periods(diagnoses = diagnoses_65_80, months = 36)

# days on which the score can change: every Davies diagnosis, and the day after
# each cancer period (a newer cancer can still count on that day; the score is
# computed in 3.2)
Davies_change_days <- unique(rbind(rbindlist(Davies_diagnosis_dates),
                                   cancer_dt[, .(LOPNR, 
                                                 visit_date = cancer_end + 1L)]))

# add a row on these days at ages 65-79 (where the score matters)
merged_ckd_Davies <- add_date_rows(
  dt = merged_ckd_egfr_bday,
  new_dates = Davies_change_days,
  id_name = id_name,
  date_name = "visit_date",
  birthdate_name = "birthdate",
  death_name = "DODSDAT",
  study_end = end_date,
  min_age = 65,
  max_age = 80
)

## 1.4 Patient information on the new rows -------------------------------------
# fill the patient information on the new rows (merged_ckd_full: all rows): a
# row keeps its own value; a row without one gets the value of the patient's
# latest earlier row
merged_ckd_full <- merged_ckd_Davies
for (var in c("female", "male", "decision_date1", "decision_modality1")) {
  latest <- latest_value(
    dt = merged_ckd_full,
    dictionary = merged_ckd_full,
    id_name = id_name,
    date_name = "visit_date",
    var_name = var,
    lookback_months = Inf
  )
  no_value <- is.na(merged_ckd_full[[var]])
  merged_ckd_full[no_value, (var) := latest[no_value]]
}

# 65th and 80th birthday on every row (as in 1.1)
merged_ckd_full[, bday65 := add_period(date = birthdate,
                                       years = 65,
                                       roll_to_first = TRUE)]
merged_ckd_full[, bday80 := add_period(date = birthdate,
                                       years = 80,
                                       roll_to_first = TRUE)]

#==============================================================================#
# 2. Eligibility criterion 1: eGFR < 20 ----------------------------------------
#==============================================================================#
# a window opens at each row with eGFR < 20 and runs until the next row, death,
# study end or one year after the creatinine measurement. eGFR uses the latest
# creatinine of the past year with the age and sex on the row, so it changes
# once a birthday has passed
screa_dictionary <- merged_ckd_bday[!is.na(screa_date) &
                                      screa_date == visit_date,
                                    c(id_name,
                                      "visit_date",
                                      "screa", 
                                      "screa_date"), 
                                    with = FALSE]
merged_ckd_full <- fill_egfr(dt = merged_ckd_full,
                             screa_dictionary = screa_dictionary)

# remove rows with missing eGFR, retain relevant columns
egfr_dt <- merged_ckd_full[!is.na(egfr2021), c(id_name,
                                               "visit_date",
                                               "birthdate",
                                               "DODSDAT",
                                               "egfr2021",
                                               "screa_date"), with = FALSE]

# an eGFR counts for one year after the creatinine measurement it is based on
# [-12, 0]; remove rows at which that year is over (eGFR carried forward too
# far)
egfr_dt[, egfr_valid_until := add_period(date = screa_date, years = 1)]
egfr_dt <- egfr_dt[visit_date <= egfr_valid_until]

# next row per patient
egfr_dt[, next_visit := shift(visit_date, type = "lead"), by = LOPNR]

# filter rows with low eGFR (< 20)
low_egfr <- egfr_dt[egfr2021 < 20, c(id_name,
                                     "visit_date",
                                     "next_visit",
                                     "birthdate",
                                     "DODSDAT",
                                     "egfr_valid_until"), with = FALSE]

# determine end date of eligibility for each low eGFR episode,
# at most one year after the creatinine measurement
low_egfr[, elig_from_1 := visit_date]
low_egfr[, elig_until_1 := eligibility_end(
  visit_date = visit_date,
  next_visit = next_visit,
  date_of_death = DODSDAT,
  study_end = end_date,
  valid_until = egfr_valid_until
)]

#==============================================================================#
# 3. Eligibility criterion 2: age >= 65 and Davies >= 2, OR age >= 80 ----------
#==============================================================================#
# aged 80+: eGFR windows unchanged; aged 65-79: only the parts with Davies score
# >= 2. add the information of each low-eGFR row from merged_ckd_full
age_dt <- merged_ckd_full[low_egfr[, -c("DODSDAT")], 
                          on = c(id_name, "visit_date")]

## 3.1 Patients aged >= 80 -----------------------------------------------------
# age alone is enough: the window of criterion 1 stays unchanged
age_above_80 <- age_dt[age >= 80]
age_above_80[, elig_until_2 := elig_until_1]
elig_above_80 <- age_above_80[, c(
  id_name,
  "visit_date",
  "birthdate",
  "DODSDAT",
  "female",
  "male",
  "elig_until_2",
  "egfr2021",
  "age",
  "decision_date1",
  "decision_modality1"
), with = FALSE]

## 3.2 Patients aged 65-79: Davies comorbidity score ---------------------------
# Davies score on every row, also on the rows added on the days it can change
# (1.3): comorbidities count from [-inf, 0], cancer from [-36, 0] months
# rows of patients alive at 65 and aged < 80
age_65_80 <- age_dt[(is.na(DODSDAT) | DODSDAT > bday65) & age < 80]
setkey(age_65_80, LOPNR, visit_date)

# comorbidities count from [-inf, 0]: 1 if diagnosed on or before the row's date
for (comorbidity in setdiff(Davies_comorbidities, "cancer")) {
  age_65_80[, (comorbidity) := any_event(
    dt = age_65_80,
    dictionary = Davies_diagnosis_dates[[comorbidity]],
    id_name = id_name,
    date_name = "visit_date",
    lookback_months = Inf
  )]
}

# cancer counts from [-36, 0] months: 1 if the row's date falls in a cancer
# period (from a cancer diagnosis until 36 months later)
age_65_80[, cancer := in_any_period(
  dt = age_65_80,
  periods = cancer_dt,
  id_name = id_name,
  date_name = "visit_date",
  start_name = "cancer_start",
  end_name = "cancer_end"
)]

# Calculate Davies score
age_65_80[, Davies_score := rowSums(.SD, na.rm = TRUE), 
          .SDcols = Davies_comorbidities]

## 3.3 Windows with Davies score >= 2 ------------------------------------------
# next row, taken before the rows with Davies score < 2 are removed: a window
# ends the day before the next row, also when the score drops below 2 there
# (cancer stops counting)
age_65_80[, next_visit := shift(visit_date, type = "lead"), by = id_name]

# Include those rows at which patients are 65 <= age < 80 and Davies score >= 2
elig_65_80_Davies <- age_65_80[age >= 65 & Davies_score >= 2]
setkey(elig_65_80_Davies, LOPNR, visit_date)

# criterion 2 may only shorten the eGFR window (valid_until: next_visit skips
# rows with eGFR >= 20)
elig_65_80_Davies[, elig_until_2 := eligibility_end(
  visit_date = visit_date,
  next_visit = next_visit,
  date_of_death = DODSDAT,
  study_end = end_date,
  valid_until = elig_until_1
)]

## 3.4 Windows end before the first row at age 80+ -----------------------------
# ensure that elig_until_2 does not run after first age>80 visit
first_80_visits <- elig_above_80[, .(first_80_visit = min(visit_date)),
                                 by = id_name]
elig_65_80_Davies <- first_80_visits[elig_65_80_Davies, on = id_name]
elig_65_80_Davies[, elig_until_2 := pmin(elig_until_2, 
                                         first_80_visit - 1, 
                                         na.rm = TRUE)]

## 3.5 Combine both age groups -------------------------------------------------
# combine data where age >= 65 and Davies >=2 OR age >= 80
age_crit_dt <- rbindlist(list(elig_65_80_Davies[, c(
  id_name,
  "visit_date",
  "birthdate",
  "DODSDAT",
  "female",
  "male",
  "elig_until_2",
  "egfr2021",
  "age",
  "decision_date1",
  "decision_modality1",
  "Davies_score",
  Davies_comorbidities
  # elig_above_80 does not have comorbidities yet
), with = FALSE], elig_above_80), fill = TRUE)
setkey(age_crit_dt, LOPNR, visit_date)

#==============================================================================#
# 4. Eligibility criterion 3: all required lab measurements in past year ----
#==============================================================================#
# every required lab measured in the past year (CRP is not required); the window
# ends when the oldest of them turns one year old
lab_vars <- c("albumin", "calcium_total", "dbp", "hb", "phosphate", "sbp")

lab_dictionary <- unique(merged_ckd[, .SD, .SDcols = c(id_name,
                                                       "visit_date", 
                                                       lab_vars)])

# date of each lab measurement, retrieved together with the value below
for (lab_var in lab_vars) {
  lab_dictionary[, (paste0(lab_var, "_date")) := fifelse(!is.na(get(lab_var)),
                                                         visit_date,
                                                         as.IDate(NA))]
}

# retrieve each lab and its date in one lookup: the latest measurement of the
# past year [-12, 0], the row's own day included; NA if not measured in the past
# year. The value and its date come from the same measurement
lab_dt <- copy(age_crit_dt)
for (lab_var in lab_vars) {
  lab_dt[, c(lab_var, paste0(lab_var, "_date")) := latest_value(
    dt = lab_dt,
    dictionary = lab_dictionary,
    id_name = id_name,
    date_name = "visit_date",
    var_name = c(lab_var, paste0(lab_var, "_date")),
    # the lab and its date
    lookback_months = 12
  )]
}

# filter rows where none of the required labs are NA
lab_complete_dt <- lab_dt[complete.cases(lab_dt[, lab_vars, with = FALSE])]

# labs count for one year after they were measured [-12, 0]:
# eligibility ends one year after the oldest of the required labs
lab_complete_dt[, lab_valid_until := add_period(date = do.call(pmin, .SD), 
                                                years = 1), 
                .SDcols = paste0(lab_vars, "_date")]
lab_complete_dt[, elig_until_3 := pmin(elig_until_2, lab_valid_until)]
lab_complete_dt <- lab_complete_dt[elig_until_3 >= visit_date]

#==============================================================================#
# 5. Eligibility criterion 4: no prior kidney transplantation or dialysis ----
#==============================================================================#
# KRT start or transplantation decision: window ends the day before; first
# treatment decision: window ends on the decision day (that day stays eligible)
first_dia_trans <- merged_ckd[!is.na(krt_startdate) |
                                !is.na(decision_tx_date1) |
                                !is.na(decision_date1), 
                              .(date_dia_trans = min(krt_startdate, 
                                                     decision_tx_date1, 
                                                     decision_date1 + 1, 
                                                     na.rm = TRUE)), 
                              by = id_name]

# Append first date of dialysis or transplantation
trans_dia_dt <- merge(lab_complete_dt,
                      first_dia_trans,
                      by = id_name,
                      all.x = TRUE)

# Remove visit_dates before which transplantation or dialysis was registered
no_trans_dia_dt <- trans_dia_dt[(is.na(date_dia_trans) |
                                   visit_date < date_dia_trans)]

# end the window the day before date_dia_trans (decision_date1 + 1 - 1 =
# decision day); a missing date_dia_trans keeps elig_until_3
no_trans_dia_dt[, elig_until_4 := pmin(elig_until_3,
                                       date_dia_trans - 1,
                                       na.rm = TRUE)]

#==============================================================================#
# 6. Eligibility criterion 5: no history of HIV or dementia --------------------
#==============================================================================#
# remove rows from the first HIV or dementia diagnosis on; windows end the day
# before
diagnoses_crit5 <- get_diagnoses(
  inpatient_dt = snr_inpatient,
  outpatient_dt = snr_outpatient,
  ids = unique(no_trans_dia_dt$LOPNR),
  max_date_dict = data.table(
    LOPNR = unique(no_trans_dia_dt$LOPNR),
    max_date = end_date
  )
)

# date of the first HIV or dementia diagnosis per patient
first_hiv_dem <- rbind(
  diagnosis_dates(diagnoses = diagnoses_crit5, comorbidity = "hiv"),
  diagnosis_dates(diagnoses = diagnoses_crit5, comorbidity = "dementia")
)[, .(date_hiv_dementia = min(visit_date)), by = id_name]

# append first date to data
hiv_dementia_dt <- merge(no_trans_dia_dt,
                         first_hiv_dem,
                         by = id_name,
                         all.x = TRUE)

# remove visit_dates before which hiv or dementia was registered
no_hiv_dementia_dt <- hiv_dementia_dt[is.na(date_hiv_dementia) |
                                        visit_date < date_hiv_dementia]

# eligible until the day before the diagnosis (a missing date keeps
# elig_until_4)
no_hiv_dementia_dt[, elig_until_5 := pmin(elig_until_4, 
                                          date_hiv_dementia - 1, 
                                          na.rm = TRUE)]

#==============================================================================#
# 7. Davies comorbidities of patients aged 80+ (covariate, not a criterion) ----
#==============================================================================#
# not an eligibility step: the Davies score of patients aged 80+ is needed as a
# covariate. Only the rows aged 80+ are filled (they have no Davies score yet);
# the rows aged 65-79 got their comorbidities in criterion 2
age_80_comorbidities <- copy(no_hiv_dementia_dt)
rows_80 <- age_80_comorbidities[, which(is.na(Davies_score))]
diagnoses_80 <- get_diagnoses(
  inpatient_dt = snr_inpatient,
  outpatient_dt = snr_outpatient,
  ids = unique(age_80_comorbidities[rows_80, LOPNR]),
  max_date_dict = data.table(
    LOPNR = unique(no_hiv_dementia_dt$LOPNR),
    max_date = end_date
  )
)

# comorbidities count from [-inf, 0]: 1 if diagnosed on or before the row's date
for (comorbidity in setdiff(Davies_comorbidities, "cancer")) {
  age_80_comorbidities[rows_80, (comorbidity) := any_event(
    dt = age_80_comorbidities[rows_80],
    dictionary = diagnosis_dates(diagnoses = diagnoses_80, 
                                 comorbidity = comorbidity),
    id_name = id_name,
    date_name = "visit_date",
    lookback_months = Inf
  )]
}

# cancer counts from [-36, 0] months: 1 if the row's date falls in a cancer
# period (from a cancer diagnosis until 36 months later, as for ages 65-79)
age_80_comorbidities[rows_80, cancer := in_any_period(
  dt = age_80_comorbidities[rows_80],
  periods = cancer_periods(diagnoses = diagnoses_80, months = 36),
  id_name = id_name,
  date_name = "visit_date",
  start_name = "cancer_start",
  end_name = "cancer_end"
)]

# Calculate Davies score
age_80_comorbidities[, Davies_score := rowSums(.SD, na.rm = TRUE), 
                     .SDcols = Davies_comorbidities]

#==============================================================================#
# 8. Eligibility criterion 6: no palliative care or nursing home admission -----
#==============================================================================#
# criterion 6: remove rows from the first palliative care or nursing home
# registration (outpatient MVO codes) on; windows end the day before
first_palliative <- snr_outpatient[LOPNR %in% age_80_comorbidities$LOPNR &
                                     (MVO == "061" | MVO == "020" |
                                        MVO == "243" |
                                        MVO == "246"), c(id_name, 
                                                         "INDATUMA"),
                                   with = FALSE][order(INDATUMA), 
                                                 .SD[1], 
                                                 by = id_name]
setnames(first_palliative, "INDATUMA", "date_palliative_nursing")

# append first date to data
palliative_dt <- merge(age_80_comorbidities,
                       first_palliative,
                       by = id_name,
                       all.x = TRUE)

# remove visit_dates before which palliative care was registered
no_palliative_dt <- palliative_dt[is.na(date_palliative_nursing) |
                                    visit_date < date_palliative_nursing]

# eligible until the day before (a missing date keeps elig_until_5)
no_palliative_dt[, elig_until_6 := pmin(elig_until_5, 
                                        date_palliative_nursing - 1, 
                                        na.rm = TRUE)]

#==============================================================================#
# 9. Expand to eligible days ---------------------------------------------------
#==============================================================================#
# one row per eligible day (covariates of the row that opened the window), from
# start_date on
elig_dt_expanded <- no_palliative_dt[, .(date = seq(visit_date,
                                                    elig_until_6,
                                                    by = "day")), 
                                     by = c(id_name,
                                            "visit_date",
                                            "elig_until_6",
                                            "birthdate",
                                            "DODSDAT",
                                            "female",
                                            "male",
                                            "egfr2021",
                                            lab_vars,
                                            "Davies_score",
                                            Davies_comorbidities,
                                            "decision_modality1",
                                            "decision_date1")]
elig_dt_expanded[, c("visit_date", "elig_until_6") := NULL]
setnames(elig_dt_expanded, "date", "visit_date")

# cut windows opened before start_date
elig_dt_expanded <- elig_dt_expanded[visit_date >= start_date]

#==============================================================================#
# 10. Analysis cohort and eligibility cohort -----------------------------------
#==============================================================================#

## 10.1 Analysis cohort: registered treatment decision on an eligible day ----
# day 0 = the eligible day of the first treatment decision; trt = dialysis (1)
# or CM (0)
cohort <- elig_dt_expanded[visit_date == decision_date1 &
                             !is.na(decision_modality1)]

# conservative management = 0, any dialysis modality = 1
cohort[, trt := factor(fifelse(decision_modality1 == "Konservativ behandling",
                               0L, 1L))]
table(cohort$trt, useNA = "ifany")

# define age
cohort <- calculate_age(dt = cohort,
                        birthdate_col = "birthdate",
                        visitdate_col = "visit_date")

## 10.2 Eligibility cohort: add one random eligible day for the others ---------
# randomly select a date among eligible dates for patients without a decision on
# an eligible day; this includes patients whose registered decision falls
# outside their eligible windows
elig_cohort_no_dec <- elig_dt_expanded[!(LOPNR %in% cohort$LOPNR), 
                                       .SD[sample(.N, 1)], 
                                       by = id_name]

# define age
elig_cohort_no_dec <- calculate_age(dt = elig_cohort_no_dec,
                                    birthdate_col = "birthdate",
                                    visitdate_col = "visit_date")

# define trt
elig_cohort_no_dec[, trt := NA]

# combine cohorts
elig_cohort <- rbind(cohort, elig_cohort_no_dec)

# Define S = 1 if in analysis data set and 0 otherwise
elig_cohort <- elig_cohort[, S := ifelse(is.na(trt), 0, 1)]

#==============================================================================#
# 11. Flow chart and save ------------------------------------------------------
#==============================================================================#
# number of patients excluded at each step (patients excluded at an earlier step
# are not counted again), and the size of the final cohort by treatment choice
flow_chart <- data.frame(
  names = c(
    "Initial number of patients with eGFR measurements",
    "Excluded: eGFR >= 20",
    "Excluded: age < 65, or 65 <= age < 80 with Davies comorbidity score < 2",
    "Excluded: at least one missing lab measurement (CRP not required)",
    "Excluded: previous dialysis or transplantation",
    "Excluded: HIV or dementia",
    "Excluded: palliative care or nursing home",
    "Eligible patients",
    "No registered treatment choice (dialysis or conservative management)",
    "Final cohort: registered treatment choice",
    "Patients who chose conservative management",
    "Patients who chose dialysis"
  ),
  counts = c(
    merged_ckd[, uniqueN(LOPNR)],
    merged_ckd[, uniqueN(LOPNR)] - low_egfr[, uniqueN(LOPNR)],
    low_egfr[, uniqueN(LOPNR)] - age_crit_dt[, uniqueN(LOPNR)],
    age_crit_dt[, uniqueN(LOPNR)] - lab_complete_dt[, uniqueN(LOPNR)],
    lab_complete_dt[, uniqueN(LOPNR)] - no_trans_dia_dt[, uniqueN(LOPNR)],
    no_trans_dia_dt[, uniqueN(LOPNR)] - no_hiv_dementia_dt[, uniqueN(LOPNR)],
    no_hiv_dementia_dt[, uniqueN(LOPNR)] - no_palliative_dt[, uniqueN(LOPNR)],
    no_palliative_dt[, uniqueN(LOPNR)],
    no_palliative_dt[, uniqueN(LOPNR)] - cohort[, uniqueN(LOPNR)],
    cohort[, .N],
    cohort[trt == 0, .N],
    cohort[trt == 1, .N]
  )
)

# flow chart figure (same counts), next to the Excel file
ggplot2::ggsave(
  plot = create_flow_chart(counts = flow_chart$counts),
  filename = paste0(results_path, "Supplemental/eFigure_2_flow_chart.png"),
  width = 10,
  height = 7.6,
  dpi = 300
)

# save file
save(elig_cohort, cohort, file = file.path(data_path, paste0("cohort.Rdata")))
