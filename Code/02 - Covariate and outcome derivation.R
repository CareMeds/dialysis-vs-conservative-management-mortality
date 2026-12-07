################################################################################
#                                                                              #
#   Decision for dialysis versus conservative management                       #
#   PART 2 - Covariate and outcome derivation                                  #
#                                                                              #
################################################################################
#
#  Purpose  Adds the covariates (measured on the decision date, day 0) and the
#           outcomes to the analysis cohort and the eligibility cohort, and
#           builds the long hospitalization and KRT tables used for home time.
#  Input    cohort.Rdata (from 01), merged_ckd.Rdata and snr_rrt_long.Rdata
#           (from 00), inpatient/outpatient diagnoses, drug register
#  Output   analysis_data_cohort.Rdata, analysis_data_elig_cohort.Rdata
#           long_cohort_hosp_krt_<h>y.Rdata (one per time horizon)
#
#  Look-back windows (months before day 0)
#    comorbidities [-inf, 0], cancer [-36, 0], hospitalizations [-12, 0],
#    medications [-6, 0], CRP [-12, 0], kidney disease and clinic [-inf, 0]
#
#  Sections
#    0. Set-up
#    1. Covariates and outcomes, per cohort (loop)
#       1.1  Type of dialysis          1.8  Education
#       1.2  Comorbidities             1.9  Clinic level and region
#       1.3  Hospitalizations          1.10 Calendar year
#       1.4  Medications               1.11 Outcomes
#       1.5  ESA and iron              1.12 Hospitalization and KRT tables
#       1.6  CRP                       1.13 Categorized covariates and save
#       1.7  Primary kidney disease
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

# load functions
pacman::p_load("dplyr", "tidyr", "readr", "lubridate", "stringr")
source("Code/utils/data_preparation.R")

# load data
load(file.path(data_path, "cohort.Rdata"))
load(file.path(data_path, "merged_ckd.Rdata"))
load(file.path(data_path, "snr_rrt_long.Rdata"))
snr_inpatient <- readRDS("Z:/SNR_Swedish_Renal_Registry/Data/raw data tables/snr_inpatient.rds")
snr_outpatient <- readRDS("Z:/SNR_Swedish_Renal_Registry/Data/raw data tables/snr_outpatient.rds")
snr_lmed <- readRDS("Z:/SNR_Swedish_Renal_Registry/Data/raw data tables/snr_lmed.rds")

# set as data tables
setDT(snr_inpatient)
setDT(snr_outpatient)
setDT(snr_lmed)

# set dates (stored as text yyyymmdd in the raw tables); incomplete dates, e.g.
# only the year registered, become NA
snr_inpatient[, c("INDATUMA", "UTDATUMA") := lapply(.SD, 
                                                    as.IDate, 
                                                    format = "%Y%m%d"), 
              .SDcols = c("INDATUMA", "UTDATUMA")]
snr_outpatient[, INDATUMA := as.IDate(INDATUMA, format = "%Y%m%d")]
snr_lmed[, EDATUM := as.IDate(EDATUM, format = "%Y-%m-%d")]

# time horizons (in years) for which outcomes, follow-up end dates and
# hospitalization/KRT tables are made, so the data files of 00, 01 and 02 serve
# both the two- and the five-year analyses
horizons <- c(2, 5)

#==============================================================================#
# 1. Covariates and outcomes, per cohort ---------------------------------------
#==============================================================================#
# the same steps are run for the analysis cohort (cohort) and the eligibility
# cohort (elig_cohort); the hospitalization and KRT tables (1.12) are made for
# the analysis cohort only
for (cohort_name in c("cohort", "elig_cohort")) {
  cat("Working on", cohort_name, "\n")
  # evaluate for correct cohort
  working_cohort <- eval(parse(text = cohort_name))
  
  ## 1.1 Type of dialysis (HD or PD) -------------------------------------------
  # decision_modality1 is registered in Swedish: conservative management, HD
  # (in-centre, self-care or home HD) or PD (incl. assisted PD)
  working_cohort[, dialysis_type := fifelse(
    decision_modality1 == "Konservativ behandling",
    "Conservative management",
    fifelse(
      decision_modality1 %in% c("HD", "Sj\xe4lv-HD", "Hem-HD"),
      "HD",
      fifelse(
        decision_modality1 %in% c("PD", "Assisterad PD"),
        "PD",
        NA_character_
      )
    )
  )]
  working_cohort[, dialysis_type := factor(dialysis_type,
                                           levels = c("PD", 
                                                      "HD", 
                                                      "Conservative management"))]
  
  ## 1.2 Comorbidities on the decision date (visit_date) -----------------------
  # 01 measured the Davies comorbidities at the start of the eligibility window;
  # they are computed again here, on the decision date
  Davies_comorbidities <- c("cancer",
                            "ihd",
                            "pvd",
                            "hf",
                            "dm",
                            "scvd",
                            "copd",
                            "cirr",
                            "psycho")
  other_comorb <- c(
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
    "aki"
  )
  
  # comorbidities that count from [-inf, 0]; cancer counts from [-36, 0] months
  # (below)
  comorb_inf <- c(setdiff(Davies_comorbidities, "cancer"), other_comorb)
  
  # all diagnoses from snr_inpatient and snr_outpatient (before end_date)
  diagnoses <- get_diagnoses(
    inpatient_dt = snr_inpatient,
    outpatient_dt = snr_outpatient,
    ids = unique(working_cohort$LOPNR),
    max_date_dict = data.table(
      LOPNR = unique(working_cohort$LOPNR),
      max_date = end_date
    )
  )
  
  # cohort without the Davies comorbidities from 01
  cohort_other_comorb <- working_cohort[, !c(Davies_comorbidities,
                                             "Davies_score"), 
                                        with = FALSE]
  
  # comorbidities count from [-inf, 0]: 1 if diagnosed on or before the decision
  # date
  for (comorbidity in comorb_inf) {
    cohort_other_comorb[, (comorbidity) := any_event(
      dt = cohort_other_comorb,
      dictionary = diagnosis_dates(diagnoses = diagnoses, 
                                   comorbidity = comorbidity),
      id_name = id_name,
      date_name = "visit_date",
      lookback_months = Inf
    )]
  }
  
  # cancer counts from [-36, 0] months: 1 if the decision date falls in a cancer
  # period (from a cancer diagnosis until 36 months later, as in 01)
  cohort_other_comorb[, cancer := in_any_period(
    dt = cohort_other_comorb,
    periods = cancer_periods(diagnoses = diagnoses, months = 36),
    id_name = id_name,
    date_name = "visit_date",
    start_name = "cancer_start",
    end_name = "cancer_end"
  )]
  
  # Davies score on the decision date
  cohort_other_comorb[, Davies_score := rowSums(.SD, na.rm = TRUE),
                      .SDcols = Davies_comorbidities]
  
  ## 1.3 Hospitalizations in the past year -------------------------------------
  # obtain snr_inpatient info, only relevant patients
  inpatient_dx_dt <- snr_inpatient[LOPNR %in% working_cohort$LOPNR, 
                                   .SD[1],
                                   by = c(id_name, "INDATUMA")][, c(id_name,
                                                                    "INDATUMA",
                                                                    "HDIA"), 
                                                                with = FALSE]
  
  # calculate the number of hospitalizations in past year (any + cardiovascular)
  # define start_date from which to look at hospitalizations by taking into
  # account leap years properly
  hosp_counts <- inpatient_dx_dt[working_cohort[, .(
    id = get(id_name),
    visit_date,
    start_date = add_period(date = visit_date, months = -12)
  )], on = .(LOPNR = id,
             INDATUMA >= start_date,
             INDATUMA <= visit_date), 
  nomatch = NULL][, .(n_hospital = .N,
                      n_cvd_hospital = sum(startsWith(HDIA, "I"), 
                                           na.rm = TRUE)),
                  by = .(LOPNR)]
  
  # merge with cohort
  cohort_hosp <- merge(cohort_other_comorb,
                       hosp_counts,
                       by = id_name,
                       all.x = TRUE)
  
  # replace NA by zero, i.e., if there was no hospitalization in the past year
  cohort_hosp[, `:=` (
    n_hospital = fifelse(is.na(n_hospital), 0L, n_hospital),
    n_cvd_hospital = fifelse(is.na(n_cvd_hospital), 0L, n_cvd_hospital)
  )]
  
  ## 1.4 Medications based on ATC code -----------------------------------------
  # drug register: dispensed prescriptions (one row per patient, date and ATC
  # code)
  lmed_dict <- snr_lmed[LOPNR %in% working_cohort$LOPNR, c(id_name,
                                                           "EDATUM", 
                                                           "ATC"), 
                        with = FALSE][, unique(.SD)]
  
  # ATC code patterns per medication class
  med_patterns <- list(
    bblock       = "^C07",
    calblock     = "^C08",
    diuretic     = "^C03",
    rasi         = "^C09A|^C09B|^C09C|^C09D",
    lipid        = "^C10",
    esa          = "^B03XA",
    phosbinder   = paste0(
      "^V03AE02|^V03AE03|^V03AE04|^V03AE05|^V03AE06|",
      "^V03AE07|^V03AE08"
    ),
    vitamind     = "^A11CC",
    digoxin      = "^C01AA05",
    vasodilator  = "^C01D",
    antiplatelet = "^B01AC",
    anticoag     = "^B01AA|^B01AE07|^B01AF|^B01AX05",
    iron_po      = "^B03AA|^B03AB|^B03AD|^B03AE",
    iron_iv      = "^B03AC"
  )
  
  # medication use: 1 if the class itself was dispensed at least once in [-6, 0]
  # months
  cohort_med <- copy(cohort_hosp)
  for (medication in names(med_patterns)) {
    # dictionary: the dates on which this class was dispensed
    med_dict <- lmed_dict[stringi::stri_detect_regex(ATC, 
                                                     med_patterns[[medication]]) %in% TRUE, 
                          .(LOPNR, visit_date = EDATUM)]
    cohort_med[, (medication) := any_event(
      dt = cohort_med,
      dictionary = med_dict,
      id_name = id_name,
      date_name = "visit_date",
      lookback_months = 6
    )]
  }
  
  ## 1.5 ESA and iron: combine the kidney registry and the drug register -------
  # kidney registry: ESA and iron as recorded at the most recent visit with an
  # ESA or iron record in [-6, 0] months (several records on one day: 1 if any
  # says so)
  esa_iron_ckd_dt <- merged_ckd[LOPNR %in% working_cohort$LOPNR &
                                  (!is.na(iron_med) |
                                     !is.na(esa)), .(
                                       esa_ckd     = max(fifelse(
                                         !is.na(esa) & esa == 1, 1, 0)),
                                       iron_iv_ckd = max(fifelse(
                                         !is.na(iron_type) & 
                                           iron_type == "i.v.", 1, 0
                                       )),
                                       iron_po_ckd = max(fifelse(
                                         !is.na(iron_type) &
                                           iron_type == "p.o.", 1, 0
                                       ))
                                     ), by = c(id_name, "visit_date")]
  
  # ESA and iron use: 1 if either source says so, the drug register (dispensing
  # in [-6, 0] months, cohort_med above) or the kidney registry (eTable 3
  # footnote)
  cohort_esa_iron <- copy(cohort_med)
  for (var_name in c("esa", "iron_iv", "iron_po")) {
    # kidney registry: value at the latest record in [-6, 0] months
    ckd_value <- latest_value(
      dt = cohort_esa_iron,
      dictionary = esa_iron_ckd_dt,
      id_name = id_name,
      date_name = "visit_date",
      var_name = paste0(var_name, "_ckd"),
      lookback_months = 6
    )
    ckd_value[is.na(ckd_value)] <- 0  # no record in [-6, 0] months: 0
    cohort_esa_iron[, (var_name) := pmax(get(var_name), ckd_value)]
  }
  
  ## 1.6 CRP (not required for eligibility; can be missing, imputed in 03) -----
  # latest CRP of the past year [-12, 0], as the other labs in 01
  crp_dt <- merged_ckd[LOPNR %in% working_cohort$LOPNR &
                         !is.na(crp), c(id_name, "visit_date", "crp"),
                       with = FALSE][, unique(.SD)]
  cohort_crp <- copy(cohort_esa_iron)
  cohort_crp[, crp := latest_value(
    dt = cohort_crp,
    dictionary = crp_dt,
    id_name = id_name,
    date_name = "visit_date",
    var_name = "crp",
    lookback_months = 12  # none: missing (NA)
  )]
  # numeric, also if CRP is stored as whole numbers (03 imputes it)
  cohort_crp[, crp := as.numeric(crp)]
  # NA when CRP missing; 03 recomputes it from crp_imp after imputation
  cohort_crp[, log_crp := log(crp + 1)]
  
  ## 1.7 Primary kidney disease ------------------------------------------------
  # 1 = Diabetesnefropati, 2 = Hypertoni, 3 = Other (polycystic kidney disease,
  # glomerulonephritis, pyelonephritis, renovascular, uremia NOS)
  prd_dt <- merged_ckd[LOPNR %in% working_cohort$LOPNR &
                         !is.na(prd_cat), c(id_name, "visit_date", "prd_cat"),
                       with = FALSE][, unique(.SD)]
  prd_dt[, prd_cat := fifelse(prd_cat == "Diabetesnefropati",
                              1,
                              fifelse(prd_cat == "Hypertoni", 2, 3))]
  
  # primary kidney disease of the latest record, any time before [-inf, 0]
  cohort_prd <- copy(cohort_crp)
  cohort_prd[, prd_cat := latest_value(
    dt = cohort_prd,
    dictionary = prd_dt,
    id_name = id_name,
    date_name = "visit_date",
    var_name = "prd_cat",
    lookback_months = Inf
  )]
  
  # define as factor
  cohort_prd[, prd_cat := factor(
    prd_cat,
    levels = c(1L, 2L, 3L),
    labels = c("Diabetesnefropati", "Hypertoni", "Other")
  )]
  
  ## 1.8 Education -------------------------------------------------------------
  # edu = 1 if the kidney registry has an information/education record
  # (info_date1, info_type1) dated on or before the decision date
  # dates of the education records
  edu_dt <- merged_ckd[LOPNR %in% working_cohort$LOPNR &
                         !is.na(info_date1) &
                         !is.na(info_type1), .(LOPNR, 
                                               visit_date = as.IDate(info_date1, 
                                                                     format = "%m/%d/%Y"))]
  
  # 1 if an education record is dated on or before the decision date [-inf, 0]
  cohort_edu <- copy(cohort_prd)
  cohort_edu[, edu := any_event(
    dt = cohort_edu,
    dictionary = edu_dt,
    id_name = id_name,
    date_name = "visit_date",
    lookback_months = Inf
  )]
  
  ## 1.9 Clinic level and region -----------------------------------------------
  # clinic, county and region (healthcare region, from the county) of the latest
  # record
  geo_dt <- merged_ckd[LOPNR %in% working_cohort$LOPNR &
                         (!is.na(clinic) |
                            !is.na(county)), # at least one is non-missing
                       c(id_name, "visit_date", "clinic", "county"), 
                       with = FALSE][, unique(.SD)]
  
  # county -> healthcare region
  county_to_region <- c(
    "Stockholm"       = "Stockholm",
    "Skane"           = "Sodra",
    "Blekinge"        = "Sodra",
    "Kronoberg"       = "Sodra",
    "Halland"         = "Sodra",
    "Orebro"          = "Orebro.Uppsala",
    "Uppsala"         = "Orebro.Uppsala",
    "Sodermanland"    = "Orebro.Uppsala",
    "Vastmanland"     = "Orebro.Uppsala",
    "Vastra Gotaland" = "Vastra",
    "Varmland"        = "Vastra",
    "Jonkoping"       = "Vastra",
    "Dalarna"         = "Vastra",
    "Gavleborg"       = "Vastra",
    "Kalmar"          = "Other regions",
    "Ostergotland"    = "Other regions",
    "Gotland"         = "Other regions",
    "Norrbotten"      = "Other regions",
    "Vasterbotten"    = "Other regions",
    "Vasternorrland"  = "Other regions",
    "Jamtland"        = "Other regions",
    # Okand / Ok\xe4nd mean Unknown: these are all referred to other
    # disciplines, merge with reference
    "Okand"           = "Other regions",
    "Ok\xe4nd"        = "Other regions",
    # Utrikes means Emigrated, merge with reference
    "Utrikes"         = "Other regions"
  )
  
  # Add region column based on mapping
  geo_dt[, region := county_to_region[county]]
  
  # local clinics
  clinic_lev1 <- c(
    "Avesta",
    "Bollnas",
    "Eksjo",
    "Gallivare",
    "Hassleholm",
    "Karlshamn",
    "Karlskoga",
    "Koping",
    "Ljungby",
    "Lycksele",
    "Mora",
    "Motala",
    "Nykoping",
    "Pitea",
    "Skelleftea",
    "Solleftea",
    "Varberg/Kungsbacka",
    "Varnamo",
    "Vastervik",
    "Ystad",
    "Angelholm",
    "Ornskoldsvik",
    "Visby",
    "Falkoping",
    "Gbg, Lundby",
    "Trelleborg",
    "Utrikes"
  )
  
  # regional clinics
  clinic_lev2 <- c(
    "Boras",
    "Danderyd",
    "Eskilstuna",
    "Falun",
    "Gavle",
    "Halmstad",
    "Helsingborg",
    "Jonkoping",
    "Kalmar",
    "Karlskrona",
    "Karlstad",
    "Kristianstad",
    "Norrkoping",
    "Skovde",
    "Sunderby",
    "Sundsvall",
    "Trollhattan, NAL",
    "Vasteras",
    "Vaxjo",
    "Ostersund",
    "Trollhattan",
    "Ej Njurmedicin"
  )
  
  # academic clinics
  clinic_lev3 <- c(
    "Gbg SU/Ostra",
    "Gbg, SU/Njurmed",
    "Gbg, SU/Trpl",
    "Karolinska Njur med",
    "Linkoping",
    "Lund Njurmed",
    "Malmo, Heleneholms",
    "Molndal",
    "Uppsala, med",
    "Uppsala, Trpl",
    "Umea",
    "Orebro",
    "Gbg/Ostra",
    "Huddinge-K Njur med",
    "Huddinge-K, Trpl",
    "Malmo",
    "Solna-K Njur med",
    "Solna, diaverum",
    "Nacka",
    "Sodertalje",
    "J\xe4rf\xe4lla"
  )
  
  # clinic, county and region of the latest record with a clinic or county, any
  # time before [-inf, 0]
  cohort_geo <- copy(cohort_edu)
  
  # (all three from the same record, as in a rolling join)
  cohort_geo[, c("clinic", "county", "region") := latest_value(
    dt = cohort_geo,
    dictionary = geo_dt,
    id_name = id_name,
    date_name = "visit_date",
    var_name = c("clinic", "county", "region"),
    lookback_months = Inf
  )]
  
  # create factor for clinic level
  cohort_geo[, clinic_level := factor(
    fifelse(
      clinic %in% clinic_lev1,
      1,
      fifelse(
        clinic %in% clinic_lev2,
        2,
        fifelse(clinic %in% clinic_lev3, 3, NA)
      )
    ),
    levels = 1:3,
    labels = c("Local", "Regional", "Academic")
  )]
  
  ## 1.10 Calendar year --------------------------------------------------------
  cohort_year <- cohort_geo[, calendar_year := year(as.IDate(visit_date))]
  
  ## 1.11 Outcomes: death, CV death, MI, stroke, KRT, MACE ---------------------
  # for every outcome and window: event indicator (event_<outcome>_<window>),
  # event date (event_dt_...) and time to event or censoring in days
  # (time2event_...)
  
  ### Data sets with the event dates -------------------------------------------
  # All-cause death
  death_dt <- cohort_year[, c(id_name,
                              "DODSDAT"), 
                          with = FALSE][, unique(.SD)]
  
  # CV death
  cv_death_dt <- merged_ckd[, c(id_name,
                                "DODSDAT", 
                                "ULORSAK"), 
                            with = FALSE][, unique(.SD)]
  
  # MI and Stroke
  mi_stroke_dt <- merge(snr_inpatient, 
                        death_dt, 
                        by = id_name, 
                        all.x = TRUE)
  
  # KRT date
  krt_dt <- merged_ckd[, c(id_name, 
                           "krt_startdate",
                           "krt_modality"), 
                       with = FALSE][, unique(.SD)]
  
  ### Outcome definitions ------------------------------------------------------
  # Define outcomes
  outcomes_list <- list(
    # All-cause death: uses DODSDAT from cohort
    death = list(
      dataset = death_dt,
      date_col = "DODSDAT",
      code_col = NULL,
      codes = NULL
    ),
    
    # Cardiovascular death: underlying cause of death ICD-10 I
    cvdeath = list(
      dataset = cv_death_dt,
      date_col = "DODSDAT",
      code_col = "ULORSAK",
      codes = "^I"
    ),
    
    # Myocardial infarction: main inpatient diagnosis I21-I23
    mi = list(
      dataset = mi_stroke_dt,
      date_col = "INDATUMA",
      code_col = "HDIA",
      codes = "^I21|^I22|^I23"
    ),
    
    # Stroke: main inpatient diagnosis I60-I64
    stroke = list(
      dataset = mi_stroke_dt,
      date_col = "INDATUMA",
      code_col = "HDIA",
      codes = "^I60|^I61|^I62|^I63|^I64"
    ),
    
    # KRT: uses krt_startdate
    KRT = list(
      dataset = krt_dt,
      date_col = "krt_startdate",
      code_col = NULL,
      codes = NULL,
      extra_cols = "krt_modality"  # also keep the modality
    )
  )
  
  # Define windows: 1 year, every time horizon, and unlimited follow-up
  windows <- c(list("1y" = 1), 
               setNames(as.list(horizons), paste0(horizons, "y")), 
               list("inf" = 100))
  
  # add outcomes to cohort_dt
  cohort_outcomes <- add_multiple_outcomes(
    cohort_dt = cohort_year,
    windows = windows,
    id_name = id_name,
    end_follow_up = as.IDate("2024-12-31"),
    outcomes_list = outcomes_list
  )
  
  ### Derived outcomes: non-CV death and MACE ----------------------------------
  # add non-CV death and MACE outcomes
  for (window in names(windows)) {
    # Non-CV death: death event but not CV death
    cohort_outcomes[, paste0("noncvdeath_", window) :=
                      fifelse(get(paste0("event_death_", window)) == 1 &
                                get(paste0("event_cvdeath_", window)) == 0, 
                              1L, 0L)]
    
    # MACE: composite of CV death, MI, Stroke
    # Event indicator columns
    mace_events <- c(
      paste0("event_cvdeath_", window),
      paste0("event_mi_", window),
      paste0("event_stroke_", window)
    )
    
    # Event date columns
    mace_dates <- c(
      paste0("event_dt_cvdeath_", window),
      paste0("event_dt_mi_", window),
      paste0("event_dt_stroke_", window)
    )
    
    # Compute MACE indicator: 1 if any of the components occurred
    cohort_outcomes[, paste0("event_mace_", window) :=
                      do.call(pmax, c(.SD, na.rm = TRUE)), 
                    .SDcols = mace_events]
    
    # Compute MACE date: earliest date among components
    cohort_outcomes[, paste0("event_dt_mace_", window) :=
                      do.call(pmin, c(.SD, na.rm = TRUE)), 
                    .SDcols = mace_dates]
    
    # Compute time to MACE from visit date
    cohort_outcomes[, paste0("time2event_mace_", window) :=
                      as.numeric(get(paste0("event_dt_mace_", window)) -
                                   visit_date)]
  }
  
  ### Follow-up end per time horizon -------------------------------------------
  # follow-up end per time horizon (followup_end_2y, followup_end_5y), kept for
  # every patient (also those without hospitalizations); 03 takes the one of the
  # chosen horizon
  for (h in horizons) {
    cohort_outcomes[, paste0("followup_end_", h, "y") :=
                      as.IDate(visit_date +
                                 get(paste0("time2event_death_", h, "y")))]
  }
  
  ## 1.12 Hospitalization and KRT tables (analysis cohort only) ----------------
  # long tables with one row per hospitalization episode and one row per KRT
  # modality period during follow-up; used to compute home time in 07
  # (one set of hospitalization + KRT tables per time horizon)
  # Only built for the analysis cohort (not for the other cohorts this function
  # runs on). Per horizon h (2 and 5 years) the loop:
  #   1. sets a temporary column followup_end = followup_end_<h>y (death or end
  #      of horizon)
  #   2. builds long_cohort_hosp: one row per hospital episode between
  #      visit_date and followup_end
  #   3. builds long_cohort_krt: one row per KRT modality period between
  #      visit_date and followup_end
  #   4. saves both to long_cohort_hosp_krt_<h>y.Rdata and drops the temporary
  #      followup_end
  # The loop runs over all horizons (not only horizon_yrs from Run all.R), so
  # the horizon-specific names are built here from h.
  if (cohort_name == "cohort")
    for (h in horizons) {
      # name of the time-to-death column for this horizon (days from visit_date
      # to death or censoring), carried into the hospitalization table
      time2death_var <- paste0("time2event_death_", h, "y")
      # temporary generic column, so the steps below can refer to followup_end
      # without the horizon suffix
      cohort_outcomes[, followup_end := get(paste0("followup_end_", h, "y"))]
      
      ### Hospitalization table ------------------------------------------------
      # Step 1: raw hospital stays of cohort patients.
      # Keep one row per unique (patient, start, stop) combination in case of
      # exact duplicate records in the raw snr_inpatient register.
      raw_hosp_dt <- snr_inpatient[LOPNR %in% working_cohort$LOPNR, .SD[1], 
                                   by = c(id_name,
                                          "INDATUMA",
                                          "UTDATUMA")][, c(id_name, 
                                                           "INDATUMA", 
                                                           "UTDATUMA"),
                                                       with = FALSE]
      
      # rename to more descriptive column names
      setnames(raw_hosp_dt,
               c("INDATUMA", "UTDATUMA"),
               c("hosp_start", "hosp_stop"))
      
      # Step 2: attach patient information (visit_date = treatment decision
      # date, treatment arm, time to death, death date, follow-up end) to each
      # stay. Inner join (nomatch = 0): only stays of patients in
      # cohort_outcomes are kept.
      hosp_sub <- raw_hosp_dt[cohort_outcomes[, c(id_name,
                                                  "visit_date",
                                                  "trt",
                                                  time2death_var,
                                                  "DODSDAT",
                                                  "followup_end"),
                                              with = FALSE], 
                              on = id_name, 
                              nomatch = 0]
      
      # Step 3: keep only stays that fall (partly) in follow-up.
      # keep hospitalizations that start after visit_date or are ongoing on it
      # (stays that ended before visit_date are dropped)
      hosp_sub <- hosp_sub[hosp_start > visit_date |
                             (hosp_start <= visit_date &
                                hosp_stop >= visit_date)]
      
      # stays ongoing at visit_date are cut so they start at visit_date
      # (only the part during follow-up counts)
      hosp_sub[hosp_start <= visit_date &
                 hosp_stop >= visit_date, hosp_start := visit_date]
      
      # restrict to the follow-up window (time horizon) from visit_date
      # (stays may still end after followup_end; they are not cut here)
      # drop stays starting after window
      hosp_sub <- hosp_sub[hosp_start <= followup_end]
      
      # Step 4: merge overlapping or touching stays (e.g. several departments)
      # into one episode: a new episode starts only when a stay starts after the
      # running maximum stop date
      setorder(hosp_sub, LOPNR, hosp_start, hosp_stop)
      
      # latest stop date of all earlier stays of the same patient (-Inf for the
      # first stay)
      hosp_sub[, prev_max_stop := shift(cummax(as.numeric(hosp_stop)),
                                        fill = -Inf), 
               by = LOPNR]
      
      # episode number: goes up by 1 each time a stay starts after all earlier
      # stays have ended
      hosp_sub[, episode := cumsum(as.numeric(hosp_start) > prev_max_stop),
               by = LOPNR]
      
      # Step 5: collapse each episode into a single row spanning its full
      # duration (earliest start, latest stop); the other columns are
      # patient-level, so the value of the last row of the episode is taken
      setorder(hosp_sub, LOPNR, episode, hosp_stop)
      merge_cols <- setdiff(
        names(hosp_sub),
        c(
          id_name,
          "episode",
          "hosp_start",
          "hosp_stop",
          "prev_max_stop"
        )
      )
      long_cohort_hosp <- hosp_sub[, c(list(
        hosp_start = min(hosp_start),
        hosp_stop  = max(hosp_stop)
      ),
      lapply(.SD, function(x)
        return(x[.N]))), by = .(LOPNR, episode), .SDcols = merge_cols]
      
      # Step 6: tidy up: drop the helper episode number, rename visit_date to
      # decision_date and put the columns in a fixed order
      long_cohort_hosp[, episode := NULL]
      setnames(long_cohort_hosp, "visit_date", "decision_date")
      setcolorder(
        long_cohort_hosp,
        c(
          id_name,
          "decision_date",
          "trt",
          "hosp_start",
          "hosp_stop",
          "DODSDAT",
          "followup_end",
          time2death_var
        )
      )
      
      ### KRT modality table ---------------------------------------------------
      # KRT modality periods: every KRT row (e.g. PD -> HD switch) holds from
      # its event_date until the next switch; patients without dialysis have no
      # rows Step 1: all KRT records (date, modality, KRT start date) of cohort
      # patients, without records that miss a KRT start date or modality; exact
      # duplicates removed
      raw_krt_dt <- unique(snr_rrt_long[LOPNR %in% working_cohort$LOPNR &
                                          !is.na(krt_startdate) &
                                          !is.na(krt_modality), 
                                        c(id_name, 
                                          "event_date", 
                                          "krt_modality", 
                                          "krt_startdate"), 
                                        with = FALSE])
      
      # Step 2: drop UNTRACED records: untraced patients (N=4) are assumed to
      # stay on their last known KRT modality
      long_cohort_krt <- raw_krt_dt[krt_modality != "UNTRACED"]
      
      # Step 3: add each patient's followup_end and keep only records dated on
      # or before it
      long_cohort_krt <- unique(cohort_outcomes[, .(LOPNR, 
                                                    followup_end)])[long_cohort_krt,
                                                                    on = id_name]
      long_cohort_krt <- long_cohort_krt[event_date <= followup_end]
      
      # Step 4: drop rows that repeat the previous modality (sorted on
      # event_date), so that each row marks a real change of modality
      setorder(long_cohort_krt, LOPNR, event_date)
      long_cohort_krt[, prev_mod := shift(krt_modality, type = "lag"), 
                      by = LOPNR]
      long_cohort_krt <- long_cohort_krt[is.na(prev_mod) |
                                           prev_mod != krt_modality]
      long_cohort_krt[, prev_mod := NULL]
      
      # Step 5: turn each change into a period [krt_start, krt_stop]
      # start of the period: the date of the change
      long_cohort_krt <- long_cohort_krt[, krt_start := event_date]
      
      # end of the period: the start of the next modality, or followup_end for
      # the last period
      long_cohort_krt[, krt_stop := shift(event_date, type = "lead"), 
                      by = LOPNR]
      long_cohort_krt[is.na(krt_stop), krt_stop := followup_end]
      
      # Step 6: drop RECOVERED periods: kidney function recovered, so no KRT
      # during these periods (they were kept until now so that they end the
      # preceding KRT period)
      long_cohort_krt <- long_cohort_krt[krt_modality != "RECOVERED"]
      
      ### Save -----------------------------------------------------------------
      # save the long-format hospitalization + KRT tables for later use
      # (multi-state modeling of home/hospital/death transitions, PART 12)
      save(long_cohort_hosp,
           long_cohort_krt,
           file = file.path(data_path, paste0(
             "long_cohort_hosp_krt_", h, "y.Rdata"
           )))
      
      # the horizon-specific followup_end is only kept in the tables above
      cohort_outcomes[, followup_end := NULL]
    }
  
  ## 1.13 Categorized covariates and save --------------------------------------
  # Categorize and set factors for all variables in one call
  cohort_final <- cohort_outcomes[, `:=`(
    age_cat = cut(
      age,
      breaks = c(0, 70, 75, 80, 10000),
      labels = c("65-69", "70-74", "75-79", "≥80"),
      right = FALSE
    ),
    
    Davies_score_cat = factor(cut(
      Davies_score,
      breaks = c(0, 2, 4, 10),
      labels = c("<2", "2-3", "≥4"),
      # breaks 0, 2, 4 with right = FALSE
      right = FALSE
    )),
    
    egfr_cat = factor(cut(
      egfr2021,
      breaks = c(0, 10, 15, 20),
      labels = c("<10", "10-14", "15-20"),
      right = FALSE
    )),
    
    iron_cat = factor(
      fifelse(iron_iv == 1, 1, fifelse(iron_po == 1, 2, 0)),
      levels = c(0, 1, 2),
      labels = c("No iron", "IV iron", "PO iron")
    ),
    
    sbp_cat = factor(cut(
      sbp,
      breaks = c(0, 120, 140, 160, 1000),
      labels = c("<120", "120-139", "140-159", "≥160"),
      right = FALSE
    )),
    
    dbp_cat = factor(cut(
      dbp,
      breaks = c(0, 80, 90, 100, 1000),
      labels = c("<80", "80-89", "90-99", "≥100"),
      right = FALSE
    )),
    
    calendar_year_cat = factor(cut(
      calendar_year,
      breaks = c(0, 2013, 2018, 10000),
      labels = c("2007-2012", "2013-2017", "2018-2024"),
      right = FALSE
    )),
    female = factor(female),
    male = factor(male),
    cancer = factor(cancer),
    ihd = factor(ihd),
    pvd = factor(pvd),
    hf = factor(hf),
    dm = factor(dm),
    scvd = factor(scvd),
    copd = factor(copd),
    cirr = factor(cirr),
    psycho = factor(psycho),
    acs = factor(acs),
    hyperten = factor(hyperten),
    vhd = factor(vhd),
    cevd = factor(cevd),
    af = factor(af),
    arrh = factor(arrh),
    lung = factor(lung),
    thrombo = factor(thrombo),
    liver = factor(liver),
    fracture = factor(fracture),
    aki = factor(aki),
    bblock = factor(bblock),
    calblock = factor(calblock),
    diuretic = factor(diuretic),
    rasi = factor(rasi),
    lipid = factor(lipid),
    phosbinder = factor(phosbinder),
    esa = factor(esa),
    vitamind = factor(vitamind),
    digoxin = factor(digoxin),
    vasodilator = factor(vasodilator),
    antiplatelet = factor(antiplatelet),
    anticoag = factor(anticoag),
    edu = factor(edu),
    clinic_level = factor(clinic_level),
    region = factor(region)
  )]
  
  # check missings
  print(sort(colSums(is.na(cohort))))
  
  # save cohort
  # (one file for all time horizons)
  save(cohort_final, file = file.path(data_path, paste0(
    "analysis_data_", cohort_name, ".Rdata"
  )))
}
