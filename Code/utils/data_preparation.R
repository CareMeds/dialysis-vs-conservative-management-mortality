################################################################################
#                                                                              #
#   Utils - data_preparation.R                                                 #
#   Cohort, eligibility, covariates and outcomes (00-02)                       #
#                                                                              #
################################################################################
#
#  Event columns made by add_multiple_outcomes() (02), per outcome and window:
#    event_<outcome>_<window>       1 = event in the window, 0 = no event
#    event_dt_<outcome>_<window>    date of the event, or of censoring
#    time2event_<outcome>_<window>  days from the decision date to that date
#
#  Sections and functions
#    1. Data preparation (00)
#        set_dates(), calculate_age()
#    2. Eligibility criteria (01)
#        add_period(), add_date_rows(), get_diagnoses(), list_icds(),
#        diagnosis_dates(), cancer_periods(), latest_value(), fill_egfr(),
#        eligibility_end(), any_event(), in_any_period()
#    3. Covariates and outcomes (02)
#        add_multiple_outcomes()
#
################################################################################

#==============================================================================#
# 1. Data preparation (00) -----------------------------------------------------
#==============================================================================#

#------------------------------------------------------------------------------#
# set_dates()
#   Converts the date columns of dt (text) to IDate with the given format, by
#   reference; invalid or incomplete dates become NA.
#------------------------------------------------------------------------------#
set_dates <- function(dt, cols, format) {
  return(dt[, (cols) := lapply(.SD, as.IDate, format = format), .SDcols = cols])
}

#------------------------------------------------------------------------------#
# calculate_age()
#   Adds the column age: completed years between birthdate and visit date.
#   Returns dt.
#------------------------------------------------------------------------------#
calculate_age <- function(dt, birthdate_col, visitdate_col) {
  dt[, age := as.integer(floor(lubridate::time_length(
    lubridate::interval(get(birthdate_col), get(visitdate_col)), "years"
  )))]
  return(dt)
}

#==============================================================================#
# 2. Eligibility criteria (01) -------------------------------------------------
#==============================================================================#

#------------------------------------------------------------------------------#
# add_period()
#   Shifts dates by years and/or months (negative = back), calendar-aware; a
#   non-existing date (29 Feb) rolls back to the month's last day, or with
#   roll_to_first = TRUE to the 1st of the next month (use for birthdays, as in
#   calculate_age()). Returns IDate.
#------------------------------------------------------------------------------#
add_period <- function(date,
                       years = 0,
                       months = 0,
                       roll_to_first = FALSE) {
  return(data.table::as.IDate(
    lubridate::add_with_rollback(
      date,
      lubridate::period(years = years, months = months),
      roll_to_first = roll_to_first
    )
  ))
}

#------------------------------------------------------------------------------#
# add_date_rows()
#   Adds a row on each date in new_dates (the id and date columns of dt) on
#   which eligibility can change without a visit, e.g. the 65th and 80th
#   birthday, the first birthday after a creatinine measurement or a day on
#   which the Davies score can change. Only dates after the patient's first row
#   (a row before it has no information to carry forward), on or before
#   study_end, before death, at an age in [min_age, max_age) and not already a
#   row. The new rows get the patient's birthdate, date of death and age (other
#   columns empty). Returns: dt with the new rows, sorted by patient and date.
#------------------------------------------------------------------------------#
add_date_rows <- function(dt,
                          new_dates,
                          id_name,
                          date_name,
                          birthdate_name,
                          death_name,
                          study_end,
                          min_age = 0,
                          max_age = Inf) {
  # birthdate, date of death and date of the first row of each patient in dt
  patients <- unique(dt[, c(id_name, birthdate_name, death_name), with = FALSE],
                     by = id_name)
  first_rows <- dt[, .(first_date = min(get(date_name))), by = id_name]
  patients <- patients[first_rows, on = id_name]
  
  # one candidate row per patient (in dt) and date, with the age on that date
  new_rows <- patients[unique(new_dates[, c(id_name, date_name), with = FALSE]), 
                       on = id_name, nomatch = NULL]
  new_rows <- calculate_age(dt = new_rows,
                            birthdate_col = birthdate_name,
                            visitdate_col = date_name)
  
  # keep the dates after the first row, on or before the study end, before death
  # and at an age in [min_age, max_age)
  new_rows <- new_rows[get(date_name) > first_date &
                         get(date_name) <= study_end &
                         (is.na(get(death_name)) |
                            get(date_name) < get(death_name)) &
                         age >= min_age &
                         age < max_age]
  new_rows[, first_date := NULL]
  
  # skip dates that already are a row
  new_rows <- new_rows[!dt, on = c(id_name, date_name)]
  
  # add the new rows (other columns empty) and sort
  out <- rbind(dt, new_rows, fill = TRUE)
  data.table::setkeyv(out, c(id_name, date_name))
  return(out)
}

#------------------------------------------------------------------------------#
# get_diagnoses()
#   All diagnoses (main and secondary, inpatient and outpatient) of the patients
#   in ids, as one row per patient, date and ICD-10 code (LOPNR, INDATUMA,
#   DIAGNOSIS), sorted. With max_date_dict (LOPNR, max_date): only the diagnoses
#   before the patient's max_date (patients not in it: all).
#------------------------------------------------------------------------------#
get_diagnoses <- function(inpatient_dt,
                          outpatient_dt,
                          ids,
                          max_date_dict = NULL) {
  # both registers contain the main diagnosis HDIA and the secondary diagnoses
  # DIA1 up to DIA30
  diagnosis_columns <- c("HDIA", paste0("DIA", 1:30))
  
  registers <- list(inpatient_dt, outpatient_dt)
  diagnoses <- data.table::rbindlist(lapply(registers, function(register) {
    # records of these patients; records without a date are dropped (sometimes
    # not registered)
    register <- register[!is.na(INDATUMA) &
                           LOPNR %in% ids, c("LOPNR", 
                                             "INDATUMA", 
                                             diagnosis_columns), with = FALSE]
    # one row per record and diagnosis column, empty columns dropped
    return(
      data.table::melt(
        register,
        id.vars = c("LOPNR", "INDATUMA"),
        measure.vars = diagnosis_columns,
        value.name = "DIAGNOSIS",
        na.rm = TRUE
      )[, .(LOPNR, INDATUMA, DIAGNOSIS)]
    )
  }))
  
  # "[BLANKAD]" (code withheld) is not a diagnosis
  diagnoses <- diagnoses[DIAGNOSIS != "[BLANKAD]"]
  
  # only diagnoses before the patient's max_date
  if (!is.null(max_date_dict)) {
    diagnoses <- max_date_dict[diagnoses, on = "LOPNR"][is.na(max_date) |
                                                          INDATUMA < max_date,
                                                        .(LOPNR, 
                                                          INDATUMA,
                                                          DIAGNOSIS)]
  }
  
  # one row per patient, date and code
  diagnoses <- unique(diagnoses)
  data.table::setorder(diagnoses, LOPNR, INDATUMA, DIAGNOSIS)
  return(diagnoses[])
}

#------------------------------------------------------------------------------#
# list_icds()
#   ICD-10 code patterns (regular expressions) of the comorbidities and of the
#   exclusion diagnoses (HIV, dementia).
#------------------------------------------------------------------------------#
list_icds <- function() {
  # list the ICD patterns for comorbidities
  return(
    list(
      ihd       = "^I2[0-5]",
      pvd       = "^I7[023]",
      hf        = "^I110|^I130|^I50",
      dm        = "^E1[0-4]",
      scvd      = "^M3[0-2]",
      cancer    = paste0("^C(", paste(
        c(
          sprintf("0%d", 0:9),
          # C00-C09 (C00-C26 in the supplement)
          10:26,
          30:34,
          37:41,
          43,
          45:50,
          51:58,
          60:76,
          81:86,
          88,
          90:97
        ),
        collapse = "|"
      ), ")"),
      copd      = "^J44",
      cirr      = "^K74",
      psycho    = paste0("^F(", paste(c(
        sprintf("0%d", 0:9), 10:69, 99
      ), collapse = "|"), ")"),
      hiv       = "^B2[0-4]",
      dementia  = "^F0[0-4]",
      acs       = "^I200|^I2[1-2]",
      hyperten  = "^I1[0-5]",
      vhd       = "^I3[4-7]",
      cevd      = "^I6[5-9]|^G45[0-9]|^G46",
      af        = "^I48",
      arrh      = "^I4[4-7]|^I49",
      lung      = "^I27|^J(4[0-7]|6[0-9]|70|84|85|92|96|982|983)",
      thrombo   = "^I26|^I80[1-9]|^I81|^I820|^I82[2-9]",
      liver     = "^B18|^I85[09]|^I982|^K7[0-7]",
      fracture  = "^S0(2[0-9])|^S[1-9]2|^T0[2,8]|^T1[0,2]|^M48[45]|^M843",
      aki       = "^N17"
    )
  )
}

#------------------------------------------------------------------------------#
# diagnosis_dates()
#   Dictionary of one comorbidity: the dates of the diagnoses whose ICD-10 code
#   matches its pattern in list_icds(), named visit_date as in the rows they are
#   looked up for (LOPNR, visit_date); diagnoses as returned by get_diagnoses().
#------------------------------------------------------------------------------#
diagnosis_dates <- function(diagnoses, comorbidity) {
  pattern <- list_icds()[[comorbidity]]
  return(diagnoses[stringi::stri_detect_regex(DIAGNOSIS, pattern), 
                   .(LOPNR, visit_date = INDATUMA)])
}

#------------------------------------------------------------------------------#
# cancer_periods()
#   Periods in which a cancer counts as a comorbidity [-months, 0]: from the day
#   of each cancer diagnosis (cancer_start) until 'months' months later
#   (cancer_end, the last day it counts; 29 February rolls back to 28 February).
#   Diagnoses as returned by get_diagnoses(). Returns: one row per cancer
#   diagnosis (LOPNR, cancer_start, cancer_end).
#------------------------------------------------------------------------------#
cancer_periods <- function(diagnoses, months = 36) {
  cancer_dates <- diagnosis_dates(diagnoses = diagnoses, comorbidity = "cancer")
  return(cancer_dates[, .(
    LOPNR,
    cancer_start = visit_date,
    cancer_end = add_period(date = visit_date, months = months)
  )])
}

#------------------------------------------------------------------------------#
# latest_value()
#   For each visit, retrieves information from the past up to 'lookback_months'
#   months: the value of var_name in the most recent dictionary record of the
#   same patient dated in [visit date - lookback_months, visit date] (the
#   visit's own day included; lookback_months = Inf: any time before).
#   - The dictionary has the same id and date columns as dt; records without a
#     value are skipped. As retrieve_past_info() did, but dt is not changed.
#   - Several records on the most recent day: the last one in the order of the
#     dictionary.
#   Returns: one value per row of dt in the order of dt (NA if there is no
#   record). With several var_name, a list of values from the same record 
#   (records with at least one of the values count).
#------------------------------------------------------------------------------#
latest_value <- function(dt,
                         dictionary,
                         id_name,
                         date_name,
                         var_name,
                         lookback_months = 12) {
  # Subset dictionary to valid entries for the specific variable(s): a date and
  # a value
  has_value <- Reduce(`|`, lapply(var_name, function(v) {
    return(!is.na(dictionary[[v]]))
  }))
  dict_sub <- data.table::data.table(
    id = dictionary[[id_name]],
    dict_date = dictionary[[date_name]],
    # row in the dictionary, to take the values from at the end
    row = seq_len(nrow(dictionary))
  )[has_value & !is.na(dictionary[[date_name]])]
  
  # Sort dictionary to ensure the most recent record is selected via mult =
  # 'last'
  data.table::setkeyv(dict_sub, c("id", "dict_date"))
  
  # All visits of dt (dt itself is not changed)
  visits <- data.table::data.table(id = dt[[id_name]], visit_date = dt[[date_name]])
  
  # Calculate the calendar-aware start date
  if (is.infinite(lookback_months)) {
    visits[, start_date := data.table::as.IDate("1900-01-01")]
  } else {
    # lookback_months back in time (29 February rolls back to 28 February)
    visits[, start_date := add_period(date = visit_date, months = as.integer(-lookback_months))]
  }
  
  # Non-equi join to find the last known record within the window
  last_row <- dict_sub[visits, on = .(id, 
                                      dict_date >= start_date,
                                      dict_date <= visit_date), 
                       mult = "last"]$row
  
  # Value(s) of that record; NA if there is none. One variable: a vector;
  # several variables: a named list with one vector per variable
  if (length(var_name) == 1) {
    values <- dictionary[[var_name]][last_row]
  } else {
    values <- list()
    for (v in var_name) {
      values[[v]] <- dictionary[[v]][last_row]
    }
  }
  return(values)
}

#------------------------------------------------------------------------------#
# fill_egfr()
#   eGFR (CKD-EPI 2021) on every row from the latest creatinine of the past year
#   (carried forward with its date) and the age and sex on that row;
#   screa_dictionary holds the measurements only. Needs age and female on all
#   rows. Returns dt with screa, screa_date and egfr2021.
#------------------------------------------------------------------------------#
fill_egfr <- function(dt,
                      screa_dictionary,
                      id_name = "LOPNR",
                      date_name = "visit_date") {
  # rows without creatinine columns (such as new_rows in 01) get them, empty
  if (!"screa" %in% names(dt))
    dt[, screa := NA_real_]
  if (!"screa_date" %in% names(dt))
    dt[, screa_date := data.table::as.IDate(NA)]
  
  # fill creatinine and its measurement date on every row that has none, in one
  # lookup: the latest measurement from the past 12 months (the row's own day
  # included); both come from the same dictionary row, so value and date always
  # belong together
  latest <- latest_value(
    dt = dt,
    # one row per measurement (patient, date, screa, screa_date)
    dictionary = screa_dictionary,
    id_name = id_name,
    # patient id column
    date_name = date_name,
    # row date column
    var_name = c("screa", "screa_date"),
    # creatinine and its date
    lookback_months = 12                  # a measurement counts for one year
  )
  # rows with their own measurement keep it, and its date
  no_value <- is.na(dt$screa)
  dt[no_value, c("screa", "screa_date") := list(latest$screa[no_value], 
                                                latest$screa_date[no_value])]
  
  # eGFR (CKD-EPI 2021) from that creatinine, with the age and sex on this row,
  # so the same creatinine gives a lower eGFR once a birthday has passed;
  # rows without a measurement in the past year keep a missing eGFR.
  # CKD-EPI 2021 creatinine equation (without race): eGFR (ml/min/1.73 m2) from
  # serum creatinine (umol/L), age and sex
  dt[, egfr2021 := {
    k <- ifelse(female == 1, 62, 80)
    alpha <- ifelse(female == 1, -0.241, -0.302)
    ifelse(
      female == 1,
      142 *
        (pmin(screa / k, 1)^alpha) *
        (pmax(screa / k, 1)^(-1.200)) *
        (0.9938^age) *
        1.012,
      142 *
        (pmin(screa / k, 1)^alpha) *
        (pmax(screa / k, 1)^(-1.200)) *
        (0.9938^age)
    )
  }]
  
  # return dt (dt[] makes it print when called at the console)
  return(dt[])
}

#------------------------------------------------------------------------------#
# eligibility_end()
#   End of an eligibility window that opens on visit_date: the day before the
#   next visit (within one year), otherwise the earliest of one year later, the
#   day before death and the study end. valid_until (optional) caps it, e.g. one
#   year after the eGFR measurement or the end of an earlier criterion's window
#   (NA valid_until = no window).
#------------------------------------------------------------------------------#
eligibility_end <- function(visit_date,
                            next_visit,
                            date_of_death,
                            study_end,
                            valid_until = NULL) {
  # 1 year forward (29 February rolls back to 28 February)
  plus_1_yr <- add_period(date = visit_date, years = 1)
  
  # End of eligibility
  end <- data.table::fifelse(
    # Case 1: Next visit exists and occurs within the 1-year window
    !is.na(next_visit) &
      next_visit <= plus_1_yr,
    
    # If same day (e.g., multiple records), end date is today; otherwise,
    # subtract 1 day
    data.table::fifelse(visit_date == next_visit, next_visit, next_visit - 1),
    
    # Case 2: no next visit within 1 year: earliest of 1 year after the visit,
    # the day before death and the study end
    pmin(plus_1_yr, date_of_death - 1, study_end, na.rm = TRUE)
  )
  
  # no na.rm here: a missing valid_until means no window, not "no limit"
  if (!is.null(valid_until))
    end <- data.table::as.IDate(pmin(end, valid_until))
  
  return(end)
}

#------------------------------------------------------------------------------#
# any_event()
#   For each visit, whether the patient has at least one dictionary record (e.g.
#   a diagnosis or a dispensing) up to 'lookback_months' months back: in [visit
#   date - lookback_months, visit date], the visit's own day included
#   (lookback_months = Inf: any time before). The dictionary has the same id and
#   date columns as dt; dt is not changed (as retrieve_past_info() with a 0/1
#   variable and fill_with_zero = TRUE). Returns: one value per row of dt, 1 if
#   so, else 0.
#------------------------------------------------------------------------------#
any_event <- function(dt,
                      dictionary,
                      id_name,
                      date_name,
                      lookback_months = 12) {
  # date of the most recent record within the window (NA if there is none)
  last_date <- latest_value(
    dt = dt,
    dictionary = dictionary,
    id_name = id_name,
    date_name = date_name,
    var_name = date_name,
    lookback_months = lookback_months
  )
  
  # 1 if there is such a record, else 0
  return(as.numeric(!is.na(last_date)))
}

#------------------------------------------------------------------------------#
# in_any_period()
#   For each row, whether its date falls in at least one period [start, end] of
#   the same patient (both days included), e.g. the 36 months in which a cancer
#   counts. periods has the id column of dt and the columns start_name and
#   end_name; dt is not changed. Returns: one value per row of dt, 1 if so, else
#   0.
#------------------------------------------------------------------------------#
in_any_period <- function(dt,
                          periods,
                          id_name,
                          date_name,
                          start_name,
                          end_name) {
  # all rows of dt, numbered
  rows <- data.table::data.table(id = dt[[id_name]],
                                 date = dt[[date_name]],
                                 row = seq_len(nrow(dt)))
  
  # all periods
  period_dt <- data.table::data.table(id = periods[[id_name]],
                                      start = periods[[start_name]],
                                      end = periods[[end_name]])
  
  # numbers of the rows that fall in a period of the same patient (non-equi
  # join)
  rows_in_period <- period_dt[rows, on = .(id, start <= date, end >= date), 
                              nomatch = NULL, row]
  
  # 1 if the row falls in a period, else 0
  return(as.numeric(rows$row %in% rows_in_period))
}

#==============================================================================#
# 3. Covariates and outcomes (02) ----------------------------------------------
#==============================================================================#

#------------------------------------------------------------------------------#
# add_multiple_outcomes()
#   Computes every outcome in outcomes_list for every window in windows
#   and merges them into the cohort. All-cause death is not censored at death;
#   the other outcomes are.
#   Returns: cohort_dt with three columns per outcome and window.
#------------------------------------------------------------------------------#
add_multiple_outcomes <- function(cohort_dt,
                                  windows,
                                  id_name,
                                  end_follow_up,
                                  outcomes_list) {
  # Copy the cohort to avoid modifying the original
  dt <- copy(cohort_dt)
  
  # Loop through each follow-up window
  for (win_name in names(windows)) {
    window <- windows[[win_name]]
    
    # Loop through each outcome (death, cvdeath, MI, stroke, etc.)
    for (outcome_name in names(outcomes_list)) {
      outcome <- outcomes_list[[outcome_name]]
      
      ## Compute the outcome for this window ---------------------------------
      # the event is the first one after visit_date; follow-up is censored at
      # the earliest of the end of follow-up, visit_date + window and (if
      # censor_at_death) the date of death. Result (res): one row per patient
      # with event, event_dt, time2event (+ extra_cols), all with the suffix
      # (e.g. "_death_5y") added to the names
      
      # only censor at all-cause death if it is not the outcome
      censor_at_death <- outcome_name != "death"
      date_col        <- outcome$date_col    # column with the event date
      code_col        <- outcome$code_col    # column with ICD/event code (optional)
      codes           <- outcome$codes       # regex pattern to filter events (optional)
      extra_cols      <- outcome$extra_cols  # extra columns
      suffix          <- paste0("_", outcome_name, "_", win_name)
      
      # Make a copy of the cohort to avoid modifying it
      res <- copy(dt)
      
      # rename ID name temporarily
      setnames(res, id_name, "ID")
      
      # If an external outcome dataset is supplied (e.g., CV death, MI, Stroke)
      if (!is.null(outcome$dataset)) {
        outcome_dataset <- outcome$dataset
        
        # Filter rows by ICD/event codes if a code column and regex are supplied
        if (!is.null(code_col) & !is.null(codes)) {
          outcome_dataset <- outcome_dataset[grepl(codes, get(code_col))]
        }
        
        # Keep ID + event date + any extra columns requested
        keep_cols <- c(id_name, date_col, extra_cols)
        outcome_dataset <- outcome_dataset[, ..keep_cols]
        setnames(outcome_dataset,
                 c(id_name, date_col),
                 c("ID", "event_date"))
        
        # Join the cohort columns (incl. visit_date) to the events
        outcome_dataset <- res[, ][outcome_dataset, on = "ID", nomatch = 0]
        
        # Filter events after visit_date and get the earliest event per ID
        setorder(outcome_dataset, ID, event_date)
        earliest_events <- outcome_dataset[event_date > visit_date, .SD[1, 
                                                                        c("event_date",
                                                                          extra_cols),
                                                                        with = FALSE],
                                           by = "ID"]
        
        # Merge earliest_events back into the cohort
        res <- earliest_events[res, on = "ID"]
      } else {
        # If no external dataset, assume the event date is in the cohort itself
        # (e.g., DODSDAT for all-cause death)
        res[, event_date := get(date_col)]
      }
      
      # censoring date: earliest of end of follow-up, visit date + window
      # (calendar-aware) and, if censor_at_death, the date of death
      if (censor_at_death) {
        res[, censor := pmin(DODSDAT,
                             end_follow_up,
                             add_period(date = visit_date, years = window),
                             na.rm = TRUE)]
      } else {
        # For mortality outcome: do NOT censor at DODSDAT
        res[, censor := pmin(end_follow_up,
                             add_period(date = visit_date, years = window),
                             na.rm = TRUE)]
      }
      
      # event = 1 if the event date is after visit_date and on or before the
      # censoring date
      res[, event := fifelse(!is.na(event_date) &
                               event_date > visit_date &
                               event_date <= censor,
                             1L,
                             0L)]
      
      # extra info (e.g. KRT modality) only applies to events inside the window
      if (!is.null(extra_cols)) {
        res[event == 0L, (extra_cols) := NA]
      }
      
      # Order by ID, descending event (so 1 comes before 0), and ascending
      # event_date
      setorder(res, ID, -event, event_date)
      
      # Keep the first row per patient
      res <- res[, .SD[1], by = ID]
      
      # event or censoring date and time to event (days)
      res[, event_dt := fifelse(event == 1L, event_date, censor)]
      
      # Time to event in days, automatically taking into account leap years
      res[, time2event := as.numeric(event_dt - visit_date)]
      
      # Rename columns to include outcome and window suffix
      keep <- c("ID", "event", "event_dt", "time2event", extra_cols)
      res <- res[, ..keep]
      setnames(res, "ID", id_name) # revert naming
      
      var <- c("event", "event_dt", "time2event", extra_cols)
      setnames(res, old = var, new = paste0(var, suffix)) # add suffix for clarity
      
      # Merge the computed outcome back into the main cohort table
      dt <- merge(dt, res, by = id_name, all.x = TRUE)
    }
  }
  
  return(dt[])
}
