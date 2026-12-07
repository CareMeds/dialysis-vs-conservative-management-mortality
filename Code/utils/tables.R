################################################################################
#                                                                              #
#   Utils - tables.R                                                           #
#   Tables of the paper and supplement, and text statistics                    #
#                                                                              #
################################################################################
#
#  Sections and functions
#    1. Weights (03)
#        fix_counts(), extract_proportion(), create_baseline_table(),
#        create_ps_coef_table(), create_weight_summary_table() (eTable 5)
#    2. Descriptives (04)
#        insert_section_breaks(), format_baseline_table(),
#        create_baseline_tables() (Table 1, eTables 2, 10, 13)
#    3. ATE (05)
#        create_follow_up_table(), build_results_table()
#    4. Home time (07)
#        build_home_time_table_dt(), create_table_2() (Table 2)
#    5. Continuous HTE (08)
#        risk_model_table(), create_etable_4(), create_hte_table_block(),
#        create_hte_table() (eTables 4, 7, 9)
#    6. Worked example (09)
#        lp_formula(), create_example_patient_table() (eMethods 3)
#    7. Unmeasured confounding (11)
#        create_confounding_example_table()
#    8. Positivity (12)
#        write_statistics_text()
#
################################################################################

#==============================================================================#
# 1. Weights (03) --------------------------------------------------------------
#==============================================================================#

#------------------------------------------------------------------------------#
# fix_counts()
#   Removes decimals from (weighted) counts in table cells, e.g. "370.9 (11.3)"
#   -> "371 (11.3)", and from the weighted sample size, e.g. "342.2" -> "342".
#------------------------------------------------------------------------------#
fix_counts <- function(x) {
  return(sapply(x, function(cell) {
    # Fix "370.9 (11.3)" -> "371 (11.3)" and "342.2" -> "342"
    m <- regmatches(cell, regexpr("^\\d+\\.\\d+(?=\\s*\\(|$)", cell, perl = TRUE))
    if (length(m) == 1) {
      cell <- sub("^\\d+\\.\\d+", round(as.numeric(m)), cell)
    }
    return(cell)
  }, USE.NAMES = FALSE))
}

#------------------------------------------------------------------------------#
# extract_proportion()
#   The % value inside the parentheses of a table cell such as "35 (12)" (NA if
#   none).
#------------------------------------------------------------------------------#
extract_proportion <- function(entry) {
  match <- regmatches(entry, regexpr("\\(([^)]+)\\)", entry))
  if (length(match) > 0) {
    return(as.numeric(sub("\\(([^)]+)\\)", "\\1", match)))
  } else {
    return(NA)
  }
}

#------------------------------------------------------------------------------#
# create_baseline_table()
#   Baseline table (tableone), unweighted or weighted (survey design), overall
#   and, with treatmentColumn, by group with SMDs. Categorical SMDs that
#   tableone leaves empty (one per level) are computed from the proportions with
#   the absolute standardized difference of the proportions; the header row of a
#   categorical variable gets no SMD (the levels have one). Returns: list with
#   formatted_table (kable), raw_table (matrix) and smd_table (numeric SMDs, 
#   NA without treatmentColumn).
#------------------------------------------------------------------------------#
create_baseline_table <- function(data,
                                  id_name,
                                  weights = NULL,
                                  vars,
                                  categoricalVars,
                                  continuousVars,
                                  IQRVars = NULL,
                                  treatmentColumn = NULL,
                                  treatmentLabel = NULL,
                                  controlLabel,
                                  treatmentValue = NULL,
                                  controlValue = NULL,
                                  tableCaption,
                                  tableRowLabels = NA) {
  # treatmentValue / controlValue: the values in treatmentColumn (default "1" /
  # "0"; pass e.g. "HD" / "PD" for dialysis_type); the labels are only display
  # names
  if (is.null(treatmentValue))
    treatmentValue <- "1"
  if (is.null(controlValue))
    controlValue <- "0"
  # extract IDs
  data <- copy(data)
  data[, ID := get(id_name)]
  
  ## Overall baseline table (weighted or unweighted) ---------------------------
  if (is.null(weights)) {
    table_overall <- tableone::CreateTableOne(
      vars = vars,
      data = data,
      factorVars = categoricalVars,
      includeNA = TRUE
    )
  } else {
    weighted_baseline <- survey::svydesign(ids = ~ ID,
                                           weights = ~ weights,
                                           data = data)
    table_overall <- tableone::svyCreateTableOne(
      vars = vars,
      data = weighted_baseline,
      factorVars = categoricalVars,
      includeNA = TRUE
    )
  }
  
  # Correctly specify decimal arguments (catDigits etc.)
  table_overall <- print(
    table_overall,
    printToggle = FALSE,
    nonnormal = IQRVars,
    noSpaces = TRUE,
    catDigits = 1,
    contDigits = 1,
    pDigits = 3,
    format = "fp"
  )
  
  # Only apply to rows belonging to categorical variables
  cont_rows <- grepl(paste0("^(", paste(continuousVars, collapse = "|"), ")"),
                     trimws(rownames(table_overall)))
  rn <- rownames(table_overall)
  table_overall[!cont_rows, ] <- apply(table_overall[!cont_rows, , 
                                                     drop = FALSE], 2, 
                                       fix_counts)
  rownames(table_overall) <- rn
  
  # Optional row labels
  if (!is.null(tableRowLabels) && length(tableRowLabels) > 1) {
    row.names(table_overall) <- tableRowLabels
  }
  colnames(table_overall) <- c("Overall")
  
  ## Baseline table stratified by treatment group (if provided) ----------------
  if (!is.null(treatmentColumn)) {
    if (is.null(weights)) {
      table_stratified <- tableone::CreateTableOne(
        vars = vars,
        data = data,
        factorVars = categoricalVars,
        strata = treatmentColumn
      )
    } else {
      weighted_baseline <- survey::svydesign(ids = ~ ID,
                                             weights = ~ weights,
                                             data = data)
      table_stratified <- tableone::svyCreateTableOne(
        vars = vars,
        data = weighted_baseline,
        factorVars = categoricalVars,
        strata = treatmentColumn
      )
    }
    
    # Correctly specify decimal arguments (catDigits etc.)
    table_stratified <- print(
      table_stratified,
      printToggle = FALSE,
      nonnormal = IQRVars,
      noSpaces = TRUE,
      catDigits = 1,
      contDigits = 1,
      pDigits = 3,
      smd = TRUE
    )
    
    # Only apply to rows belonging to categorical variables
    cont_rows <- grepl(paste0("^(", paste(continuousVars, collapse = "|"), ")"), 
                       trimws(rownames(table_stratified)))
    rn <- rownames(table_stratified)
    table_stratified_rounded <- table_stratified
    table_stratified_rounded[!cont_rows, ] <- apply(table_stratified[!cont_rows, ,
                                                                     drop = FALSE], 
                                                    2, fix_counts)
    rownames(table_stratified_rounded) <- rn
    
    # Keep treatment, control, and SMD columns
    table_stratified <- as.matrix(cbind(table_stratified_rounded[, c(treatmentValue, 
                                                                     controlValue)], 
                                        table_stratified[, "SMD"]))
    
    # Optional row labels
    if (!is.null(tableRowLabels) && length(tableRowLabels) > 1) {
      row.names(table_stratified) <- tableRowLabels
    }
    
    colnames(table_stratified) <- c(treatmentLabel, controlLabel, "SMD")
    
    # Handle SMD values: 1. extract numeric SMDs from the table
    SMDs <- table_stratified[which(table_stratified[, "SMD"] != ""), "SMD"]
    smd_table <- suppressWarnings(as.numeric(SMDs))
    smd_table[which(SMDs == "<0.001")] <- 0
    names(smd_table) <- names(SMDs)
    
    # 2. Compute categorical SMDs manually using extracted proportions
    smd_values <- sapply(1:nrow(table_stratified), function(i) {
      treatment_entry <- table_stratified[i, treatmentLabel]
      control_entry <- table_stratified[i, controlLabel]
      
      pT <- extract_proportion(entry = treatment_entry) / 100
      pC <- extract_proportion(entry = control_entry) / 100
      
      if (!is.na(pT) && !is.na(pC)) {
        # absolute standardized difference of two proportions (unsigned, as
        # tableone's SMDs)
        return(abs(pT - pC) / (sqrt((
          pT * (1 - pT) + pC * (1 - pC)
        ) / 2)))
      } else {
        return(NA)
      }
    })
    smd_values <- round(smd_values, 3)
    
    # 3. Merge manual SMDs and existing ones
    existing_smd <- suppressWarnings(as.numeric(table_stratified[, "SMD"]))
    new_smd <- ifelse(is.na(existing_smd), smd_values, existing_smd)
    table_stratified[, "SMD"] <- fmt(x = new_smd, digits = 3)

    # categorical variables with more than two levels: SMDs per level only, the
    # header row of the variable (no values in the groups) is left empty
    table_stratified[table_stratified[, treatmentLabel] == "", "SMD"] <- ""

    # replace NA SMD by empty string; NA (not applicable) for the number of
    # participants
    table_stratified[which(table_stratified == "NA")] <- ""
    table_stratified[1, "SMD"] <- "NA"
    
    ## Combine overall + stratified tables -------------------------------------
    table_1 <- cbind(table_overall, table_stratified)
    colnames(table_1) <- c("Overall", treatmentLabel, controlLabel, "SMD")
    
  } else {
    # If no treatment column, only overall table
    table_1 <- table_overall
    colnames(table_1) <- c("Overall")
    smd_table <- NA
  }
  
  ## Pretty print using knitr::kable -------------------------------------------
  formatted_table <- knitr::kable(table_1,
                                  align = "c",
                                  caption = as.character(tableCaption))
  
  ## Return both formatted and raw data ----------------------------------------
  return(list(
    formatted_table = formatted_table,
    raw_table = table_1,
    smd_table = smd_table
  ))
}

#------------------------------------------------------------------------------#
# create_ps_coef_table()
#   Coefficients and odds ratios (exp(coefficients) of the logistic PS model)
#   with 95% CIs, one row per model coefficient (in the order of the model terms
#   of 03).
#------------------------------------------------------------------------------#
create_ps_coef_table <- function(out_weights) {
  ps_coef_table <- data.frame(
    fmt_ci(
      estimate = as.numeric(out_weights$coef_ps),
      lower = as.numeric(out_weights$lower_ps),
      upper = as.numeric(out_weights$upper_ps),
      digits = 2
    ),
    fmt_ci(
      estimate = exp(as.numeric(out_weights$coef_ps)),
      lower = exp(as.numeric(out_weights$lower_ps)),
      upper = exp(as.numeric(out_weights$upper_ps))
    )
  )
  # row names in the order of the model coefficients
  rownames(ps_coef_table) <- c(
    "Intercept",
    "Age",
    "Age^2",
    "Age category 70-74 versus 65-69",
    "Age category 75-79 versus 65-69",
    "Age category ≥80 versus 65-69",
    "Female",
    "eGFR",
    "eGFR^2",
    "eGFR category 10-14 versus < 10",
    "eGFR category 15-20 versus < 10",
    "Davies score category 2-3 versus < 2",
    "Davies score category ≥4 versus < 2",
    "Calendar year 2013-2017 versus 2007-2012",
    "Calendar year 2018-2024 versus 2007-2012",
    "SBP",
    "SBP category 120-139 versus <120",
    "SBP category 140-159 versus <120",
    "SBP category ≥160 versus <120",
    "DBP",
    "DBP category 80-89 versus <80",
    "DBP category 90-99 versus <80",
    "DBP category ≥100 versus <80",
    "Total calcium, mg/dL",
    "Phosphorus, mg/dL",
    "Albumin, g/dL",
    "Haemoglobin, g/dL",
    "C-reactive protein",
    "Primary kidney disease hypertension versus diabetic nephropathy",
    "Primary kidney disease other versus diabetic nephropathy",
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
    "Diuretics",
    "Renin-angiotensin system inhibitors",
    "Lipid lowering agents",
    "Phosphate binder",
    "Erythropoietin stimulating agents",
    "Vitamin D",
    "Digoxin",
    "Vasodilator",
    "Antiplatelet agents",
    "Anticoagulants",
    "Number of hospitalizations in previous year",
    "Number of cardiovascular hospitalizations in previous year",
    "Education",
    "Iron intravenous versus no iron",
    "Iron per os versus no iron",
    "Clinic level regional versus local",
    "Clinic level academic versus local",
    "Other versus Örebro/Uppsala",
    "Södra versus Örebro/Uppsala",
    "Stockholm versus Örebro/Uppsala",
    "Västra versus Örebro/Uppsala",
    "Age * vasodilator",
    "Age^2 * vasodilator",
    "Age * Other regions",
    "Age^2 * Other regions",
    "Age * Sodra",
    "Age^2 * Sodra",
    "Age * Stockholm",
    "Age^2 * Stockholm",
    "Age * Vastra",
    "Age^2 * Vastra",
    "Age 70-74 * Other regions",
    "Age 75-79 * Other regions",
    "Age ≥80 * Other regions",
    "Age 70-74 * Sodra",
    "Age 75-79 * Sodra",
    "Age ≥80 * Sodra",
    "Age 70-74 * Stockholm",
    "Age 75-79 * Stockholm",
    "Age ≥80 * Stockholm",
    "Age 70-74 * Vastra",
    "Age 75-79 * Vastra",
    "Age ≥80 * Vastra",
    "eGFR * Acute kidney injury",
    "eGFR^2 * Acute kidney injury"
  )
  colnames(ps_coef_table) <- c("Coefficients (95% CI)", "OR (95% CI)")
  return(ps_coef_table)
}

#------------------------------------------------------------------------------#
# create_weight_summary_table()
#   Summary statistics of the weights (min, quartiles, mean, max, 2 decimals)
#   overall and per arm, one block per weighting method (eTable 5); the weights
#   are in the columns sw_<method> of data.
#------------------------------------------------------------------------------#
create_weight_summary_table <- function(data, w_meths) {
  # min, quartiles, mean and max of one weight vector
  summarize_col <- function(x) {
    return(c(
      Min    = min(x),
      Q1     = quantile(x, 0.25),
      Median = median(x),
      Mean   = mean(x),
      Q3     = quantile(x, 0.75),
      Max    = max(x)
    ))
  }
  
  weight_summary <- data.table::rbindlist(lapply(w_meths, function(w_meth) {
    # weights of this method, overall and per arm
    w <- data[[paste0("sw_", w_meth)]]
    return(data.table::data.table(
      Method    = w_meth,
      Statistic = c("Min", "Q1", "Median", "Mean", "Q3", "Max"),
      Overall   = sprintf("%.2f", summarize_col(x = w)),
      Control   = sprintf("%.2f", summarize_col(x = w[data$trt == 0])),
      Treated   = sprintf("%.2f", summarize_col(x = w[data$trt == 1]))
    ))
  }), fill = TRUE)
  return(weight_summary)
}

#==============================================================================#
# 2. Descriptives (04) ---------------------------------------------------------
#==============================================================================#

#------------------------------------------------------------------------------#
# insert_section_breaks()
#   Inserts a labeled blank header row before each named section of a baseline
#   table (an unnamed section gets none). section_sizes: vector of the number of
#   rows per section, named by the section label.
#------------------------------------------------------------------------------#
insert_section_breaks <- function(tbl, section_sizes) {
  section_names <- names(section_sizes)
  ends <- cumsum(section_sizes)
  starts <- c(1, head(ends, -1) + 1)
  
  out <- tbl[0, , drop = FALSE]
  for (i in seq_along(section_sizes)) {
    # blank row with the section name as row label
    if (section_names[i] != "") {
      out <- rbind(out, matrix(
        rep("", ncol(tbl)),
        nrow = 1,
        dimnames = list(section_names[i], colnames(tbl))
      ))
    }
    out <- rbind(out, tbl[starts[i]:ends[i], , drop = FALSE])
  }
  return(out)
}

#------------------------------------------------------------------------------#
# format_baseline_table()
#   Baseline table in the layout of Table 1: the table before weighting next to
#   the table after weighting (separated by an empty column) under three header
#   rows: "Participants, No. (%)", "Before <weight_label>" / "After
#   <weight_label>", and stub_header with the column names. Returns: character
#   matrix with the row labels in the first column, written without row and
#   column names.
#------------------------------------------------------------------------------#
format_baseline_table <- function(before, after, weight_label, stub_header) {
  n_cols <- ncol(before)
  header <- rbind(
    c("", "Participants, No. (%)", rep("", 2 * n_cols)),
    c("", paste("Before", weight_label), rep("", n_cols),
      paste("After", weight_label), rep("", n_cols - 1)),
    c(stub_header, colnames(before), "", colnames(after))
  )
  out <- rbind(header, cbind(rownames(before), before, "", after))
  dimnames(out) <- NULL
  return(out)
}

#------------------------------------------------------------------------------#
# create_baseline_tables()
#   Baseline tables per weighting method:
#     - unweighted and IPTW: main table (Table 1), HD versus PD (eTable 10), and
#       the full eligibility cohort (eTable 13, unweighted)
#     - IPSW: full eligibility cohort weighted to all eligible (eTable 13)
#     - all but IPSW and IPSW x IPTW: full table (eTable 2) and SMDs for the
#       love plot
#   row_label_sections / row_label_sections_main: row labels per section of the
#   full tables / Table 1 (an unnamed section gets no header row).
#   SMD_elig / SMD_elig_wt: SMDs of decision registered versus all eligible
#   before / after IPSW, one per row of eTable 13 without the number of
#   participants (NA: no SMD).
#   Returns: list with table_1, etable_2, etable_10, etable_13 (unweighted next
#   to weighted) and the SMDs (without male) of every weighting method with a
#   full table, i.e. all but IPSW and IPSW x IPTW (smds).
#------------------------------------------------------------------------------#
create_baseline_tables <- function(baseline,
                                   elig_cohort,
                                   id_name,
                                   trt_var,
                                   w_meths,
                                   listvar,
                                   listvar_main,
                                   catvar,
                                   contvar,
                                   non_normal_vars,
                                   treatment_label,
                                   control_label,
                                   registered_label,
                                   not_registered_label,
                                   row_label_sections,
                                   row_label_sections_main,
                                   SMD_elig,
                                   SMD_elig_wt) {
  # row labels and number of rows per section
  row_labels <- unlist(row_label_sections, use.names = FALSE)
  section_sizes <- lengths(row_label_sections)
  row_labels_main <- unlist(row_label_sections_main, use.names = FALSE)
  section_sizes_main <- lengths(row_label_sections_main)

  # tables and SMDs per weighting method
  tabs <- list()
  smds <- list()
  for (w_meth in w_meths) {
    if (w_meth == "unweighted") {
      weights_meth <- NULL
    } else {
      weights_meth <- baseline[[paste0("sw_", w_meth)]]
    }
  
    # create main descriptives table
    if (w_meth == "unweighted" | w_meth == "IPTW") {
      table_one <- create_baseline_table(
        data = baseline,
        id_name = id_name,
        weights = weights_meth,
        vars = listvar_main,
        categoricalVars = catvar,
        continuousVars = contvar,
        IQRVars = non_normal_vars,
        treatmentColumn = trt_var,
        treatmentLabel = paste(treatment_label, "group"),
        controlLabel = paste(control_label, "group"),
        tableCaption = paste(
          "Baseline characteristics of study patients stratified",
          " by the decision on dialysis vs. conservative management, ",
          "weighting method:",
          w_meth
        ),
        tableRowLabels = row_labels_main
      )
      section_table <- insert_section_breaks(tbl = table_one$raw_table, 
                                             section_sizes = section_sizes_main)
      tabs[[paste0("table_main_", w_meth)]] <- section_table
    
      # HD vs PD table; drop the empty conservative management level
      hd_pd_idx <- baseline$dialysis_type != "Conservative management"
      data_hd_pd <- baseline[hd_pd_idx]
      data_hd_pd[, dialysis_type := droplevels(dialysis_type)]
      weights_hd_pd <- if (is.null(weights_meth))
        NULL
      else
        weights_meth[hd_pd_idx]
    
      table_hd_pd <- create_baseline_table(
        data = data_hd_pd,
        id_name = id_name,
        weights = weights_hd_pd,
        vars = listvar,
        categoricalVars = catvar,
        continuousVars = contvar,
        IQRVars = non_normal_vars,
        treatmentColumn = "dialysis_type",
        treatmentValue = "HD",
        controlValue = "PD",
        treatmentLabel = "Hemodialysis group",
        controlLabel = "Peritoneal dialysis group",
        tableCaption = paste(
          "Baseline characteristics of HD vs PD, weighting method:",
          w_meth
        ),
        tableRowLabels = row_labels
      )
      section_table <- insert_section_breaks(tbl = table_hd_pd$raw_table, 
                                             section_sizes = section_sizes)
      tabs[[paste0("table_HD_PD_", w_meth)]] <- section_table
    
      # descriptives full eligibility, unweighted
      if (w_meth == "unweighted") {
        table_full_elig <- create_baseline_table(
          data = elig_cohort,
          id_name = id_name,
          weights = NULL,
          vars = listvar,
          categoricalVars = catvar,
          continuousVars = contvar,
          IQRVars = non_normal_vars,
          treatmentColumn = "S",
          treatmentLabel = registered_label,
          controlLabel = not_registered_label,
          tableCaption = paste("Baseline characteristics of all eligible",
                               "patients"),
          tableRowLabels = row_labels
        )$raw_table
        # SMDs computed in 04 (NA: number of participants, empty: no SMD)
        table_full_elig[, "SMD"] <- c("NA", ifelse(is.na(SMD_elig), "",
                                                   sprintf("%.3f", SMD_elig)))
        tabs$table_full_elig_unweighted <- insert_section_breaks(tbl = table_full_elig, 
                                                            section_sizes = section_sizes)
      }
    }
  
    # descriptives full eligibility, IPSW
    if (w_meth == "IPSW") {
      table_full_elig_IPSW <- create_baseline_table(
        data = elig_cohort,
        id_name = id_name,
        weights = elig_cohort$sw_IPSW,
        vars = listvar,
        categoricalVars = catvar,
        continuousVars = contvar,
        IQRVars = non_normal_vars,
        treatmentColumn = "S",
        treatmentLabel = registered_label,
        controlLabel = not_registered_label,
        tableCaption = "Baseline characteristics of all eligible patients, IPSW",
        tableRowLabels = row_labels
      )$raw_table
      # SMDs computed in 04 (NA: number of participants, empty: no SMD)
      table_full_elig_IPSW[, "SMD"] <- c("NA", ifelse(is.na(SMD_elig_wt), "",
                                                      sprintf("%.3f", SMD_elig_wt)))
      tabs$table_full_elig_IPSW <- insert_section_breaks(tbl = table_full_elig_IPSW,
                                                    section_sizes = section_sizes)
    }
  
    # create descriptive statistics table
    if (w_meth != "IPSW" & w_meth != "IPSW_IPTW") {
      table_one_full <- create_baseline_table(
        data = baseline,
        id_name = id_name,
        weights = weights_meth,
        vars = listvar,
        categoricalVars = catvar,
        continuousVars = contvar,
        IQRVars = non_normal_vars,
        treatmentColumn = trt_var,
        treatmentLabel = paste(treatment_label, "group"),
        controlLabel = paste(control_label, "group"),
        tableCaption = paste(
          "Baseline characteristics of study patients stratified by the decision",
          " on dialysis vs. conservative management, weighting method:",
          w_meth
        ),
        tableRowLabels = row_labels
      )
    
      # save table
      section_table <- insert_section_breaks(tbl = table_one_full$raw_table, 
                                             section_sizes = section_sizes)
      tabs[[paste0("table_full_", w_meth)]] <- section_table
    
      # save SMD values for love plot
      # without male (repeats female), to match love_plot_labels
      smds[[w_meth]] <- table_one_full$smd_table[names(table_one_full$smd_table) != "Male"]
    }
  }
  
  # unweighted next to weighted, in the layout of Table 1 (Table 1 and eTable 10
  # without the overall column)
  return(list(
    table_1 = format_baseline_table(before = tabs$table_main_unweighted[, -1],
                                    after = tabs$table_main_IPTW[, -1],
                                    weight_label = "IPTW",
                                    stub_header = "Treatment decision"),
    etable_2 = format_baseline_table(before = tabs$table_full_unweighted,
                                     after = tabs$table_full_IPTW,
                                     weight_label = "IPTW",
                                     stub_header = "Treatment decision"),
    etable_10 = format_baseline_table(before = tabs$table_HD_PD_unweighted[, -1],
                                      after = tabs$table_HD_PD_IPTW[, -1],
                                      weight_label = "IPTW",
                                      stub_header = "Dialysis modality"),
    etable_13 = format_baseline_table(before = tabs$table_full_elig_unweighted,
                                      after = tabs$table_full_elig_IPSW,
                                      weight_label = "IPSW",
                                      stub_header = "Treatment decision"),
    smds = smds
  ))
}

#==============================================================================#
# 3. ATE (05) ------------------------------------------------------------------
#==============================================================================#

#------------------------------------------------------------------------------#
# create_follow_up_table()
#   Median (IQR) potential follow-up time in whole months (reversed
#   Kaplan-Meier, fu_quantiles()) overall and per arm.
#------------------------------------------------------------------------------#
create_follow_up_table <- function(data) {
  fu_list <- list(
    "Overall" = data,
    "Dialysis" = data[trt == 1],
    "Conservative management" = data[trt == 0]
  )
  fu_table <- data.table(Group = names(fu_list),
                         N = sapply(fu_list, nrow),
                         round(t(sapply(fu_list, fu_quantiles))))
  fu_table[, `Median (IQR), months` := sprintf("%.0f (%.0f;%.0f)",
                                               median, p25, p75)]
  return(fu_table)
}

#------------------------------------------------------------------------------#
# build_results_table()
#   Results table of one outcome and weighting method: sample size, events,
#   risks, RD, RR, RMST, dRMST and HR with 95% CIs (columns: control,
#   treatment).
#------------------------------------------------------------------------------#
build_results_table <- function(data,
                                out_est,
                                label,
                                outcome_var,
                                trt_var,
                                control_label,
                                treatment_label,
                                w_meth,
                                unit) {
  results_df <- data.frame(Control = label, Treatment = "")
  rownames(results_df) <- "Outcome"
  colnames(results_df) <- c(control_label, treatment_label)
  
  # Header row for the weighting method
  results_df[ifelse(w_meth == "unweighted",
                    "Unweighted",
                    paste("Weighting", w_meth)), ] <- rep("", 2)
  
  # Sample size
  results_df["Sample size", ] <- c(sum(data[[trt_var]] == 0), sum(data[[trt_var]] == 1))
  
  # Number of events (unweighted)
  results_df["Events, unweighted No.", ] <- c(sum(data[[outcome_var]] == 1 &
                                              data[[trt_var]] == 0), sum(data[[outcome_var]] == 1 &
                                                                           data[[trt_var]] == 1))
  
  # Absolute risks
  results_df[paste("Risk, % (95% CI)", w_meth), ] <- c(
    fmt_ci(
      estimate = out_est$R0 * 100,
      lower = out_est$R0_lower * 100,
      upper = out_est$R0_upper * 100
    ),
    fmt_ci(
      estimate = out_est$R1 * 100,
      lower = out_est$R1_lower * 100,
      upper = out_est$R1_upper * 100
    )
  )
  
  # Risk difference
  results_df[paste("Risk difference, pp (95% CI)", w_meth), ] <- c(
    "Reference",
    fmt_ci(
      estimate = out_est$RD * 100,
      lower = out_est$RD_lower * 100,
      upper = out_est$RD_upper * 100
    )
  )
  
  # Risk ratio
  results_df[paste("Risk ratio (95% CI)", w_meth), ] <- c(
    "Reference",
    fmt_ci(
      estimate = out_est$RR,
      lower = out_est$RR_lower,
      upper = out_est$RR_upper,
      digits = 2
    )
  )
  
  # RMST
  results_df[paste0("RMST, ", unit, " (95% CI) ", w_meth), ] <- c(
    fmt_ci(
      estimate = out_est$RMST0,
      lower = out_est$RMST0_lower,
      upper = out_est$RMST0_upper
    ),
    fmt_ci(
      estimate = out_est$RMST1,
      lower = out_est$RMST1_lower,
      upper = out_est$RMST1_upper
    )
  )
  
  # RMST difference
  results_df[paste0("\u0394RMST, ", unit, " (95% CI) ", w_meth), ] <- c(
    "Reference",
    fmt_ci(
      estimate = out_est$dRMST,
      lower = out_est$dRMST_lower,
      upper = out_est$dRMST_upper
    )
  )
  
  # Hazard ratio
  results_df[paste("HR (95% CI)", w_meth), ] <- c(
    "Reference",
    fmt_ci(
      estimate = out_est$HR,
      lower = out_est$HR_lower,
      upper = out_est$HR_upper,
      digits = 2
    )
  )
  
  return(results_df)
}

#==============================================================================#
# 4. Home time (07) ------------------------------------------------------------
#==============================================================================#

#------------------------------------------------------------------------------#
# build_home_time_table_dt()
#   Home-time table (months): a block per adjustment level, rows at home /
#   in-center with their split, filled for dialysis only (few CM patients start
#   dialysis; stated in the footnote). n_dt: data.table(trt, N) for the column
#   headers.
#------------------------------------------------------------------------------#
build_home_time_table_dt <- function(estimate_ci_months_dt,
                                     n_dt,
                                     horizon_months = 24,
                                     digits = 1) {
  dt <- copy(estimate_ci_months_dt)
  dt[, formatted := fmt_ci(
    estimate = estimate,
    lower = lower,
    upper = upper,
    digits = digits
  )]
  
  # row layout: label, state, and whether the row is only filled for the
  # dialysis column
  rows <- data.table(
    label = c(
      "At home",
      "   Without dialysis",
      "   On dialysis",
      "In-center",
      "   Hospitalized",
      "   Dialysis sessions"
    ),
    state = c(
      "Time at home",
      "Home without dialysis",
      "Home on dialysis",
      "In-center",
      "In-center hospitalized",
      "In-center dialysis"
    ),
    dialysis_only = c(FALSE, TRUE, TRUE, FALSE, TRUE, TRUE)
  )
  
  # column headers with the group sizes
  n_fmt <- function(code)
    return(formatC(n_dt[trt == code, N], format = "d", big.mark = ","))
  col_names <- c(
    first = paste0("Mean months over ", horizon_months, " months"),
    `1`   = paste0("Dialysis (N=", n_fmt(code = "1"), ")"),
    `0`   = paste0("Conservative management (N=", n_fmt(code = "0"), ")"),
    diff  = "Dialysis vs conservative management"
  )
  
  adjustments <- c(
    "Unadjusted",
    "Adjusted for confounding only",
    "Adjusted for censoring only",
    "Adjusted for confounding and censoring"
  )
  
  return(rbindlist(lapply(adjustments, function(adj) {
    body <- rbindlist(lapply(seq_len(nrow(rows)), function(i) {
      cells <- vapply(c("0", "1", "diff"), function(g) {
        if (rows$dialysis_only[i] && g != "1")
          return(NA_character_)
        out <- dt[adjustment == adj &
                    trt == g & state == rows$state[i], formatted]
        if (length(out) == 0)
          return(NA_character_)
        else
          return(out)
      }, character(1))
      return(data.table(
        first = rows$label[i],
        `1` = cells[["1"]],
        `0` = cells[["0"]],
        diff = cells[["diff"]]
      ))
    }))
    # adjustment level as a header row above its block
    return(rbind(
      data.table(
        first = adj,
        `1` = NA_character_,
        `0` = NA_character_,
        diff = NA_character_
      ),
      body
    ))
  }))[, setNames(.SD, col_names[names(.SD)])])
}

#------------------------------------------------------------------------------#
# create_table_2()
#   Table 2 as in the proof (columns dialysis / CM / difference), from the parts
#   saved by 05 ("ATE": n, events, IPTW mortality and RMST), 06
#   ("time_to_dialysis": time alive with / without dialysis) and 07
#   ("home_time").
#------------------------------------------------------------------------------#
create_table_2 <- function(main_parts, horizon_yrs) {
  ate <- main_parts$ATE$est
  ttd <- main_parts$time_to_dialysis
  ht  <- main_parts$home_time

  # estimate with 95% CI as text, e.g. "12.3 (11.0 to 13.5)"
  # time to dialysis: one per state
  ttd_ci <- setNames(
    fmt_ci(
      estimate = ttd$estimate,
      lower = ttd$lower,
      upper = ttd$upper,
      digits = 1,
      sep = " to "
    ),
    ttd$state
  )
  # home time: one per state and arm ("1" dialysis, "0" CM, "diff" difference)
  ht_ci <- setNames(
    fmt_ci(
      estimate = ht$estimate,
      lower = ht$lower,
      upper = ht$upper,
      digits = 1,
      sep = " to "
    ),
    paste(ht$state, ht$trt)
  )

  # one row per outcome measure: label, dialysis, CM, difference
  # ("" for header rows, "NA" where the cell is not reported)
  table_2 <- rbind(
    c(
      "Events, unweighted No.",
      main_parts$ATE$events[["1"]],
      main_parts$ATE$events[["0"]],
      "NA"
    ),
    c(paste0("Mortality at ", horizon_yrs, " y"), "", "", ""),
    c(
      "Risk, % (difference, pp)",
      fmt_ci(
        estimate = 100 * ate$R1,
        lower = 100 * ate$R1_lower,
        upper = 100 * ate$R1_upper,
        digits = 1,
        sep = " to "
      ),
      fmt_ci(
        estimate = 100 * ate$R0,
        lower = 100 * ate$R0_lower,
        upper = 100 * ate$R0_upper,
        digits = 1,
        sep = " to "
      ),
      fmt_ci(
        estimate = 100 * ate$RD,
        lower = 100 * ate$RD_lower,
        upper = 100 * ate$RD_upper,
        digits = 1,
        sep = " to "
      )
    ),
    c(
      "Risk ratio",
      "NA",
      "NA",
      fmt_ci(
        estimate = ate$RR,
        lower = ate$RR_lower,
        upper = ate$RR_upper,
        digits = 2,
        sep = " to "
      )
    ),
    c(
      "Hazard ratio",
      "NA",
      "NA",
      fmt_ci(
        estimate = ate$HR,
        lower = ate$HR_lower,
        upper = ate$HR_upper,
        digits = 2,
        sep = " to "
      )
    ),
    c(
      paste0("Time spent over ", horizon_yrs * 12, " mo, mean (95% CI), mo"),
      "",
      "",
      ""
    ),
    c(
      "Alive (RMST)",
      fmt_ci(
        estimate = ate$RMST1,
        lower = ate$RMST1_lower,
        upper = ate$RMST1_upper,
        digits = 1,
        sep = " to "
      ),
      fmt_ci(
        estimate = ate$RMST0,
        lower = ate$RMST0_lower,
        upper = ate$RMST0_upper,
        digits = 1,
        sep = " to "
      ),
      fmt_ci(
        estimate = ate$dRMST,
        lower = ate$dRMST_lower,
        upper = ate$dRMST_upper,
        digits = 1,
        sep = " to "
      )
    ),
    c("   Without dialysis", ttd_ci[["Without dialysis"]], "NA", "NA"),
    c("   With dialysis", ttd_ci[["With dialysis"]], "NA", "NA"),
    c("At home (RMST)", ht_ci[["Time at home 1"]], ht_ci[["Time at home 0"]], 
      ht_ci[["Time at home diff"]]),
    c("   Without dialysis", ht_ci[["Home without dialysis 1"]], "NA", "NA"),
    c("   With dialysis", ht_ci[["Home on dialysis 1"]], "NA", "NA"),
    c("In hospital or dialysis center (RMST)", ht_ci[["In-center 1"]], 
      ht_ci[["In-center 0"]], ht_ci[["In-center diff"]]),
    c("   Hospitalized", ht_ci[["In-center hospitalized 1"]], "NA", "NA"),
    c("   Dialysis sessions", ht_ci[["In-center dialysis 1"]], "NA", "NA")
  )
  table_2 <- as.data.frame(table_2, stringsAsFactors = FALSE)
  colnames(table_2) <- c(
    "Outcome measure",
    paste0("Dialysis (n = ", main_parts$ATE$n[["1"]], ")"),
    paste0("Conservative management (n = ", main_parts$ATE$n[["0"]], ")"),
    "Dialysis vs conservative management"
  )
  rownames(table_2) <- NULL
  
  return(table_2)
}

#==============================================================================#
# 5. Continuous HTE (08) -------------------------------------------------------
#==============================================================================#

#------------------------------------------------------------------------------#
# risk_model_table()
#   Table of a Cox model: coefficients and HRs with 95% CI and Wald statistics,
#   plus the (centered) baseline cumulative hazard at the horizon.
#   Returns: list with h0, coef, centers (covariate means) and risk_model_table.
#------------------------------------------------------------------------------#
risk_model_table <- function(model_cox,
                             predictor_labels,
                             horizon,
                             digits = 3) {
  ## Model terms ---------------------------------------------------------------
  model_terms <- broom::tidy(model_cox) |> dplyr::pull(term)
  
  ## Coefficient and HR table --------------------------------------------------
  predictor_rows <- dplyr::left_join(
    broom::tidy(model_cox, exponentiate = FALSE, conf.int = TRUE),
    broom::tidy(model_cox, exponentiate = TRUE, conf.int = TRUE),
    by     = "term",
    suffix = c("_log", "_hr")
  ) |>
    dplyr::mutate(
      Predictor = predictor_labels,
      coef_CI   = fmt_ci(
        estimate = estimate_log,
        lower = conf.low_log,
        upper = conf.high_log,
        digits = digits
      ),
      HR_CI     = fmt_ci(
        estimate = estimate_hr,
        lower = conf.low_hr,
        upper = conf.high_hr,
        digits = digits
      ),
      Wald      = fmt(x = statistic_log^2)  # z² = Wald chi-square (1 df)
    ) |>
    dplyr::select(Predictor, coef_CI, HR_CI, Wald)
  
  ## Baseline hazard at horizon ------------------------------------------------
  # centered, to match predict() of coxph and rms::cph; value at the last event
  # time <= horizon
  bh <- survival::basehaz(model_cox, centered = TRUE)
  h0 <- bh$hazard[max(which(bh$time <= horizon))]
  
  baseline_row <- data.frame(
    Predictor = paste0("Baseline cumulative hazard at ", horizon, " days"),
    coef_CI   = sprintf("%.*f", digits, h0),
    HR_CI     = "",
    Wald      = ""
  )
  
  risk_model_table <- rbind(baseline_row, predictor_rows)
  
  return(
    list(
      h0 = h0,
      coef = coefficients(model_cox),
      centers = model_cox$means,
      risk_model_table = risk_model_table
    )
  )
}

#------------------------------------------------------------------------------#
# create_etable_4()
#   eTable 4: the risk model and the ITE models for age and for the linear
#   predictor, each under a header row.
#------------------------------------------------------------------------------#
create_etable_4 <- function(table_risk, ITE_model_age, ITE_model_lp) {
  return(rbind(
    c("Risk model", "", "", ""),
    table_risk$risk_model_table,
    c("ITE model for age", "", "", ""),
    ITE_model_age$risk_model_table,
    c("ITE model for linear predictor", "", "", ""),
    ITE_model_lp$risk_model_table
  ))
}

#------------------------------------------------------------------------------#
# create_hte_table_block()
#   One block of eTable 7 (age) or 9 (predicted risk) for one analysis: a
#   header row (subgroup, interaction p-value) and per value of the effect
#   modifier the estimate and 95% CI of every measure (in the order of
#   estimates_list: RD, dRMST, RR, HR). Age: every round-number age; predicted
#   risk: in 5% steps, the grid point closest to each step.
#------------------------------------------------------------------------------#
create_hte_table_block <- function(estimates_list, effect_modifier, nr_analysis, p_val) {
  for (measure in names(estimates_list)) {
    estimates_df <- estimates_list[[measure]]
    if (effect_modifier == "age") {
      # every round-number age already evaluated (min to max: seq(65,95,1))
      sel_rows <- order(estimates_df$effect_modifier_range)
      modifier_values <- estimates_df[sel_rows, "effect_modifier_range"]
    } else if (effect_modifier == "sex") {
      sel_rows <- c(
        which(estimates_df$effect_modifier_range == 1),
        which(estimates_df$effect_modifier_range == 2)
      )
      modifier_values <- estimates_df[sel_rows, "effect_modifier_range"]
    } else if (effect_modifier == "pred_risk") {
      # table rows in 5% steps: for each step the grid point (even in the
      # linear predictor, not in probability) closest to it; steps without one
      # are skipped
      pred_risk_step_pct <- 5
      pred_risk_pct <- round(estimates_df$effect_modifier_range * 100 /
                               pred_risk_step_pct) * pred_risk_step_pct
      sel_rows <- sapply(sort(unique(pred_risk_pct)), function(target) {
        candidates <- which(pred_risk_pct == target)
        return(candidates[which.min(abs(estimates_df$effect_modifier_range[candidates] - target / 100))])
      })
      modifier_values <- paste0(pred_risk_pct[sel_rows], "%")
    }
    est_fmt <- sprintf(ifelse(measure == "RR" |
                                measure == "HR", "%.2f", "%.1f"),
                       estimates_df[sel_rows, measure])
    ci_fmt <- paste0(
      "(",
      sprintf(
        ifelse(measure == "RR" | measure == "HR", "%.2f", "%.1f"),
        estimates_df[sel_rows, paste0(measure, "_lower")]
      ),
      ", ",
      sprintf(
        ifelse(measure == "RR" | measure == "HR", "%.2f", "%.1f"),
        estimates_df[sel_rows, paste0(measure, "_upper")]
      ),
      ")"
    )
    
    if (measure == "RD") {
      HTE_rows <- cbind(modifier_values, est_fmt, ci_fmt)
    } else{
      HTE_rows <- cbind(HTE_rows, est_fmt, ci_fmt)
    }
  }
  
  # subgroup label row with the interaction p-value of the whole block
  n_cols <- ncol(HTE_rows)
  subgroup_label <- if (nr_analysis == 1)
    "Full cohort"
  else
    "Davies comorbidity score >=2 subgroup"
  header_row <- matrix(c(subgroup_label, 
                         rep("", n_cols - 1), p_val), 
                       nrow = 1)
  data_rows <- cbind(HTE_rows, rep("", nrow(HTE_rows)))
  return(rbind(header_row, data_rows))
}

#------------------------------------------------------------------------------#
# create_hte_table()
#   eTable 7 or 9: the blocks of create_hte_table_block() (full cohort, Davies
#   >= 2) below each other, with the column names.
#------------------------------------------------------------------------------#
create_hte_table <- function(blocks, modifier_label) {
  HTE_table <- data.frame()
  for (block in blocks) {
    HTE_table <- rbind(HTE_table, block)
  }
  colnames(HTE_table) <- c(modifier_label,
                           "RD",
                           "95% CI",
                           "dRMST",
                           "95% CI",
                           "RR",
                           "95% CI",
                           "HR",
                           "95% CI",
                           "p-value")
  return(HTE_table)
}

#==============================================================================#
# 6. Worked example (09) -------------------------------------------------------
#==============================================================================#

#------------------------------------------------------------------------------#
# lp_formula()
#   Text of a linear predictor: the terms coef * (x - center), joined by " + ".
#------------------------------------------------------------------------------#
lp_formula <- function(coef, x, centers) {
  return(paste0(
    round(coef, 3),
    " * (",
    round(as.numeric(x), 3),
    " - ",
    round(centers, 3),
    ")",
    collapse = " + "
  ))
}

#------------------------------------------------------------------------------#
# create_example_patient_table()
#   Worked example of eMethods 3 (09), one row per step: the patient's values,
#   the linear predictors (as formula and value), the predicted risks under the
#   risk model and under dialysis / CC, the RD, RMSTs and HR. patient: one row
#   of baseline.
#------------------------------------------------------------------------------#
create_example_patient_table <- function(patient,
                                          coef_risk,
                                          patient_risk,
                                          centers_risk,
                                          manual_lp_risk,
                                          h0_risk,
                                          manual_prob_risk,
                                          coef_ITE,
                                          patient_ITE,
                                          centers_ITE,
                                          manual_lp_ITE,
                                          h0_ITE,
                                          manual_prob_ITE,
                                          patient_ITE_counterfactual,
                                          manual_lp_ITE_counterfactual,
                                          manual_prob_ITE_counterfactual,
                                          RD,
                                          rmst_dialysis,
                                          rmst_cm,
                                          HR) {
  return(data.frame(
    Item = c(
      "Age, years",
      "eGFR, ml/min/1.73m2",
      "Albumin, g/dL",
      "CRP, mg/L",
      "Log(CRP+1)",
      "Linear predictor of risk",
      "Linear predictor of risk, value",
      "Risk probability",
      "Risk probability, value",
      "Linear predictor under dialysis",
      "Linear predictor under dialysis, value",
      "Risk probability - dialysis",
      "Risk probability - dialysis, value",
      "Linear predictor under CC",
      "Linear predictor under CC, value",
      "Risk probability - CC",
      "Risk probability - CC, value",
      "Risk difference",
      "RMST under dialysis, months",
      "RMST under CC, months",
      "Difference in RMST, months",
      "Hazard ratio",
      "Hazard ratio, value"
    ),
    Value = c(
      patient[["age"]],
      round(patient[["egfr2021"]], 2),
      patient[["albumin"]],
      patient[["crp"]],
      round(patient[["log_crp"]], 3),
      lp_formula(coef = coef_risk, x = patient_risk, centers = centers_risk),
      round(manual_lp_risk, 3),
      paste0(
        "1-exp(-",
        round(h0_risk, 3),
        " * exp(",
        round(manual_lp_risk, 3),
        "))"
      ),
      round(manual_prob_risk, 3),
      lp_formula(coef = coef_ITE, x = patient_ITE, centers = centers_ITE),
      round(manual_lp_ITE, 3),
      paste0(
        "1-exp(-",
        round(h0_ITE, 3),
        " * exp(",
        round(manual_lp_ITE, 3),
        "))"
      ),
      round(manual_prob_ITE, 3),
      lp_formula(coef = coef_ITE, x = patient_ITE_counterfactual, centers = centers_ITE),
      round(manual_lp_ITE_counterfactual, 3),
      paste0(
        "1-exp(-",
        round(h0_ITE, 3),
        " * exp(",
        round(manual_lp_ITE_counterfactual, 3),
        "))"
      ),
      round(manual_prob_ITE_counterfactual, 3),
      round(RD, 3),
      round(rmst_dialysis, 1),
      round(rmst_cm, 1),
      round(rmst_dialysis - rmst_cm, 1),
      paste0(
        "exp(",
        round(manual_lp_ITE, 3),
        " - ",
        round(manual_lp_ITE_counterfactual, 3),
        ")"
      ),
      round(HR, 2)
    )
  )
  )
}

#==============================================================================#
# 7. Unmeasured confounding (11) -----------------------------------------------
#==============================================================================#

#------------------------------------------------------------------------------#
# create_confounding_example_table()
#   One table with the example below the table (P_C1 needed for RR_CD = 3 and
#   P_C0 = 60) and, below it, the RR_CD needed to explain the observed RR away
#   for combinations of P_C0 and P_C1 (examples in the text). Column Example
#   says which example a row belongs to. A negative RR_CD means that no
#   confounder can explain the observed RR away for that P_C0 and P_C1.
#------------------------------------------------------------------------------#
create_confounding_example_table <- function(rr_confounded, rr_unconfounded) {
  ## Example below the table -----------------------------------------------------
  RR_CD <- 3
  P_C0 <- 60
  P_C1 <- (rr_confounded / rr_unconfounded * (P_C0 / 100 * (RR_CD - 1) + 1) -
             1) / (RR_CD - 1)
  P_C1 <- round(P_C1 * 100, 1)
  example_table <- data.frame(Example = "Below the table",
                              P_C0 = P_C0,
                              P_C1 = P_C1,
                              gap = P_C0 - P_C1,
                              P_C0_C1 = P_C1 / P_C0,
                              RR_CD = RR_CD)

  ## Examples in the text --------------------------------------------------------
  # RR_CD needed to explain the observed RR away, for combinations of P_C0 and
  # P_C1
  P_C0 <- rep(c(40, 60, 80), 4)
  P_C1 <- c(0, 20, 40, 10, 30, 50, 20, 40, 60, 30, 50, 70)
  gap <- P_C0 - P_C1
  P_C0_C1 <- P_C1 / P_C0
  rr_ratio <- rr_confounded / rr_unconfounded
  RR_CD <- 1 + (1 - rr_ratio) / (rr_ratio * P_C0 / 100 - P_C1 / 100)
  text_examples <- data.frame(Example = "In the text", P_C0, P_C1, gap, P_C0_C1, RR_CD)
  
  return(rbind(example_table, text_examples))
}

#==============================================================================#
# 8. Positivity (12) -----------------------------------------------------------
#==============================================================================#

#------------------------------------------------------------------------------#
# write_statistics_text()
#   Writes Main/Statistics_text.xlsx, the numbers in the text that are not in a
#   table, from the parts of 04, 06, 07 and 12 (called at the end of 12). One
#   row per number in the order of the manuscript (third proof) and then the
#   supplement, with its location, the proof sentence it is in, and the value
#   rounded as in the manuscript; saved numbers that are not in the manuscript
#   come last.
#------------------------------------------------------------------------------#
write_statistics_text <- function() {
  src <- c(
    stats_descriptives = "04 Descriptives",
    stats_time_to_dialysis = "06 Time to dialysis",
    stats_home_time = "07 Home time",
    stats_positivity = "12 Positivity"
  )
  main_parts <- load_main_parts()
  stats <- do.call(rbind, lapply(names(src), function(p) {
    return(cbind(source = src[[p]], main_parts[[p]]))
  }))

  ## Numbers in the text that are sums of two saved numbers --------------------
  n_decision <- "# patients with a recorded treatment decision"
  n_transplant <- "Number of transplantations in 2 years after decision (both groups)"
  sum_of <- function(a, b) {
    return(sum(stats$estimate[match(c(a, b), stats$names)]))
  }
  stats <- rbind(stats, data.frame(
    source = "04 Descriptives",
    names = c(n_decision, n_transplant),
    estimate = c(
      sum_of("# patients choosing dialysis",
             "# patients choosing conservative management"),
      sum_of("Number of transplantations in 2 years after dialysis decision:",
             "Number of transplantations in 2 years after CM decision:")
    ),
    lower = NA_real_,
    upper = NA_real_
  ))

  ## Numbers in the order of the manuscript ------------------------------------
  # location, sentence in the third proof (with the old numbers), statistic and
  # format: n (count), "n," (count with thousands separator), %0 and %1 (percent
  # with 0 or 1 decimal), "%0 CI" (with 95% CI as in the main text), mo1 and
  # "mo1 CI" (months, with 95% CI as in the supplement), yr1 (years) and 2 (2
  # decimals)
  spec <- matrix(byrow = TRUE, ncol = 4, c(
    "Abstract, Results", "The analyses included 3257 participants",
    n_decision, "n",
    "Abstract, Results", "of whom 2233 (...) chose dialysis",
    "# patients choosing dialysis", "n",
    "Abstract, Results", "and 1024 (...) chose conservative management",
    "# patients choosing conservative management", "n",
    "Key Points, Findings", "This comparative effectiveness study including 3257 patients",
    n_decision, "n",
    "Methods, Target Trial Emulation (p. E3)", "Of 12080 individuals meeting eligibility criteria for the target trial",
    "# eligible individuals", "n",
    "Methods, Target Trial Emulation (p. E3)", "treatment decisions were available for 3257",
    n_decision, "n",
    "Methods, Sensitivity Analyses (p. E3)", "did not have a recorded treatment decision (73%)",
    "% eligible individuals without a recorded treatment decision", "%0",
    "Results, paragraph 1 (p. E4)", "Of the 3257 patients with a recorded treatment decision",
    n_decision, "n",
    "Results, paragraph 1 (p. E4)", "2233 chose dialysis",
    "# patients choosing dialysis", "n",
    "Results, paragraph 1 (p. E4)", "and 1024 chose conservative management",
    "# patients choosing conservative management", "n",
    "Results, paragraph 2 (p. E4)", "Of the 2233 patients choosing dialysis",
    "# patients choosing dialysis", "n",
    "Results, paragraph 2 (p. E4)", "52 (2.3%) registered a change of decision to conservative management",
    "# treatment switches for dialysis", "n",
    "Results, paragraph 2 (p. E4)", "52 (2.3%) registered a change of decision to conservative management",
    "% treatment switches for dialysis", "%1",
    "Results, paragraph 2 (p. E4)", "330 (14.8%) died within 2 years without starting dialysis",
    "# patients that chose dialysis but died before starting dialysis within 2 years", "n",
    "Results, paragraph 2 (p. E4)", "330 (14.8%) died within 2 years without starting dialysis",
    "% patients that chose dialysis but died before starting dialysis within 2 years", "%1",
    "Results, paragraph 2 (p. E4)", "Of the 1024 patients choosing conservative management",
    "# patients choosing conservative management", "n",
    "Results, paragraph 2 (p. E4)", "9 (0.9%) registered a change of decision to dialysis",
    "# treatment switches for conservative management", "n",
    "Results, paragraph 2 (p. E4)", "9 (0.9%) registered a change of decision to dialysis",
    "% treatment switches for conservative management", "%1",
    "Results, paragraph 2 (p. E4)", "27 (2.6%) started dialysis within 2 years",
    "# patients that chose CM starting dialysis within 2 years", "n",
    "Results, paragraph 2 (p. E4)", "27 (2.6%) started dialysis within 2 years",
    "% patients that chose CM starting dialysis within 2 years", "%1",
    "Results, paragraph 2 (p. E4)", "656 (64.1%) died without starting dialysis",
    "# patients that chose CM who died before starting dialysis within 2 years", "n",
    "Results, paragraph 2 (p. E4)", "656 (64.1%) died without starting dialysis",
    "% patients that chose CM who died before starting dialysis within 2 years", "%1",
    "Results, paragraph 2 (p. E4)", "1298 started dialysis within 2 years",
    "# patients that chose dialysis starting dialysis within 2 years", "n",
    "Results, paragraph 2 (p. E4)", "473 [36.4%] started peritoneal dialysis",
    "# patients that chose dialysis starting dialysis within 2 years, first modality PD", "n",
    "Results, paragraph 2 (p. E4)", "473 [36.4%] started peritoneal dialysis",
    "% of those starting dialysis, first modality PD", "%1",
    "Results, paragraph 2 (p. E4)", "and 825 [63.6%], hemodialysis",
    "# patients that chose dialysis starting dialysis within 2 years, first modality HD", "n",
    "Results, paragraph 2 (p. E4)", "and 825 [63.6%], hemodialysis",
    "% of those starting dialysis, first modality HD", "%1",
    "Results, paragraph 2 (p. E4)", "362 within the first 3 months",
    "# patients that chose dialysis starting dialysis within 3 months", "n",
    "Results, paragraph 2 (p. E4)", "287 between months 3 and 6",
    "# patients that chose dialysis starting dialysis between 3-6 months", "n",
    "Results, paragraph 2 (p. E4)", "and 345 between months 6 and 12",
    "# patients that chose dialysis starting dialysis between 6-12 months", "n",
    "Results, paragraph 2 (p. E4)", "the remaining 304 initiated between months 12 to 24",
    "# patients that chose dialysis starting dialysis between 12-24 months", "n",
    "Results, paragraph 2 (p. E4)", "Eight (0.4%) patients who initially chose dialysis underwent kidney transplant",
    "Number of transplantations in 2 years after dialysis decision:", "n",
    "Results, paragraph 2 (p. E4)", "Eight (0.4%) patients who initially chose dialysis underwent kidney transplant",
    "% transplantations in 2 years after dialysis decision:", "%1",
    "Results, paragraph 2 (p. E4)", "whereas none in the conservative management group did",
    "Number of transplantations in 2 years after CM decision:", "n",
    "Results, paragraph 2 (p. E4)", "24% (95% CI, 21%-27%) were alive and had not yet started dialysis after 2 years",
    "% of patients choosing dialysis alive without dialysis at 2 years", "%0 CI",
    "Results, Main Analysis, paragraph 2 (p. E4)", "due to dialysis rather than to hospitalization (2.0 months [72%] vs 0.8 months [28%])",
    "Months of in-center time in the dialysis arm: dialysis", "mo1",
    "Results, Main Analysis, paragraph 2 (p. E4)", "due to dialysis rather than to hospitalization (2.0 months [72%] vs 0.8 months [28%])",
    "% of in-center time in the dialysis arm: dialysis", "%0",
    "Results, Main Analysis, paragraph 2 (p. E4)", "due to dialysis rather than to hospitalization (2.0 months [72%] vs 0.8 months [28%])",
    "Months of in-center time in the dialysis arm: hospitalized", "mo1",
    "Results, Main Analysis, paragraph 2 (p. E4)", "due to dialysis rather than to hospitalization (2.0 months [72%] vs 0.8 months [28%])",
    "% of in-center time in the dialysis arm: hospitalized", "%0",
    "Results, Sensitivity Analyses (p. E4)", "2-year risk differences ranging from -18.5% to -26.6%",
    "Positivity analyses: largest risk difference (pp)", "%1",
    "Results, Sensitivity Analyses (p. E4)", "2-year risk differences ranging from -18.5% to -26.6%",
    "Positivity analyses: smallest risk difference (pp)", "%1",
    "Results, Sensitivity Analyses (p. E4)", "HRs ranging from 0.47 to 0.58",
    "Positivity analyses: smallest HR", "2",
    "Results, Sensitivity Analyses (p. E4)", "HRs ranging from 0.47 to 0.58",
    "Positivity analyses: largest HR", "2",
    "Discussion, paragraph 2 (p. E6)", "(330 of 2233 [15%] in our cohort)",
    "# patients that chose dialysis but died before starting dialysis within 2 years", "n",
    "Discussion, paragraph 2 (p. E6)", "(330 of 2233 [15%] in our cohort)",
    "# patients choosing dialysis", "n",
    "Discussion, paragraph 2 (p. E6)", "(330 of 2233 [15%] in our cohort)",
    "% patients that chose dialysis but died before starting dialysis within 2 years", "%0",
    "Discussion, paragraph 2 (p. E6)", "(0.9% switched from conservative management to dialysis, 2.3% the reverse)",
    "% treatment switches for conservative management", "%1",
    "Discussion, paragraph 2 (p. E6)", "(0.9% switched from conservative management to dialysis, 2.3% the reverse)",
    "% treatment switches for dialysis", "%1",
    "Discussion, Strengths and Limitations, paragraph 2 (p. E6)", "only 8 patients received a transplant during follow-up",
    n_transplant, "n",
    "Supplement, eMethods 2", "Patients who underwent a kidney transplant after the treatment decision (N=7)",
    n_transplant, "n",
    "Supplement, eMethods 2 (results)", "Of the in-center time, 0.8 months (95% CI 0.7 to 0.9) were spent in hospital",
    "Months of in-center time in the dialysis arm: hospitalized", "mo1 CI",
    "Supplement, eMethods 2 (results)", "and 2.1 months (95% CI 1.9 to 2.3) in dialysis sessions and PD training and visits",
    "Months of in-center time in the dialysis arm: dialysis", "mo1 CI",
    "Supplement, eMethods 3", "our main dataset (N=3,380) of patients with a registered treatment decision",
    n_decision, "n,",
    "Supplement, eDiscussion 1", "which applied to 333 of 2,359 patients (14%) in our cohort",
    "# patients that chose dialysis but died before starting dialysis within 2 years", "n",
    "Supplement, eDiscussion 1", "which applied to 333 of 2,359 patients (14%) in our cohort",
    "# patients choosing dialysis", "n,",
    "Supplement, eDiscussion 1", "which applied to 333 of 2,359 patients (14%) in our cohort",
    "% patients that chose dialysis but died before starting dialysis within 2 years", "%0",
    "Supplement, eDiscussion 1", "only 0.9% of patients who explicitly chose conservative management switched their decision to dialysis",
    "% treatment switches for conservative management", "%1",
    "Supplement, eDiscussion 1", "and 2.2% of those choosing dialysis switched to conservative management",
    "% treatment switches for dialysis", "%1",
    "Supplement, eDiscussion 1", "4.9 of their 7.2 months alive on dialysis (67%) at home",
    "eDiscussion: % of days alive after dialysis start spent at home", "%0",
    "Supplement, eDiscussion 1", "and 2.1 months (28%) in dialysis sessions and PD training and visits",
    "eDiscussion: % of days alive after dialysis start spent in dialysis sessions", "%0",
    "Supplement, eFigure 6 title", "up to the maximum observed time to initiation (7.7 years)",
    "Maximum time until dialysis", "yr1",
    "Supplement, eFigure 6 legend", "were excluded from this plot (N=777)",
    "eFigure 6: # patients that chose dialysis never starting dialysis (full follow-up)", "n",
    "Supplement, eFigure 6 legend", "559 died before dialysis initiation (competing event)",
    "eFigure 6: # patients that chose dialysis who died before starting dialysis (full follow-up)", "n"
  ))
  manuscript <- data.frame(location = spec[, 1],
                           text = spec[, 2],
                           names = spec[, 3],
                           format = spec[, 4])

  ## Saved numbers that are not in the manuscript (last) -----------------------
  extra <- setdiff(stats$names, manuscript$names)
  extra_est <- stats$estimate[match(extra, stats$names)]
  manuscript <- rbind(manuscript, data.frame(
    location = rep("Not in the manuscript or supplement", length(extra)),
    text = rep("", length(extra)),
    names = extra,
    format = ifelse(startsWith(extra, "%"), "%1",
                    ifelse(extra_est == round(extra_est), "n", "2"))
  ))
  rows <- match(manuscript$names, stats$names)
  manuscript$estimate <- stats$estimate[rows]
  manuscript$lower <- stats$lower[rows]
  manuscript$upper <- stats$upper[rows]
  manuscript$source <- stats$source[rows]

  ## Values rounded as in the manuscript ---------------------------------------
  # number with <digits> decimals and a true minus sign, as in the proof
  fmt <- function(x, digits, big_mark = "") {
    return(sub("^-", "−",
               formatC(x, format = "f", digits = digits, big.mark = big_mark)))
  }
  manuscript$value <- vapply(seq_len(nrow(manuscript)), function(i) {
    x <- c(manuscript$estimate[i], manuscript$lower[i], manuscript$upper[i])
    return(switch(
      manuscript$format[i],
      "n" = fmt(x[1], 0),
      "n," = fmt(x[1], 0, ","),
      "%0" = paste0(fmt(x[1], 0), "%"),
      "%1" = paste0(fmt(x[1], 1), "%"),
      "%0 CI" = paste0(fmt(x[1], 0), "% (95% CI, ", fmt(x[2], 0), "%-",
                       fmt(x[3], 0), "%)"),
      "mo1" = paste0(fmt(x[1], 1), " months"),
      "mo1 CI" = paste0(fmt(x[1], 1), " months (95% CI ", fmt(x[2], 1),
                        " to ", fmt(x[3], 1), ")"),
      "yr1" = paste0(fmt(x[1], 1), " years"),
      "2" = fmt(x[1], 2)
    ))
  }, character(1))

  stats_text <- data.frame(
    "Nr" = seq_len(nrow(manuscript)),
    "Location" = manuscript$location,
    "Sentence in the third proof (old numbers)" = manuscript$text,
    "Statistic" = manuscript$names,
    "Value as in the manuscript" = manuscript$value,
    "Estimate" = manuscript$estimate,
    "Lower 95% CI" = manuscript$lower,
    "Upper 95% CI" = manuscript$upper,
    "Source" = manuscript$source,
    check.names = FALSE
  )
  return(openxlsx::write.xlsx(
    stats_text,
    rowNames = FALSE,
    firstRow = TRUE,
    headerStyle = openxlsx::createStyle(textDecoration = "bold"),
    colWidths = c(5, 45, 80, 70, 28, 12, 12, 12, 20),
    file = paste0(results_path, "Main/Statistics_text.xlsx")
  ))
}
