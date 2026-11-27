################################################################################
### Decision for dialysis versus conservative management
### PART 4 - Descriptive statistics
################################################################################

# set-up
rm(list = ls(all.names = TRUE))
knitr::opts_knit$set(root.dir = "P:/SCREAM2/SCREAM2_Research/Carolien Maas/")
set.seed(1)
setwd(
  "P:/SCREAM2/SCREAM2_Research/Carolien Maas/Project Dialysis versus Conservative Management/"
)
results_path <- "P:/SCREAM2/SCREAM2_Research/Carolien Maas/Project Dialysis versus Conservative Management/Results/"

# load libraries
library(patchwork) # combine figures
library(data.table)

# load functions
source("Code/utils/plots.R")
source("Code/utils/tables.R")
source("Code/utils/data_manipulation.R")

# load data
load("Data/cohort_with_weights.Rdata")
load("Data/merged_ckd.Rdata")

# set time horizon
horizon <- 2 * 365

################################################################################
### Histogram for time until dialysis ##########################################
################################################################################
id_name <- "LOPNR"
dia_dt <- merged_ckd[!is.na(krt_startdate) &
                       !is.na(krt_modality) &
                       krt_modality != "TX", c(id_name, "krt_startdate", "krt_modality"), with = FALSE][, unique(.SD)]

# merge with cohort
time_to_dia_dt <- merge(baseline, dia_dt, by = id_name, all.x = TRUE)

# compute time to dialysis
time_to_dia_dt[, `:=`(
  time_until_dialysis = lubridate::time_length(lubridate::interval(visit_date, krt_startdate), "years"),
  time_until_dialysis_days = lubridate::time_length(lubridate::interval(visit_date, krt_startdate), "days"),
  time_until_HD = fifelse(
    krt_modality == "HD",
    lubridate::time_length(lubridate::interval(visit_date, krt_startdate), "years"),
    NA
  ),
  time_until_PD = fifelse(
    krt_modality == "PD",
    lubridate::time_length(lubridate::interval(visit_date, krt_startdate), "years"),
    NA
  )
)]

# one row per patient with the first dialysis start and its modality
first_dia_dt <- time_to_dia_dt[, {
  i <- if (all(is.na(time_until_dialysis_days))) NA_integer_ else which.min(time_until_dialysis_days)
  .(
    trt                 = trt[1],
    event_death_2y      = event_death_2y[1],
    time2event_death_2y = time2event_death_2y[1],
    first_dia_days      = time_until_dialysis_days[i],
    first_dia_years     = time_until_dialysis[i],
    first_modality      = krt_modality[i]
  )
}, by = id_name]

# mutually exclusive 2-year status per patient
first_dia_dt[, status_2y := fcase(
  (first_dia_days <= horizon & first_dia_days <= time2event_death_2y) %in% TRUE, "started dialysis",
  event_death_2y %in% 1, "died before dialysis",
  default = "no dialysis, alive/censored"
)]

# death over the full follow-up (eFigure 6 footnote)
first_dia_dt[baseline, died_ever := !is.na(DODSDAT), on = id_name]

# first start per patient, overall and per modality
dialysis_df <- time_to_dia_dt[trt == 1]
dialysis_long <- rbind(
  first_dia_dt[trt == 1 & !is.na(first_dia_years), .(LOPNR, type = "All Dialysis", time_years = first_dia_years)],
  dialysis_df[!is.na(time_until_HD), .(type = "Hemodialysis", time_years = min(time_until_HD)), by = LOPNR],
  dialysis_df[!is.na(time_until_PD), .(type = "Peritoneal Dialysis", time_years = min(time_until_PD)), by = LOPNR]
)[is.finite(time_years)]

# histogram
time_hist <- ggplot2::ggplot(dialysis_long, ggplot2::aes(x = time_years, fill = type)) +
  ggplot2::geom_histogram(
    alpha = 0.6,
    binwidth = 1 / 12,
    boundary = 0,
    color = "white",
    linewidth = 0.1
  ) +
  ggplot2::facet_wrap(~ type) +
  ggplot2::scale_x_continuous(breaks = seq(0, max(dialysis_long$time_years, na.rm = TRUE), by = 1)) +
  ggplot2::scale_fill_brewer(palette = "Set1") +
  ggplot2::theme_minimal(base_size = 18) +
  ggplot2::theme(
    legend.position = "none",
    panel.grid = ggplot2::element_blank(),
    plot.tag = ggplot2::element_text(face = "bold"),
    plot.title = ggplot2::element_text(hjust = 0.5)
  ) +
  ggplot2::labs(x = "Years", y = "Count", title = "Time until dialysis") +
  ggplot2::labs(tag = "A")
time_hist_zoomed <- time_hist +
  ggplot2::scale_x_continuous(
    limit = c(0, 2),
    breaks = seq(0, 2, 0.5),
    labels = c(0, 6, 12, 18, 24)
  ) +
  ggplot2::labs(tag = "B", title = "Time until dialysis, zoomed in on first two years", x = "Months") +
  ggplot2::theme(
    plot.tag = ggplot2::element_text(face = "bold"),
    plot.title = ggplot2::element_text(hjust = 0.5)
  )

# suppress warnings produced by zoomed histogram
suppressWarnings(
  ggplot2::ggsave(
    plot = time_hist / time_hist_zoomed,
    filename = paste0(results_path, "Supplemental/Figure_S_time_until_dialysis_hist.png"),
    width = 10,
    height = 8,
    dpi = 300
  )
)

################################################################################
### Baseline characteristics for full eligibility cohort and cohort after weighting
################################################################################
registered_label <- "Decision registered"
not_registered_label <- "Decision not registered"

# row labels per table section; section sizes are derived from this list
row_label_sections <- list(
  "Demographics" = c(
    "Number of individuals",
    "Age (years) [median, IQR]",
    "Age in categories (%)",
    "65-69",
    "70-74",
    "75-79",
    ">=80",
    "Female (%)",
    "Davies comorbidity score [median, IQR]",
    "Davies comorbidity score category (%)",
    "<2",
    "2-4",
    ">4",
    "Region (%)",
    "Örebro/Uppsala",
    "Other regions",
    "Södra",
    "Stockholm",
    "Västra",
    "Clinic level (%)",
    "Local",
    "Regional",
    "Academic",
    "Calendar year in categories (%)",
    "2007-2012",
    "2013-2017",
    "2018-2021"
  ),
  "Clinical and laboratory measurements" = c(
    "eGFR (ml/min/1.73 m2) [median, IQR]",
    "eGFR in categories (%)",
    "<10",
    "10-14",
    "15-20",
    "SBP (mmHg) [mean, SD]",
    "SBP in categories (%)",
    "<120",
    "120-139",
    "140-159",
    ">160",
    "DBP (mmHg) [mean, SD]",
    "DBP in categories (%)",
    "<80",
    "80-89",
    "90-99",
    ">100",
    "Total calcium (mmol/L) [mean, SD]",
    "Phosphorus (mmol/L) [mean, SD]",
    "Albumin (g/L) [mean, SD]",
    "Haemoglobin (mmol/L) [mean, SD]",
    "C-reactive protein",
    "Primary kidney disease (%)",
    "Diabetic nephropathy",
    "Hypertension",
    "Other"
  ),
  "Comorbidities, n (%)" = c(
    "Malignancy (%)",
    "Ischemic heart disease (%)",
    "Peripheral vascular disease (%)",
    "Heart failure (%)",
    "Diabetes mellitus (%)",
    "Systemic collagen vascular disease (%)",
    "COPD (%)",
    "Cirrhosis (%)",
    "Psychiatric illness (%)",
    "Acute coronary syndrome (%)",
    "Hypertension (%)",
    "Valvular heart disease (%)",
    "Other cerebrovascular disease (%)",
    "Atrial fibrillation (%)",
    "Other arrhythmias (%)",
    "Other lung disease (%)",
    "Venous thromboembolism (%)",
    "Liver disease (%)",
    "Fracture (%)",
    "Acute kidney injury (%)"
  ),
  "Medications, n (%)" = c(
    "Beta blockers (%)",
    "Calcium channel blockers (%)",
    "Diuretics (%)",
    "Renin-angiotensin system inhibitors (%)",
    "Lipid lowering agents (%)",
    "Phosphate binder (%)",
    "Erythropoietin stimulating agents (%)",
    "Vitamin D (%)",
    "Digoxin (%)",
    "Vasodilator (%)",
    "Antiplatelet agents (%)",
    "Anticoagulants (%)",
    "Iron (%)",
    "No iron",
    "Intravenous",
    "Per os",
    "Hospitalizations in previous year [median, IQR]",
    "Cardiovascular hospitalizations in previous year [median, IQR]",
    "Education (%)"
  )
)
row_labels <- unlist(row_label_sections, use.names = FALSE)
section_sizes <- lengths(row_label_sections)

# rows per section in the main table (listvar_main)
section_sizes_main <- c(
  "Demographics" = 4,                           # n, age, female, Davies_score
  "Clinical and laboratory measurements" = 11,  # egfr2021, egfr_cat (+3), sbp, dbp, calcium_total, phosphate, albumin, hb
  "Comorbidities, n (%)" = 8,                   # cancer, ihd, pvd, hf, dm, psycho, hyperten, aki
  "Medications, n (%)" = 15                     # bblock..anticoag (9), iron_cat (+3), n_hospital, edu
)

# sw_IPSW = 1 for patients without a registered decision
idx <- match(elig_cohort$LOPNR, baseline$LOPNR)
elig_cohort[, sw_IPSW := data.table::fifelse(is.na(idx), 1, baseline$sw_IPSW[idx])]

################################################################################
### Balance statistics for full eligible cohort ################################
################################################################################
# set colors
manual_colors <- RColorBrewer::brewer.pal(n = 4, name = "Set1")

# set names
varnames <- c(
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

################################################################################
# calculate SMD for those with a treatment decision versus all eligible patients
################################################################################
# encode factors
elig_cohort_num <- encode_factors(
  dt = elig_cohort,
  catvar = catvar,
  contvar = contvar,
  expand = FALSE
)
means_all <- colMeans(elig_cohort_num[, ..listvar])
sd_all <- apply(elig_cohort_num[, ..listvar], 2, sd)

# encode factors
baseline_num <- encode_factors(
  dt = baseline,
  catvar = c(catvar, trt_var),
  contvar = contvar,
  expand = FALSE
)
means <- colMeans(baseline_num[, ..listvar])
means_treated <- colMeans(baseline_num[trt == 1, ..listvar])
means_untreated <- colMeans(baseline_num[trt == 0, ..listvar])
wmeans <- apply(baseline_num[, ..listvar], 2, weighted.mean, w = as.numeric(baseline[, "sw_IPSW"][[1]]))
wmeans_treated <- apply(baseline_num[trt == 1, ..listvar], 2, weighted.mean, w = as.numeric(baseline[trt ==
                                                                                                       1, "sw_IPSW"][[1]]))
wmeans_untreated <- apply(baseline_num[trt == 0, ..listvar], 2, weighted.mean, w = as.numeric(baseline[trt ==
                                                                                                         0, "sw_IPSW"][[1]]))

# balance before weighting
SMD_elig <- abs(means - means_all) / sd_all
SMD_elig_treated <- abs(means_treated - means_all) / sd_all
SMD_elig_untreated <- abs(means_untreated - means_all) / sd_all

# balance after weighting
SMD_elig_wt <- abs(wmeans - means_all) / sd_all
SMD_elig_treated_wt <- abs(wmeans_treated - means_all) / sd_all
SMD_elig_untreated_wt <- abs(wmeans_untreated - means_all) / sd_all

# save table
SMD_eligs_dt <- data.frame(
  SMD_elig = SMD_elig,
  untreated_unweighted = SMD_elig_untreated,
  treated_unweighted = SMD_elig_treated,
  SMD_elig_IPSW = SMD_elig_wt,
  untreated_weighted = SMD_elig_untreated_wt,
  treated_weighted = SMD_elig_treated_wt
)

# category level rows, excluded so that one SMD is placed per variable
category_level_labels <- c(
  "65-69", "70-74", "75-79", ">=80",                              # age
  "<2", "2-4", ">4",                                              # Davies score
  "Örebro/Uppsala", "Other regions", "Södra", "Stockholm", "Västra", # region
  "Local", "Regional", "Academic",                                # clinic level
  "2007-2012", "2013-2017", "2018-2021",                          # calendar year
  "<10", "10-14", "15-20",                                        # eGFR
  "<120", "120-139", "140-159", ">160",                           # SBP
  "<80", "80-89", "90-99", ">100",                                # DBP
  "Diabetic nephropathy", "Hypertension", "Other",                # primary kidney disease
  "No iron", "Intravenous", "Per os"                              # iron
)
row_names_without_levels <- setdiff(row_labels[-1], category_level_labels)
rownames(SMD_eligs_dt) <- varnames

# save plot
SMD_eligs_dt <- SMD_eligs_dt[order(SMD_eligs_dt$SMD_elig_IPSW, decreasing = TRUE), ]
ggplot2::ggsave(
  plot = love_plot(
    SMDs_dt = SMD_eligs_dt,
    SMD_names = c("SMD_elig", "SMD_elig_IPSW"),
    plotColors = manual_colors[1:2],
    xlab_title = paste0("SMD (Decision registered vs all eligible)"),
    xmax = 1
  ),
  filename = paste0(results_path, "Supplemental/Figure_S_generalizability_SMD.png"),
  width = 15,
  height = 15,
  dpi = 300
)

# Create baseline table without weighting and with the four methods of weighting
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
      id_name = "LOPNR",
      weights = weights_meth,
      vars = listvar_main,
      categoricalVars = catvar,
      continuousVars = contvar,
      IQRVars = non_normal_vars,
      treatmentColumn = trt_var,
      treatmentLabel = treatment_label,
      controlLabel = control_label,
      tableCaption = paste(
        "Baseline characteristics of study patients stratified",
        " by the decision on dialysis vs. conservative management, ",
        "weighting method:",
        w_meth
      )
    )
    save_table <- insert_section_breaks(table_one$raw_table, section_sizes_main)
    assign(paste0("save_table_", w_meth), save_table)
    
    # HD vs PD table; drop the empty conservative management level
    hd_pd_idx <- baseline$dialysis_type != "Conservative management"
    data_hd_pd <- baseline[hd_pd_idx]
    data_hd_pd[, dialysis_type := droplevels(dialysis_type)]
    weights_hd_pd <- if (is.null(weights_meth)) NULL else weights_meth[hd_pd_idx]
    
    table_hd_pd <- create_baseline_table(
      data = data_hd_pd,
      id_name = "LOPNR",
      weights = weights_hd_pd,
      vars = listvar,
      categoricalVars = catvar,
      continuousVars = contvar,
      IQRVars = non_normal_vars,
      treatmentColumn = "dialysis_type",
      treatmentValue = "HD",
      controlValue = "PD",
      treatmentLabel = "HD",
      controlLabel = "PD",
      tableCaption = paste("Baseline characteristics of HD vs PD, weighting method:", w_meth),
      tableRowLabels = row_labels
    )
    save_table <- insert_section_breaks(table_hd_pd$raw_table, section_sizes)
    assign(paste0("table_HD_PD_", w_meth), save_table)
    
    # descriptives full eligibility, unweighted
    if (w_meth == "unweighted") {
      table_full_elig <- create_baseline_table(
        data = elig_cohort,
        id_name = "LOPNR",
        weights = NULL,
        vars = listvar,
        categoricalVars = catvar,
        continuousVars = contvar,
        IQRVars = non_normal_vars,
        treatmentColumn = "S",
        treatmentLabel = registered_label,
        controlLabel = not_registered_label,
        tableCaption = paste("Baseline characteristics of all eligible patients"),
        tableRowLabels = row_labels
      )$raw_table
      table_full_elig[, "SMD"] <- ""
      table_full_elig[rownames(table_full_elig) %in% row_names_without_levels, "SMD"] <- sprintf("%.3f", SMD_elig)
      table_full_elig_unweighted <- insert_section_breaks(table_full_elig, section_sizes)
    }
  }
  
  # descriptives full eligibility, IPSW
  if (w_meth == "IPSW") {
    table_full_elig_IPSW <- create_baseline_table(
      data = elig_cohort,
      id_name = "LOPNR",
      weights = elig_cohort$sw_IPSW,
      vars = listvar,
      categoricalVars = catvar,
      continuousVars = contvar,
      IQRVars = non_normal_vars,
      treatmentColumn = "S",
      treatmentLabel = registered_label,
      controlLabel = not_registered_label,
      tableCaption = paste("Baseline characteristics of all eligible patients, IPSW"),
      tableRowLabels = row_labels
    )$raw_table
    table_full_elig_IPSW[, "SMD"] <- ""
    table_full_elig_IPSW[rownames(table_full_elig_IPSW) %in% row_names_without_levels, "SMD"] <- sprintf("%.3f", SMD_elig_wt)
    table_full_elig_IPSW <- insert_section_breaks(table_full_elig_IPSW, section_sizes)
  }
  
  # create descriptive statistics table
  if (w_meth != "IPSW" & w_meth != "IPSW_IPTW") {
    table_one_full <- create_baseline_table(
      data = baseline,
      id_name = "LOPNR",
      weights = weights_meth,
      vars = listvar,
      categoricalVars = catvar,
      continuousVars = contvar,
      IQRVars = non_normal_vars,
      treatmentColumn = trt_var,
      treatmentLabel = treatment_label,
      controlLabel = control_label,
      tableCaption = paste(
        "Baseline characteristics of study patients stratified",
        " by the decision on dialysis vs. conservative management, ",
        "weighting method:",
        w_meth
      ),
      tableRowLabels = row_labels
    )
    
    # save table
    save_table <- insert_section_breaks(table_one_full$raw_table, section_sizes)
    assign(paste0("save_full_table_", w_meth), save_table)
  }
  
  # save SMD values for love plot
  assign(paste0("SMD_", w_meth), table_one_full$smd_table)
}
openxlsx::write.xlsx(
  cbind(save_table_unweighted[, -1],
        rep("", nrow(save_table_unweighted)),
        save_table_IPTW[, -1]),
  rowNames = TRUE,
  file = paste0(results_path, "Main/Table_S1_raw.xlsx")
)
openxlsx::write.xlsx(
  cbind(save_full_table_unweighted,
        rep("", nrow(save_full_table_unweighted)),
        save_full_table_IPTW),
  rowNames = TRUE,
  file = paste0(results_path, "Supplemental/Table_S_descriptives_all.xlsx")
)
openxlsx::write.xlsx(
  cbind(table_HD_PD_unweighted[, -1],
        rep("", nrow(table_HD_PD_unweighted)),
        table_HD_PD_IPTW[, -1]),
  rowNames = TRUE,
  file = paste0(
    results_path,
    "Supplemental/Table_S_HD_PD_raw.xlsx"
  )
)
openxlsx::write.xlsx(
  cbind(
    table_full_elig_unweighted,
    rep("", nrow(table_full_elig_unweighted)),
    table_full_elig_IPSW
  ),
  rowNames = TRUE,
  file = paste0(
    results_path,
    "Supplemental/Table_S_descriptives_eligible.xlsx"
  )
)

################################################################################
### Create love plot of main SMDs before and after IPTW ########################
################################################################################
SMDs_dt <- cbind(SMD_unweighted, SMD_IPTW)
rownames(SMDs_dt) <- varnames
SMDs_dt <- SMDs_dt[order(SMDs_dt[, "SMD_IPTW"], decreasing = TRUE), ]
ggplot2::ggsave(
  plot = love_plot(
    SMDs_dt = SMDs_dt,
    SMD_names = c("SMD_unweighted", "SMD_IPTW"),
    plotColors = manual_colors,
    xlab_title = paste0("SMD (", treatment_label, " vs. ", control_label, ")"),
    xmax = 1
  ),
  filename = paste0(results_path, "Supplemental/Figure_S_SMD.png"),
  width = 15,
  height = 15,
  dpi = 300
)

################################################################################
### Kidney transplantation during follow-up
################################################################################
time_to_dia_dt$krt_startdate
table(time_to_dia_dt$krt_modality)
trans_dt <- merged_ckd[LOPNR %in% baseline$LOPNR &
                         krt_modality == "TX" &
                         !is.na(krt_startdate), .(LOPNR, krt_startdate, krt_modality)][, unique(.SD)]
baseline_TX <- merge(baseline, trans_dt, all.x = TRUE, by = id_name)
baseline_TX[, time_until_TX := krt_startdate - visit_date]

################################################################################
### Summarize number of decisions
################################################################################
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
two_decisions_dt <- two_decisions_dt[decision_date2 <= decision_date1 + lubridate::years(2)]
# 4. keep only if modality changes
two_decisions_dt <- two_decisions_dt[, `:=`
                                     (
                                       decision_modality1_new = fifelse(decision_modality1 == "Konservativ behandling", 0, 1),
                                       decision_modality2_new = fifelse(decision_modality2 == "Konservativ behandling", 0, 1)
                                     )][decision_modality1_new != decision_modality2_new]
baseline[, n_decision_2 := fifelse(baseline$LOPNR %in% two_decisions_dt$LOPNR, 1, 0)]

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
three_decisions_dt <- three_decisions_dt[, unique(.SD)][order(LOPNR, decision_date1)]
# 3. keep only if second and third decision are within 2 years of first
three_decisions_dt <- three_decisions_dt[decision_date2 <= decision_date1 + lubridate::years(2) &
                                           decision_date3 <= decision_date1 + lubridate::years(2)]
# 4. keep only if modality changes
three_decisions_dt <- three_decisions_dt[, `:=`
                                         (
                                           decision_modality1_new = fifelse(decision_modality1 == "Konservativ behandling", 0, 1),
                                           decision_modality2_new = fifelse(decision_modality2 == "Konservativ behandling", 0, 1),
                                           decision_modality3_new = fifelse(decision_modality3 == "Konservativ behandling", 0, 1)
                                         )][decision_modality1_new != decision_modality2_new &
                                              decision_modality2_new != decision_modality3_new]
baseline[, n_decision_3 := fifelse(baseline$LOPNR %in% three_decisions_dt$LOPNR, 1, 0)]
three_decisions_dt[LOPNR == 176579584 | LOPNR == 495890215, .(
  LOPNR,
  decision_date1,
  decision_modality1,
  decision_date2,
  decision_modality2,
  decision_date3,
  decision_modality3
)]

# patient counts (one row per patient)
dia_first <- first_dia_dt[trt == 1]
cm_first <- first_dia_dt[trt == 0]

stats_dialysis <- data.frame(
  names = c(
    "Maximum time until dialysis",
    "# patients choosing dialysis",
    "Treatment switches for dialysis",
    "# treatment switches for dialysis",
    "Treatment switches for conservative management",
    "# treatment switches for conservative management",
    "# patients that chose dialysis starting dialysis within two years",
    "% patients that chose dialysis starting dialysis within two years",
    "# patients that chose dialysis starting dialysis within two years, first modality PD",
    "# patients that chose dialysis starting dialysis within two years, first modality HD",
    "# patients that chose dialysis starting dialysis within 3 months",
    "# patients that chose dialysis starting dialysis between 3-6 months",
    "# patients that chose dialysis starting dialysis between 6-12 months",
    "# patients that chose dialysis starting dialysis between 12-24 months",
    "# patients that chose dialysis but died before starting dialysis within two years",
    "# patients that chose dialysis with no dialysis and alive/censored at two years",
    "# patients choosing conservative management",
    "# patients that chose CM starting dialysis within two years",
    "% patients that chose CM starting dialysis within two years",
    "# patients that chose CM starting dialysis within two years, first modality HD",
    "# patients that chose CM starting dialysis within two years, first modality PD",
    "# patients that chose CM starting dialysis ever (full follow-up)",
    "eFigure 6: # patients that chose dialysis never starting dialysis (full follow-up)",
    "eFigure 6: # patients that chose dialysis who died before starting dialysis (full follow-up)",
    "Number of transplantations in two years after dialysis decision:",
    "% transplantations in two years after dialysis decision:"
  ),
  counts = c(
    max(dialysis_df$time_until_dialysis, na.rm = TRUE),
    nrow(dia_first),
    sum(baseline$n_decision_2 == 1 & baseline$trt == 1),
    sum(baseline$n_decision_2 == 1 &
          baseline$trt == 1) / sum(baseline$trt == 1) * 100,
    sum(baseline$n_decision_2 == 1 & baseline$trt == 0),
    sum(baseline$n_decision_2 == 1 &
          baseline$trt == 0) / sum(baseline$trt == 0) * 100,
    dia_first[status_2y == "started dialysis", .N],
    dia_first[status_2y == "started dialysis", .N] / nrow(dia_first) * 100,
    dia_first[status_2y == "started dialysis" & first_modality == "PD", .N],
    dia_first[status_2y == "started dialysis" & first_modality == "HD", .N],
    dia_first[status_2y == "started dialysis" &
                first_dia_years <= 3 / 12, .N],
    dia_first[status_2y == "started dialysis" &
                first_dia_years > 3 / 12 &
                first_dia_years <= 0.5, .N],
    dia_first[status_2y == "started dialysis" &
                first_dia_years > 0.5 &
                first_dia_years <= 1, .N],
    dia_first[status_2y == "started dialysis" &
                first_dia_years > 1, .N],
    dia_first[status_2y == "died before dialysis", .N],
    dia_first[status_2y == "no dialysis, alive/censored", .N],
    nrow(cm_first),
    cm_first[status_2y == "started dialysis", .N],
    cm_first[status_2y == "started dialysis", .N] / nrow(cm_first) * 100,
    cm_first[status_2y == "started dialysis" & first_modality == "HD", .N],
    cm_first[status_2y == "started dialysis" & first_modality == "PD", .N],
    cm_first[!is.na(first_dia_days), .N],
    dia_first[is.na(first_dia_days), .N],
    dia_first[is.na(first_dia_days), sum(died_ever)],
    nrow(unique(baseline_TX[baseline_TX$trt == 1 &
                              as.numeric(baseline_TX$time_until_TX) > 0 &
                              as.numeric(baseline_TX$time_until_TX) < horizon, "LOPNR"])),
    nrow(unique(baseline_TX[baseline_TX$trt == 1 &
                              as.numeric(baseline_TX$time_until_TX) > 0 &
                              as.numeric(baseline_TX$time_until_TX) < horizon, "LOPNR"])) / sum(baseline$trt ==
                                                                                                  1) * 100
  )
)
# check: 2-year categories add up to each arm's size
print(dia_first[, .N, by = status_2y])
print(cm_first[, .N, by = status_2y])
openxlsx::write.xlsx(
  stats_dialysis,
  rowNames = FALSE,
  colNames = FALSE,
  file = paste0(results_path, "Main/Statistics_text.xlsx")
)

# save cohort
save(
  id_name,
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
  coef_PS_overall,
  elig_cohort,
  w_meths,
  trt_var,
  manual_colors,
  file = file.path("Data/cohort_with_weights.Rdata")
)


################################################################################
### Sex and labs in US units (to_us() is in data_manipulation.R)
################################################################################
lab_vars <- c("calcium_total", "phosphate", "albumin", "hb")
table_vars <- c("female", "male", lab_vars)
table_labels <- c("Number of individuals", "Female, No. (%)", "Male, No. (%)",
                  "Total calcium, mg/dL", "Phosphorus, mg/dL",
                  "Albumin, g/L", "Hemoglobin, g/dL")

baseline_us <- to_us(baseline)
elig_us <- to_us(elig_cohort)

# Table 1: dialysis vs conservative management
export_sex_labs_us_table(
  data = baseline_us,
  weights = baseline_us$sw_IPTW,
  file = paste0(results_path, "Main/Table_S1_sex_labs_US.xlsx"),
  treatmentColumn = trt_var,
  treatmentLabel = treatment_label,
  controlLabel = control_label
)

# HD vs PD
data_hd_pd <- baseline_us[dialysis_type != "Conservative management"]
data_hd_pd[, dialysis_type := droplevels(dialysis_type)]
export_sex_labs_us_table(
  data = data_hd_pd,
  weights = data_hd_pd$sw_IPTW,
  file = paste0(results_path, "Supplemental/Table_S_HD_PD_sex_labs_US.xlsx"),
  drop_overall = TRUE,
  treatmentColumn = "dialysis_type",
  treatmentValue = "HD",
  controlValue = "PD",
  treatmentLabel = "HD",
  controlLabel = "PD"
)

# eTable 13: registered vs not registered, SMD vs ALL eligible (SMD_elig from
# above; SMDs don't depend on units, and male has the same SMD as female)
smd_vars <- c("female", "female", lab_vars)
export_sex_labs_us_table(
  data = elig_us,
  weights = elig_us$sw_IPSW,
  file = paste0(results_path, "Supplemental/Table_S_eligible_sex_labs_US.xlsx"),
  smd = list(unweighted = SMD_elig[smd_vars], weighted = SMD_elig_wt[smd_vars]),
  treatmentColumn = "S",
  treatmentLabel = "Treatment registered",
  controlLabel = "Treatment not registered"
)
