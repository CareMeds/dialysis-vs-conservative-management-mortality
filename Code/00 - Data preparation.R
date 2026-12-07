################################################################################
#                                                                              #
#   Decision for dialysis versus conservative management                       #
#   PART 0 - Data preparation                                                  #
#                                                                              #
################################################################################
#
#  Purpose  Combines the SNR registry tables (CKD visits, death register, KRT
#           register and HD/PD visits) into one visit-level data set with one
#           row per patient visit.
#  Input    snr_ckd, snr_death, snr_rrt, snr_hdpd (raw data tables)
#  Output   merged_ckd.Rdata   visit-level CKD data with patient information
#           snr_rrt_long.Rdata all rows of the KRT register (used in 02)
#
#  Sections
#    0. Set-up
#    1. Select relevant variables from the CKD file
#    2. Attach information from the other registers
#    3. Registration errors
#    4. Age, laboratory units and study period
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

# load data
# CKD patients
snr_ckd <- readRDS("Z:/SNR_Swedish_Renal_Registry/Data/raw data tables/snr_ckd.rds")
# renal Replacement Therapy (transplantation)
snr_rrt <- readRDS("Z:/SNR_Swedish_Renal_Registry/Data/raw data tables/snr_rrt.rds")
# lab data from hemodialysis or peritoneal dialysis patients
snr_hdpd <- readRDS("Z:/SNR_Swedish_Renal_Registry/Data/raw data tables/snr_hdpd.rds")
# vital status
snr_death <- readRDS("Z:/SNR_Swedish_Renal_Registry/Data/raw data tables/snr_death.rds")

# load functions
source("Code/utils/data_preparation.R")

# load libraries
library(data.table)
library(patchwork)

## Dates -----------------------------------------------------------------------
# set dates (stored as text in the raw tables, exactly as registered); invalid
# or incomplete dates become NA. English month names are needed for dates such
# as 06jan1936
old_locale <- Sys.getlocale("LC_TIME")
Sys.setlocale("LC_TIME", "C")
set_dates(dt = snr_hdpd,
          cols = c("birthdate"),
          format = "%d%b%Y")
set_dates(
  dt = snr_hdpd,
  cols = c("deathdate", "visit_date"),
  format = "%m/%d/%Y"
)
set_dates(dt = snr_ckd,
          cols = c("birthdate"),
          format = "%d%b%Y")
set_dates(
  dt = snr_ckd,
  cols = c(
    "deathdate",
    "visit_date",
    "decision_date1",
    "decision_date2",
    "decision_date3",
    "decision_tx_date1",
    "info_date1"
  ),
  format = "%m/%d/%Y"
)
set_dates(
  dt = snr_rrt,
  cols = c("birthdate", "krt_startdate"),
  format = "%d%b%Y"
)
set_dates(
  dt = snr_rrt,
  cols = c("deathdate", "event_date"),
  format = "%m/%d/%Y"
)
set_dates(dt = snr_death,
          cols = c("DODSDAT"),
          format = "%Y%m%d")
Sys.setlocale("LC_TIME", old_locale)

#==============================================================================#
# 1. Select relevant variables from the CKD file -------------------------------
#==============================================================================#
# Select relevant columns and filter non-missing birthdate
ckd <- snr_ckd[, c(
  "LOPNR",
  "decision_date1",
  "decision_date2",
  "decision_date3",
  "decision_modality1",
  "decision_modality2",
  "decision_modality3",
  "decision_tx1",
  "decision_tx_date1",
  "info_date1",
  "info_type1",
  "birthdate",
  "deathdate",
  "female",
  "visit_date",
  "visittype",
  "screa",
  "sbp",
  "dbp",
  "calcium_total",
  "phosphate",
  "albumin",
  "hb",
  "esa",
  "iron_med",
  "iron_type",
  "prd_cat",
  "clinic",
  "county",
  "crp"
)]

# only keep unique rows
ckd <- ckd[, unique(.SD)]

# Sort by LOPNR and visit_date
setkey(ckd, LOPNR, visit_date)

#==============================================================================#
# 2. Attach information from the other registers -------------------------------
#==============================================================================#

## Death register --------------------------------------------------------------
# death information
snr_death <- snr_death[, c("LOPNR", "DODSDAT", "ULORSAK")]

# only keep unique rows
snr_death <- snr_death[, unique(.SD)]

# a date of death with an unknown day (and sometimes month), cannot be read
# and is missing: for these deaths the date of death in the CKD registry is used
ckd_deathdate <- snr_ckd[!is.na(deathdate), 
                         .(ckd_deathdate = min(deathdate)), 
                         by = LOPNR]
snr_death[ckd_deathdate, on = "LOPNR", 
          DODSDAT := fcoalesce(DODSDAT, i.ckd_deathdate)]

## KRT register ----------------------------------------------------------------
# renal replacement therapy information
snr_rrt <- unique(snr_rrt[, c(
  "LOPNR",
  "birthdate",
  "clinic",
  "county",
  "deathdate",
  "female",
  "event_date",
  "krt_start",
  "krt_startdate",
  "modality_cat",
  "prd_cat"
)])
setnames(snr_rrt, "modality_cat", "krt_modality")

# save long snr RRT data
snr_rrt_long <- copy(snr_rrt)
save(snr_rrt_long, file = file.path(data_path, "snr_rrt_long.Rdata"))

# some IDs have multiple rows
snr_rrt[, uniqueN(LOPNR)]          # 43276
snr_rrt[, .N, by = "LOPNR"][N > 1] # 21292

# only keep krt_start == 1 information, ensure this does not delete IDs
snr_rrt <- snr_rrt[krt_start == 1, ]
snr_rrt[, uniqueN(LOPNR)]          # 43276
snr_rrt[, .N, by = "LOPNR"][N > 1] # 1
# example has two krt start dates
# but is removed later on because they are not in primary CKD data set

## HD/PD visits ----------------------------------------------------------------
# dialysis visits (HD/PD): used for the date of the first dialysis visit, the
# vascular access, and for birthdate and sex when these are missing in the CKD
# and KRT registers
snr_hdpd <- unique(snr_hdpd[, c("LOPNR",
                                "visit_date",
                                "birthdate",
                                "female",
                                "vascular_access")])
setorder(snr_hdpd, LOPNR, visit_date)

# one row per patient: first HD/PD visit (start of dialysis according to the
# HD/PD data) and the first non-missing birthdate, sex and vascular access (in
# order of visit)
first_hdpd <- snr_hdpd[, .(
  krt_startdate   = if (all(is.na(visit_date)))
    as.IDate(NA)
  else
    min(visit_date, na.rm = TRUE),
  birthdate       = birthdate[!is.na(birthdate)][1],
  female          = female[!is.na(female)][1],
  vascular_access = vascular_access[!is.na(vascular_access)][1]
), by = LOPNR]

## Merge all registers to the CKD visits ---------------------------------------
# each merge adds columns only (all.x = TRUE): the number of CKD visit rows
# stays the same; columns that also exist in the CKD data get a suffix (.death,
# .rrt, .hdpd) and are combined into one column below

# add data on vital status
merged_ckd <- merge(
  ckd,
  snr_death,
  by = "LOPNR",
  all.x = TRUE,
  suffixes = c("", ".death")
)

# add data on renal replacement therapy
merged_ckd <- merge(
  merged_ckd,
  snr_rrt,
  by = "LOPNR",
  all.x = TRUE,
  suffixes = c("", ".rrt")
)

# add the date of the first HD/PD visit and the vascular access (one value per
# patient, no rows are added)
merged_ckd <- merge(
  merged_ckd,
  first_hdpd,
  by = "LOPNR",
  all.x = TRUE,
  suffixes = c("", ".hdpd")
)

# patient information: take the first non-missing value, in the order
# CKD registry -> death register (.death) -> KRT register (.rrt) -> HD/PD data
# (.hdpd)
for (colname in c("clinic", 
                  "county", 
                  "birthdate", 
                  "DODSDAT", 
                  "female", 
                  "prd_cat")) {
  source_cols <- grep(paste0("^", colname, "($|\\.)"), names(merged_ckd), 
                      value = TRUE)
  merged_ckd[, (colname) := do.call(fcoalesce, .SD), .SDcols = source_cols]
}

# start of KRT: the earliest of the registered KRT start and the first HD/PD
# visit (krt_modality stays as registered in the KRT register)
merged_ckd[, krt_startdate := pmin(krt_startdate,
                                   krt_startdate.hdpd, 
                                   na.rm = TRUE)]

# Remove intermediate columns
merged_ckd[, grep("\\.(rrt|hdpd)$", 
                  colnames(merged_ckd), 
                  value = TRUE) := NULL]

# Set key for efficient joins and lookups
setkey(merged_ckd, LOPNR, visit_date)

# Check missings
colSums(is.na(merged_ckd))
nrow(merged_ckd) # N = 403070

#==============================================================================#
# 3. Registration errors -------------------------------------------------------
#==============================================================================#
# ensure visit_date is before date of death or has not died yet
merged_ckd <- merged_ckd[visit_date < DODSDAT | is.na(DODSDAT)]
nrow(merged_ckd) # N = 403046

#==============================================================================#
# 4. Age, laboratory units and study period ------------------------------------
#==============================================================================#
# age in years at each visit
merged_ckd <- calculate_age(dt = merged_ckd,
                            birthdate_col = "birthdate",
                            visitdate_col = "visit_date")

# transform laboratory measurements into US units
merged_ckd[, `:=`(
  # mmol/L -> mg/dL
  calcium_total = calcium_total / 0.25,
  # mmol/L -> mg/dL
  phosphate     = phosphate / 0.323,
  # g/L -> g/dL
  albumin       = albumin / 10,
  # g/L -> g/dL
  hb            = hb / 10
)]

# male indicator (1 = male, 0 = female), so tables can show both sexes
merged_ckd[, male := as.integer(female == 0)]

# only include visits up to the end of the study period
merged_ckd <- merged_ckd[visit_date <= end_date]

# save file
save(merged_ckd, file = file.path(data_path, "merged_ckd.Rdata"))

