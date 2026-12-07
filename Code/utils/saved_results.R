################################################################################
#                                                                              #
#   Utils - saved_results.R                                                    #
#   Aggregate results saved by one script, reloaded later                      #
#                                                                              #
################################################################################
#
#  Parts of Table 2 and Statistics_text (section 1)
#    Table 2 (end of 07) and Statistics_text (write_statistics_text(), end of
#    12) are assembled from parts saved by 04, 05, 06, 07 and 12 (aggregate
#    results only), each added to Results/Other/Main_parts_<horizon>y.Rdata
#
#  Bootstrap results (section 2)
#    fast_run (per script, set in Run all.R):
#      FALSE  compute the results and save them
#      TRUE   reload them from Results/Other/Bootstrap_<name>_<horizon>y.Rdata
#             (aggregate results only, no patient data)
#
#    Usage    init_saved_results("ATE")
#             x <- run_or_load("key", expr)
#             put_saved("key", value) / get_saved("key")
#
#  Sections and functions
#    1. Parts of Table 2 and Statistics_text
#        main_parts_file(), save_main_part(), stat_rows(), load_main_parts()
#    2. Bootstrap results (fast_run)
#        init_saved_results(), get_saved(), put_saved(), run_or_load()
#
################################################################################

#==============================================================================#
# 1. Parts of Table 2 and Statistics_text --------------------------------------
#==============================================================================#

#------------------------------------------------------------------------------#
# main_parts_file()
#   File with the saved parts of Table 2 and Statistics_text.
#------------------------------------------------------------------------------#
main_parts_file <- function() {
  return(file.path(
    results_path,
    "Other",
    paste0("Main_parts_", horizon_yrs, "y.Rdata")
  ))
}

#------------------------------------------------------------------------------#
# save_main_part()
#   Adds one part (aggregate results) under `name` to the Main_parts file.
#------------------------------------------------------------------------------#
save_main_part <- function(name, part) {
  file <- main_parts_file()
  main_parts <- list()
  if (file.exists(file))
    load(file)  # loads main_parts
  main_parts[[name]] <- part
  return(save(main_parts, file = file))
}

#------------------------------------------------------------------------------#
# stat_rows()
#   Rows of Statistics_text: name, estimate and (optional) 95% CI.
#------------------------------------------------------------------------------#
stat_rows <- function(names,
                      estimate,
                      lower = NA_real_,
                      upper = NA_real_) {
  return(
    data.frame(
      names = names,
      estimate = as.numeric(estimate),
      lower = as.numeric(lower),
      upper = as.numeric(upper),
      stringsAsFactors = FALSE
    )
  )
}

#------------------------------------------------------------------------------#
# load_main_parts()
#   Loads the saved parts (the parts must come from the same run).
#------------------------------------------------------------------------------#
load_main_parts <- function() {
  load(main_parts_file())  # loads main_parts
  return(main_parts)
}

#==============================================================================#
# 2. Bootstrap results (fast_run) ----------------------------------------------
#==============================================================================#

# environment holding the file name and the list of saved results of the current
# script

saved_results_env <- new.env()

#------------------------------------------------------------------------------#
# init_saved_results()
#   Start the saved results of this script: an empty list (fast_run = FALSE) or
#   the saved list (fast_run = TRUE).
#------------------------------------------------------------------------------#
init_saved_results <- function(name) {
  # file with the saved results of script <name>
  saved_results_env$file  <- file.path(results_path,
                                       "Other",
                                       paste0("Bootstrap_", name, "_", 
                                              horizon_yrs, "y.Rdata"))
  saved_results_env$saved <- list()
  if (!isTRUE(fast_run))
    return(invisible())
  
  file <- saved_results_env$file
  env <- new.env()
  load(file, envir = env)
  # older files hold the objects themselves instead of the list `saved`
  saved_results_env$saved <-
    if (exists("saved", envir = env, inherits = FALSE))
      env$saved
  else
    mget(setdiff(ls(env), "n_bootstraps_used"), envir = env)
  return(invisible())
}

#------------------------------------------------------------------------------#
# get_saved()
#   Saved result <key>.
#------------------------------------------------------------------------------#
get_saved <- function(key) {
  return(saved_results_env$saved[[key]])
}

#------------------------------------------------------------------------------#
# put_saved()
#   Store <value> under <key> and rewrite the script's file (so finished parts
#   are kept when a later part fails). Returns <value> invisibly.
#------------------------------------------------------------------------------#
put_saved <- function(key, value) {
  saved_results_env$saved[[key]] <- value
  saved <- saved_results_env$saved
  n_bootstraps_used <- n_bootstraps
  save(saved, n_bootstraps_used, file = saved_results_env$file)
  return(invisible(value))
}

#------------------------------------------------------------------------------#
# run_or_load()
#   fast_run = FALSE: evaluate `expr`, store its value and return it
#   fast_run = TRUE:  skip `expr` and return the saved value
#------------------------------------------------------------------------------#
run_or_load <- function(key, expr) {
  if (isTRUE(fast_run))
    return(get_saved(key = key))
  return(put_saved(key = key, value = expr))
}
