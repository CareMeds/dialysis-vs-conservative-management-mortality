################################################################################
#                                                                              #
#   Utils - formatting.R                                                       #
#   Number formatting for the figures and tables                               #
#                                                                              #
################################################################################
#
#  Functions
#    fmt(), fmt_ci()
#
################################################################################

#------------------------------------------------------------------------------#
# fmt()
#   Formats a number with a fixed number of decimals, e.g. fmt(1.234, 1) ->
#   "1.2".
#------------------------------------------------------------------------------#
fmt <- function(x, digits = 1) {
  return(sprintf(paste0("%.", digits, "f"), round(x, digits)))
}

#------------------------------------------------------------------------------#
# fmt_ci()
#   Formats an estimate with its CI, e.g. "1.2 (0.9, 1.5)".
#------------------------------------------------------------------------------#
fmt_ci <- function(estimate,
                   lower,
                   upper,
                   digits = 1,
                   sep = ", ") {
  return(paste0(
    fmt(x = estimate, digits = digits),
    " (",
    fmt(x = lower, digits = digits),
    sep,
    fmt(x = upper, digits = digits),
    ")"
  ))
}
