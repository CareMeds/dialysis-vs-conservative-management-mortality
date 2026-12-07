################################################################################
#                                                                              #
#   Decision for dialysis versus conservative management                       #
#   PART 10 - Illustration relationship between RD, RR, RMST, and HR           #
#                                                                              #
################################################################################
#
#  Purpose  Illustrates, for three hypothetical scenarios, how the RD, dRMST,
#           RR and HR change with baseline mortality risk: a constant HR, an
#           increasing HR, and a constant RD. Uses no data.
#  Output   eFigure M4
#
#  Sections
#    0. Set-up
#    1. Scenarios
#    2. Panels, combined and saved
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

# load functions
source("Code/utils/hte.R")
source("Code/utils/plots.R")

#==============================================================================#
# 1. Scenarios -----------------------------------------------------------------
#==============================================================================#
# under proportional hazards: risk with treatment = 1 - (1 - baseline risk)^HR

# Define baseline risk
x_lim <- c(0.4, 0.9)
mortality_risk <- seq(x_lim[1], x_lim[2], by = 0.01)

tau <- 1  # time horizon (set to match the period your baseline risk covers)

## Constant hazard ratio (HR = 0.4) --------------------------------------------
hr_const <- 0.4
data_constant_HR <- data.frame(
  mortality_risk = mortality_risk,
  HR            = hr_const,
  RR            = (1 - (1 - mortality_risk)^hr_const) / mortality_risk,
  RD            = (1 - (1 - mortality_risk)^hr_const) - mortality_risk,
  Scenario      = paste0("Constant HR (", hr_const, ")")
)
data_constant_HR$dRMST <- dRMST_from_HR(
  mortality_risk = data_constant_HR$mortality_risk,
  hr = data_constant_HR$HR,
  tau = tau
)

## Increasing hazard ratio (0.2 to 0.8) ----------------------------------------
hr_start <- 0.2
hr_end   <- 0.8
data_inc_HR <- data.frame(mortality_risk = mortality_risk)
data_inc_HR$HR       <- hr_start + (hr_end - hr_start) *
  (data_inc_HR$mortality_risk - min(mortality_risk)) /
  (max(mortality_risk) - min(mortality_risk))
data_inc_HR$RR       <- (1 - (1 - data_inc_HR$mortality_risk)^data_inc_HR$HR) /
  data_inc_HR$mortality_risk
data_inc_HR$RD       <- (1 - (1 - data_inc_HR$mortality_risk)^data_inc_HR$HR) -
  data_inc_HR$mortality_risk
data_inc_HR$Scenario <- paste("Increasing HR from", hr_start, "to", hr_end)
data_inc_HR$dRMST    <- dRMST_from_HR(
  mortality_risk = data_inc_HR$mortality_risk,
  hr = data_inc_HR$HR,
  tau = tau
)

## Constant risk difference (RD = -0.3) ----------------------------------------
# only baseline risks above |RD|, so the risk with treatment stays positive
rd_const    <- -0.3
mortality_risk_above_rd <- mortality_risk[mortality_risk > abs(rd_const)]
data_constant_RD <- data.frame(
  mortality_risk = mortality_risk_above_rd,
  RD            = rd_const,
  RR            = (mortality_risk_above_rd + rd_const) /
    mortality_risk_above_rd,
  HR            = log(1 - (mortality_risk_above_rd + rd_const)) /
    log(1 - mortality_risk_above_rd),
  Scenario      = paste0("Constant RD (", rd_const * 100, ")")
)
data_constant_RD$dRMST <- dRMST_from_HR(
  mortality_risk = data_constant_RD$mortality_risk,
  hr = data_constant_RD$HR,
  tau = tau
)

#==============================================================================#
# 2. Panels, combined and saved ------------------------------------------------
#==============================================================================#
# 3 x 4 grid: rows = scenarios, columns = RD, dRMST, RR, HR
hte_illustration_plot <- create_hte_illustration_figure(data_constant_HR = data_constant_HR,
                                                        data_inc_HR = data_inc_HR,
                                                        data_constant_RD = data_constant_RD,
                                                        x_lim = x_lim)

ggplot2::ggsave(
  plot     = hte_illustration_plot,
  filename = file.path(results_path, "Supplemental/eFigure_M4_HTE_scenarios.png"),
  width    = 10,
  height   = 5,
  dpi      = 600
)
