################################################################################
#                                                                              #
#   Decision for dialysis versus conservative management                       #
#   PART 11 - Sensitivity analysis for unmeasured confounding                  #
#                                                                              #
################################################################################
#
#  Purpose  Shows how strong and how unevenly distributed an unmeasured binary
#           confounder C would need to be to move the observed risk ratio
#           (rr_confounded) to the null (rr_unconfounded). Uses no data.
#  Output   eFigures M5A-C,
#           Supplemental/eMethods_5_unmeasured_confounding_examples.xlsx
#
#  Notation RR_CD  risk ratio between the confounder and death
#           P_C1   prevalence of the confounder in the dialysis group (%)
#           P_C0   prevalence of the confounder in the CM group (%)
#           Bias factor: RR_confounded / RR_unconfounded =
#             (P_C1 (RR_CD - 1) + 1) / (P_C0 (RR_CD - 1) + 1)
#
#  Sections
#    0. Set-up
#    1. Shared parameters
#    2. 3D plot (eFigure M5A)
#    3. 2D plot with fixed P_C0 (eFigure M5B)
#    4. 2D plot with fixed RR_CD (eFigure M5C)
#    5. Worked examples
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
library(tidyverse)

# load functions
source("Code/utils/plots.R")
source("Code/utils/tables.R")

#==============================================================================#
# 1. Shared parameters ---------------------------------------------------------
#==============================================================================#
# observed RR, the RR to explain it away to, and the number of grid points per
# axis
rr_confounded   <- 0.55
rr_unconfounded <- 1
grid_size       <- 200

#==============================================================================#
# 2. 3D plot (eFigure M5A): P_C0 needed for each RR_CD and P_C1 ----------------
#==============================================================================#
RR_CD       <- seq(1, 10, length.out = grid_size)
P_C1        <- seq(0, 50, length.out = grid_size)
P_C0_matrix <- outer(RR_CD, P_C1 / 100, function(RR_CD, P_C1) {
  P_C0 <- (P_C1 * (RR_CD - 1) + 1 - rr_confounded) /
    (rr_confounded * (RR_CD - 1))
  P_C0[P_C0 < 0 | P_C0 > 1] <- NA
  return(P_C0 * 100)
})

png(
  file.path(results_path, "Supplemental/eFigure_M5A_confounding_3D.png"),
  width  = 1200,
  height = 1000,
  res    = 150
)
draw_confounding_3d_plot(RR_CD = RR_CD, P_C1 = P_C1, P_C0_matrix = P_C0_matrix,
                         grid_size = grid_size)
dev.off()

#==============================================================================#
# 3. 2D plot with fixed P_C0 (eFigure M5B): RR_CD versus required P_C1 ---------
#==============================================================================#
P_C0            <- c(20, 40, 60, 80)
RR_CD           <- seq(1, 10, length.out = grid_size)

P_C0_labels     <- paste0("P_C0 = ", P_C0)
colours_by_P_C0 <- setNames(c("#1D9E75", "#378ADD", "#D85A30", "#8B0000"), P_C0_labels)

df_fixed_P_C0 <- map_dfr(P_C0, function(P_C0) {
  P_C1 <- (rr_confounded / rr_unconfounded * (P_C0 / 100 * (RR_CD - 1) + 1) -
             1) / (RR_CD - 1)
  return(tibble(
    RR_CD       = RR_CD,
    P_C1        = P_C1 * 100,
    P_C0_fixed    = factor(paste0("P_C0 = ", P_C0), levels = P_C0_labels)
  ))
}) %>%
  filter(P_C1 >= 0, P_C1 <= 100)

ref_df_fixed_P_C0 <- tibble(P_C0_fixed   = factor(P_C0_labels, levels = P_C0_labels),
                            yintercept = P_C0)

plot_fixed_P_C0 <- create_fixed_P_C0_plot(df_fixed_P_C0 = df_fixed_P_C0,
                                          colours_by_P_C0 = colours_by_P_C0,
                                          rr_confounded = rr_confounded,
                                          rr_unconfounded = rr_unconfounded)
plot_fixed_P_C0

ggsave(
  file.path(results_path, "Supplemental/eFigure_M5B_confounding_fixed_PC0.png"),
  plot   = plot_fixed_P_C0,
  width  = 8,
  height = 6,
  dpi    = 150
)

#==============================================================================#
# 4. 2D plot with fixed RR_CD (eFigure M5C): P_C0 versus required P_C1 ---------
#==============================================================================#
RR_CD         <- c(2, 3, 4, 5)
P_C0          <- seq(1, 99, length.out = grid_size)

RR_CD_labels  <- paste0("RR_CD = ", RR_CD)
colours_by_RR_CD <- setNames(c("#1D9E75", "#378ADD", "#D85A30", "#8B0000"),
                             RR_CD_labels)

df_fixed_RR_CD <- map_dfr(RR_CD, function(rr_cd) {
  P_C1 <- (rr_confounded / rr_unconfounded * (P_C0 / 100 * (rr_cd - 1) + 1) -
             1) / (rr_cd - 1)
  return(tibble(
    P_C0_fixed  = P_C0,
    P_C1 = P_C1 * 100,
    RR_CD = factor(paste0("RR_CD = ", rr_cd), levels = RR_CD_labels)
  ))
}) %>%
  filter(P_C1 >= 0, P_C1 <= 100)

plot_fixed_RR_CD <- create_fixed_RR_CD_plot(df_fixed_RR_CD = df_fixed_RR_CD,
                                            colours_by_RR_CD = colours_by_RR_CD,
                                            rr_confounded = rr_confounded,
                                            rr_unconfounded = rr_unconfounded)
plot_fixed_RR_CD

ggsave(
  file.path(results_path, "Supplemental/eFigure_M5C_confounding_fixed_RRCD.png"),
  plot   = plot_fixed_RR_CD,
  width  = 8,
  height = 6,
  dpi    = 150
)

#==============================================================================#
# 5. Worked examples -----------------------------------------------------------
#==============================================================================#

# example below the table, and the RR_CD needed to explain the observed RR
# away for combinations of P_C0 and P_C1 (examples in the text)
confounding_examples <- create_confounding_example_table(rr_confounded = rr_confounded,
                                                         rr_unconfounded = rr_unconfounded)

# save both examples to Excel (one sheet)
openxlsx::write.xlsx(
  confounding_examples,
  file = paste0(
    results_path,
    "Supplemental/eMethods_5_unmeasured_confounding_examples.xlsx"
  )
)
