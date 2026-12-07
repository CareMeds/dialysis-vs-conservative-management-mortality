################################################################################
#                                                                              #
#   Utils - plots.R                                                            #
#   Figures of the paper and supplement                                        #
#                                                                              #
################################################################################
#
#  Sections and functions
#    1. Eligibility criteria (01)
#        create_flow_chart() (eFig 2)
#    2. Weights (03)
#        create_histogram()
#    3. Descriptives (04)
#        create_time_to_dialysis_histogram() (eFig 6), love_plot() (eFig 5, 11)
#    4. ATE (05)
#        create_KM_plot(), create_figure_1() (Figure 1)
#    5. Time until dialysis (06)
#        create_state_prob_figure() (eFig 7)
#    6. Home time (07)
#        brace_path(), create_time_bar_figure() (Figure 2)
#    7. Continuous HTE (08)
#        create_risk_model_hr_plot() (eFig M3-1), calibration_plot(),
#        annotate_cal_plot(), save_cal_plot() (eFig M3-3),
#        create_histogram_stratified() (eFig 10), effect_plot(),
#        create_hte_effect_hist_plots(), create_hte_figure() (Figure 3)
#    8. Illustration of HTE measures (10)
#        plot_metric(), create_hte_illustration_figure() (eFig M4)
#    9. Unmeasured confounding (11)
#        draw_confounding_3d_plot(), create_fixed_P_C0_plot(),
#        create_fixed_RR_CD_plot() (eFig M5)
#    10. Positivity (12)
#        create_ps_distribution_plot(), create_ps_distribution_figure() (eFig
#        8), create_forest_plot_all_measures() (eFig 9)
#
################################################################################

#==============================================================================#
# 1. Eligibility criteria (01) -------------------------------------------------
#==============================================================================#

#------------------------------------------------------------------------------#
# create_flow_chart()
#   Flow chart of the cohort selection; counts: the 12 counts of the flow_chart
#   table of 01 in order (initial, six exclusions, eligible, no decision,
#   cohort, CM, dialysis).
#------------------------------------------------------------------------------#
create_flow_chart <- function(counts,
                              labels_excluded = c(
                                "eGFR \u2265 20",
                                "Age < 65 or 65 \u2264 age < 80 with Davies\ncomorbidity score < 2",
                                "At least one missing labs\u00b9",
                                "Previous dialysis or transplantation",
                                "HIV or dementia",
                                "In palliative care or in a nursing home"
                              ),
                              label_initial  = "Number of patients in Swedish Renal\nRegistry with eGFR measurements",
                              label_eligible = "Eligible patients\u00b2",
                              label_no_dec   = "No registered treatment choice",
                              label_cohort   = "Patients with registered treatment choice\u00b3",
                              label_cm       = "Conservative management",
                              label_dialysis = "Dialysis",
                              text_size = 4.2) {
  n <- format(counts, trim = TRUE, scientific = FALSE)
  
  # box positions (x 0-10, y 0-10); left column x 0-4.7, right column x 5.1-10
  lw <- 4.7
  rx <- 5.1
  rw <- 10
  xm <- lw / 2
  boxes <- data.frame(
    xmin = c(0, rx, 0, rx, 0, 0, rx),
    xmax = c(lw, rw, lw, rw, lw, lw, rw),
    ymin = c(9.2, 5.9, 4.65, 3.45, 2.25, 0, 0),
    ymax = c(10, 9.0, 5.45, 4.25, 3.05, 0.8, 0.8)
  )
  # one text line per box (number + label); the exclusion box has six rows
  ex_y <- c(8.75, 8.15, 7.55, 7.05, 6.55, 6.1)
  txt <- data.frame(
    x = c(0.15, rep(rx + 0.15, 6), 0.15, rx + 0.15, 0.15, 0.15, rx + 0.15),
    y = c(9.6, ex_y, 5.05, 3.85, 2.65, 0.4, 0.4),
    n = n,
    label = c(
      label_initial,
      labels_excluded,
      label_eligible,
      label_no_dec,
      label_cohort,
      label_cm,
      label_dialysis
    )
  )
  # lines without arrow head: the main column (in three parts) and the split to
  # the two arms
  xr <- (rx + rw) / 2
  lines <- data.frame(
    x = c(xm, xm, xm, xm),
    xend = c(xm, xm, xm, xr),
    y = c(9.2, 4.65, 2.25, 1.5),
    yend = c(5.6, 3.2, 1.5, 1.5)
  )
  # arrows: into the exclusion boxes, into the next box of the main column, into
  # the two arms
  arrows <- data.frame(
    x    = c(xm, xm, xm, xm, xm, xr),
    xend = c(rx, rx, xm, xm, xm, xr),
    y    = c(7.45, 3.85, 5.6, 3.2, 1.5, 1.5),
    yend = c(7.45, 3.85, 5.45, 3.05, 0.8, 0.8)
  )
  arrow_head <- ggplot2::arrow(length = grid::unit(0.18, "cm"), type = "closed")
  
  return(
    ggplot2::ggplot() +
      ggplot2::geom_rect(
        data = boxes,
        ggplot2::aes(
          xmin = xmin,
          xmax = xmax,
          ymin = ymin,
          ymax = ymax
        ),
        fill = "white",
        colour = "grey55",
        linewidth = 0.4
      ) +
      ggplot2::geom_segment(
        data = lines,
        ggplot2::aes(
          x = x,
          xend = xend,
          y = y,
          yend = yend
        ),
        colour = "grey45",
        linewidth = 0.4
      ) +
      ggplot2::geom_segment(
        data = arrows,
        ggplot2::aes(
          x = x,
          xend = xend,
          y = y,
          yend = yend
        ),
        colour = "grey45",
        linewidth = 0.4,
        arrow = arrow_head
      ) +
      ggplot2::geom_text(
        data = txt,
        ggplot2::aes(x = x, y = y, label = n),
        hjust = 0,
        vjust = 0.5,
        fontface = "bold",
        size = text_size
      ) +
      ggplot2::geom_text(
        data = txt,
        ggplot2::aes(
          x = x + 0.85,
          y = y,
          label = label
        ),
        hjust = 0,
        vjust = 0.5,
        lineheight = 0.95,
        size = text_size
      ) +
      ggplot2::coord_cartesian(
        xlim = c(0, 10),
        ylim = c(0, 10),
        expand = FALSE,
        clip = "off"
      ) +
      ggplot2::theme_void() +
      ggplot2::theme(
        plot.background = ggplot2::element_rect(fill = "white", colour = NA),
        plot.margin = ggplot2::margin(8, 8, 8, 8)
      )
  )
}

#==============================================================================#
# 2. Weights (03) --------------------------------------------------------------
#==============================================================================#

#------------------------------------------------------------------------------#
# create_histogram()
#   Histogram of the weights, used by create_weights(verbose = TRUE).
#------------------------------------------------------------------------------#
create_histogram <- function(x, title, bins = 50) {
  return(
    ggplot2::ggplot(data.frame(x = x), ggplot2::aes(x = x)) +
      ggplot2::geom_histogram(
        bins = bins,
        color = NA,
        fill = "grey40"
      ) +
      ggplot2::labs(title = title, x = "Weight", y = "Number of patients") +
      ggplot2::theme_minimal()
  )
}

#==============================================================================#
# 3. Descriptives (04) ---------------------------------------------------------
#==============================================================================#

#------------------------------------------------------------------------------#
# create_time_to_dialysis_histogram()
#   Histograms of the time until the first dialysis start (all dialysis, HD and
#   PD) in the dialysis group: panel A over the full follow-up, panel B zoomed
#   in on the time horizon. time_to_dialysis_long: one row per patient and type
#   (type, time_years).
#------------------------------------------------------------------------------#
create_time_to_dialysis_histogram <- function(time_to_dialysis_long, horizon_yrs) {
  time_hist <- ggplot2::ggplot(time_to_dialysis_long, ggplot2::aes(x = time_years,
                                                                   fill = type)) +
    ggplot2::geom_histogram(
      alpha = 0.6,
      binwidth = 1 / 12,
      boundary = 0,
      color = "white",
      linewidth = 0.1
    ) +
    ggplot2::facet_wrap(~ type) +
    ggplot2::scale_x_continuous(breaks = seq(0, max(
      time_to_dialysis_long$time_years, na.rm = TRUE
    ), by = 1)) +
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
      limit = c(0, horizon_yrs),
      breaks = seq(0, horizon_yrs, 0.5),
      labels = seq(0, horizon_yrs * 12, 6)
    ) +
    ggplot2::labs(
      tag = "B",
      title = paste0("Time until dialysis, zoomed in on first ", 
                     horizon_yrs, " years"),
      x = "Months"
    ) +
    ggplot2::theme(
      plot.tag = ggplot2::element_text(face = "bold"),
      plot.title = ggplot2::element_text(hjust = 0.5)
    )
  
  return(time_hist / time_hist_zoomed)
}

#------------------------------------------------------------------------------#
# love_plot()
#   Love plot comparing the SMDs before and after weighting (one column per
#   SMD_names).
#------------------------------------------------------------------------------#
love_plot <- function(SMDs_dt,
                      SMD_names,
                      plotColors,
                      xlab_title = "Standardized mean difference",
                      xmax,
                      titleSize = 22,
                      TextSize = 26) {
  # make one love plot
  love.plot <- ggplot2::ggplot(data = SMDs_dt, ggplot2::aes(y = factor(rownames(SMDs_dt), levels = rev(
    rownames(SMDs_dt)
  )))) +
    ggplot2::geom_vline(xintercept = 0, linetype = "solid") +
    ggplot2::geom_vline(xintercept = 0.1, linetype = "dashed") +
    ggplot2::geom_point(x = SMDs_dt[, SMD_names[1]],
                        colour = plotColors[1],
                        size = 4) +
    ggplot2::geom_point(x = SMDs_dt[, SMD_names[2]],
                        colour = plotColors[2],
                        size = 4) +
    ggplot2::xlab(xlab_title) +
    ggplot2::ylab("") +
    ggplot2::scale_x_continuous(limits = c(0, max(max(SMDs_dt), xmax)), breaks =
                                  seq(0, max(max(SMDs_dt), xmax), 0.1)) +
    ggplot2::theme_classic() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        hjust = 0.5,
        face = "bold",
        size = titleSize
      ),
      text = ggplot2::element_text(size = TextSize),
      axis.ticks.y = ggplot2::element_blank(),
      axis.line.y = ggplot2::element_blank(),
      legend.title = ggplot2::element_blank()
    )
  
  if (length(SMD_names) == 4) {
    love.plot <- love.plot +
      ggplot2::geom_point(x = SMDs_dt[, SMD_names[3]],
                          colour = plotColors[1],
                          size = 4) +
      ggplot2::geom_point(x = SMDs_dt[, SMD_names[4]],
                          colour = plotColors[2],
                          size = 4)
  }
  return(love.plot)
}

#==============================================================================#
# 4. ATE (05) ------------------------------------------------------------------
#==============================================================================#

#------------------------------------------------------------------------------#
# create_KM_plot()
#   (Weighted) Kaplan-Meier plot with the effect measures and a numbers-at-risk
#   table.
#------------------------------------------------------------------------------#
create_KM_plot <- function(data,
                           trt_var,
                           event_var,
                           time2event_var,
                           w_meth,
                           out_est,
                           horizon,
                           days_per_month = 30.44,
                           unit = "months",
                           manual_colors,
                           trt_labels = c("trt=0", "trt=1"),
                           show_censoring = TRUE,
                           # show censoring ticks?
                           # tick height (in survival probability units)
                           censor_height = 0.03,
                           # tick line width in mm (increase if too faint)
                           censor_linewidth = 0.4,
                           # tick transparency (1 = opaque)
                           censor_alpha = 0.9,
                           # max. characters per line in risk-table labels
                           label_width = 13,
                           font_family = "sans") {
  # extract data from out_est
  plot_data <- data.table(
    time = out_est$est_full$time,
    strata = factor(c(rep(
      0, length(out_est$est_full$time)
    ), rep(
      1, length(out_est$est_full$time)
    )), levels = c(0, 1)),
    surv = c(1 - out_est$est_full$R0, 1 - out_est$est_full$R1),
    lower = c(
      1 - out_est$est_CI_full |>
        dplyr::filter(name == "conf.low") |>
        dplyr::pull(R0),
      1 - out_est$est_CI_full |>
        dplyr::filter(name == "conf.low") |>
        dplyr::pull(R1)
    ),
    upper = c(
      1 - out_est$est_CI_full |>
        dplyr::filter(name == "conf.high") |>
        dplyr::pull(R0),
      1 - out_est$est_CI_full |>
        dplyr::filter(name == "conf.high") |>
        dplyr::pull(R1)
    )
  )
  
  # get location for censoring, and risk table
  model_formula <- as.formula(paste0(
    "survival::Surv(",
    time2event_var,
    ", ",
    event_var,
    ") ~ ",
    trt_var
  ))
  
  # define weights
  if (w_meth == "unweighted") {
    weights <- rep(1, nrow(data))
  } else{
    weights <- data[[paste0("sw_", w_meth)]]
  }
  
  # Create a list of arguments for the survfit call
  keep <- weights > 0
  fit_args <- list(
    formula = model_formula,
    data = data[keep],
    robust = TRUE,
    weights = weights[keep]
  )
  
  # Use do.call to ensure the function call is constructed correctly
  KM_fit <- do.call(survival::survfit, fit_args)
  KM_curve <- summary(KM_fit, times = unique(plot_data$time))
  
  # censoring data
  censor_dt <- data.table(
    time = KM_curve$time,
    strata = factor(as.numeric(KM_curve$strata) - 1, levels = c(0, 1)),
    surv = KM_curve$surv,
    n.censor = KM_curve$n.censor
  )
  censor_data <- censor_dt[n.censor > 0]
  
  # ---- shared style: same font, size and color for plot and table ----
  base_size <- 14
  # = size of the axis labels (theme_minimal: rel(0.8))
  txt_size  <- base_size * 0.8
  # one text color for axes, legend, title and table
  txt_col   <- "black"
  x_breaks  <- seq(0, horizon, by = 365 / 2)  # every 6 months
  x_expand  <- ggplot2::expansion(mult = 0.03)
  
  # legend inside the plot (lower left is empty); use 'inside' if ggplot2 >= 3.5
  legend_theme <- if (utils::packageVersion("ggplot2") >= "3.5.0") {
    ggplot2::theme(legend.position = "inside",
                   legend.position.inside = c(0.02, 0.03))
  } else {
    ggplot2::theme(legend.position = c(0.02, 0.03))
  }
  
  # create plot
  KM_plot <- ggplot2::ggplot(
    plot_data,
    ggplot2::aes(
      x = time,
      y = surv,
      color = strata,
      fill = strata,
      linetype = strata
    )
  ) +
    ggplot2::geom_line(linewidth = 1) +
    pammtools::geom_stepribbon(
      ggplot2::aes(ymin = lower, ymax = upper),
      alpha = 0.2,
      # Transparency for the shading
      color = NA   # Remove the outline from the ribbon itself
    )
  
  # censoring ticks: thin and light (turn off with show_censoring = FALSE)
  if (show_censoring) {
    KM_plot <- KM_plot +
      # vertical segments instead of point symbols: the width is set directly
      # by linewidth, so it does not depend on the symbol/font rendering
      ggplot2::geom_segment(
        data = censor_data,
        ggplot2::aes(
          x = time,
          xend = time,
          # clamp to 0-1 so no tick falls outside
          # the y-scale limits
          y = pmax(surv - censor_height / 2, 0),
          yend = pmin(surv + censor_height / 2, 1)
        ),
        linewidth = censor_linewidth,
        alpha = censor_alpha,
        show.legend = FALSE
      )
  }
  
  KM_plot <- KM_plot +
    # y title at the top left (horizontal), same left edge as the risk table
    ggplot2::labs(x = paste0("Time (", unit, ")"),
                  y = NULL,
                  title = "Survival probability (%)") +
    ggplot2::theme_minimal(base_size = base_size, base_family = font_family) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        size = txt_size,
        color = txt_col,
        hjust = 0,
        margin = ggplot2::margin(b = 8)
      ),
      plot.title.position = "plot",
      axis.text = ggplot2::element_text(color = txt_col),
      axis.title = ggplot2::element_text(color = txt_col),
      legend.text = ggplot2::element_text(color = txt_col, size = txt_size),
      legend.title = ggplot2::element_blank(),
      legend.justification = c(0, 0),
      legend.background = ggplot2::element_blank(),
      legend.key.height = grid::unit(0.9, "lines"),
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      axis.line = ggplot2::element_line(color = "black", linewidth = 0.25),
      axis.ticks = ggplot2::element_line(color = "black", linewidth = 0.25),
      axis.ticks.length = grid::unit(2, "pt"),
      plot.background = ggplot2::element_rect(fill = "white", color = NA)
    ) +
    legend_theme +
    ggplot2::scale_y_continuous(
      limits = c(0, 1),
      breaks = seq(0, 1, by = 0.1),
      labels = seq(0, 100, by = 10),
      expand = c(0, 0)
    ) +
    ggplot2::scale_x_continuous(
      breaks = x_breaks,
      labels = function(x)
        return(round(x / days_per_month)),
      # days -> months
      expand = x_expand
    ) +
    ggplot2::coord_cartesian(xlim = c(0, horizon)) +
    # reverse = TRUE: same order as the risk table (Dialysis on top, CM below)
    ggplot2::scale_color_manual(
      labels = trt_labels,
      values = manual_colors,
      guide = ggplot2::guide_legend(reverse = TRUE)
    ) +
    ggplot2::scale_fill_manual(guide = "none", values = manual_colors) +
    ggplot2::scale_linetype_manual(guide = "none", values = c("solid", "solid"))
  
  # find numbers at risk at each time point of interest
  KM_table <- summary(KM_fit, times = x_breaks)
  risk_table <- data.table(
    time = KM_table$time,
    # in days: same x-axis as the KM plot
    strata = factor(as.numeric(KM_table$strata) - 1, levels = c(0, 1)),
    n.risk = round(KM_table$n.risk)  # after weighting might not be integer
  )
  
  # row labels: drop underscores, wrap long labels over two lines, color via
  # HTML
  wrap_label <- function(x) {
    x <- gsub("_", " ", x)
    return(paste(strwrap(x, width = label_width), collapse = "<br>"))
  }
  colored_labels <- paste0(
    "<span style='color:",
    manual_colors[1:2],
    "'>",
    vapply(trt_labels, wrap_label, character(1)),
    "</span>"
  )
  
  # create table
  KM_table <- ggplot2::ggplot(risk_table, ggplot2::aes(x = time, y = strata, label = n.risk)) +
    ggplot2::geom_text(size = txt_size / ggplot2::.pt,
                       color = txt_col,
                       family = font_family) +
    ggplot2::scale_x_continuous(breaks = x_breaks, expand = x_expand) +
    # extra space above/below so the rows are further apart
    ggplot2::scale_y_discrete(labels = colored_labels, expand = ggplot2::expansion(add = 0.8)) +
    ggplot2::coord_cartesian(xlim = c(0, horizon), clip = "off") +
    ggplot2::labs(title = "Number at risk") +
    ggplot2::theme_void(base_size = base_size, base_family = font_family) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        size = txt_size,
        color = txt_col,
        face = "bold",
        hjust = 0
      ),
      plot.title.position = "plot",
      # left-aligned labels, with padding between label and numbers
      axis.text.y = ggtext::element_markdown(
        size = txt_size,
        color = txt_col,
        hjust = 0,
        halign = 0,
        lineheight = 1,
        margin = ggplot2::margin(r = 10)
      ),
      plot.background = ggplot2::element_rect(fill = "white", color = NA)
    )
  
  return(list(KM_plot = KM_plot, KM_table = KM_table))
}

#------------------------------------------------------------------------------#
# create_figure_1()
#   Figure 1: Kaplan-Meier curves (IPTW) above the numbers at risk
#   (unweighted); patchwork aligns the panels of the plot and the risk table.
#------------------------------------------------------------------------------#
create_figure_1 <- function(KM_plot, KM_table) {
  return(KM_plot / KM_table + patchwork::plot_layout(heights = c(4, 1.4)))
}

#==============================================================================#
# 5. Time until dialysis (06) --------------------------------------------------
#==============================================================================#

#------------------------------------------------------------------------------#
# create_state_prob_figure()
#   eFigure 7: left the state probabilities (alive dialysis-free, dialysis,
#   death) with 95% CIs and, at the horizon, the probabilities and restricted
#   mean times in months; right the stacked state probabilities. state_prob_df:
#   one row per time and state (time in years, state_prob, CI); RMST_lower /
#   RMST_upper: CIs of the restricted mean times (bootstrap).
#------------------------------------------------------------------------------#
create_state_prob_figure <- function(state_prob_df,
                                     state_prob_result,
                                     RMST_lower,
                                     RMST_upper,
                                     manual_colors,
                                     horizon_yrs) {
  ## Left: state probability curves ----------------------------------------------
  state_colors <- c(manual_colors[3], manual_colors[2], manual_colors[1])
  state_prob_curves_plot <- ggplot2::ggplot(state_prob_df,
                                            ggplot2::aes(
                                              x = time,
                                              y = state_prob,
                                              fill = Event,
                                              color = Event
                                            )) +
    ggplot2::geom_line(linewidth = 1) +
    ggplot2::geom_ribbon(
      ggplot2::aes(
        ymin = state_prob_lower,
        ymax = state_prob_upper,
        group = Event,
        fill = Event
      ),
      alpha = 0.2,
      colour = NA
    ) +
    ggplot2::scale_fill_manual(
      values = c(
        "Event_free" = state_colors[1],
        "Dialysis" = state_colors[2],
        "Death" = state_colors[3]
      )
    ) +
    ggplot2::scale_color_manual(
      labels = c("Alive dialysis-free", "Dialysis", "Death"),
      values = c(
        "Event_free" = state_colors[1],
        "Dialysis" = state_colors[2],
        "Death" = state_colors[3]
      ),
      breaks = c("Event_free", "Dialysis", "Death")
    ) +
    ggplot2::guides(color = ggplot2::guide_legend(override.aes = list(fill = NA)),
                    fill = "none") +
    ggplot2::scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                                breaks = seq(0, 1, by = 0.1)) +
    ggplot2::theme_minimal() +
    ggplot2::labs(x = "Time (years)", y = "Probability (%)", color = "Transition") +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.title = ggplot2::element_blank()
    ) +
    ggplot2::annotate(
      "text",
      x = 0.5,
      y = 1,
      label = paste0(
        "At ",
        horizon_yrs,
        " years\nAlive dialysis-free\nDialysis\nDeath"
      ),
      hjust = 0,
      vjust = 1,
      size = 3
    ) +
    ggplot2::annotate(
      "text",
      x = 1.1,
      y = 1,
      label = paste0(
        "%, 95% CI\n",
        fmt(
          x = as.numeric(
            state_prob_df |>
              dplyr::filter(Event == "Event_free" &
                              time == horizon_yrs) |>
              dplyr::select(state_prob)
          ) * 100,
          digits = 1
        ),
        " (",
        fmt(
          x = as.numeric(
            state_prob_df |>
              dplyr::filter(Event == "Event_free" &
                              time == horizon_yrs) |>
              dplyr::select(state_prob_lower)
          ) * 100,
          digits = 1
        ),
        ", ",
        fmt(
          x = as.numeric(
            state_prob_df |>
              dplyr::filter(Event == "Event_free" &
                              time == horizon_yrs) |>
              dplyr::select(state_prob_upper)
          ) * 100,
          digits = 1
        ),
        ")\n",
        fmt(
          x = as.numeric(
            state_prob_df |>
              dplyr::filter(Event == "Dialysis" &
                              time == horizon_yrs) |>
              dplyr::select(state_prob)
          ) * 100,
          digits = 1
        ),
        " (",
        fmt(
          x = as.numeric(
            state_prob_df |>
              dplyr::filter(Event == "Dialysis" &
                              time == horizon_yrs) |>
              dplyr::select(state_prob_lower)
          ) * 100,
          digits = 1
        ),
        ", ",
        fmt(
          x = as.numeric(
            state_prob_df |>
              dplyr::filter(Event == "Dialysis" &
                              time == horizon_yrs) |>
              dplyr::select(state_prob_upper)
          ) * 100,
          digits = 1
        ),
        ")\n",
        fmt(
          x = as.numeric(
            state_prob_df |>
              dplyr::filter(Event == "Death" &
                              time == horizon_yrs) |>
              dplyr::select(state_prob)
          ) * 100,
          digits = 1
        ),
        " (",
        fmt(
          x = as.numeric(
            state_prob_df |>
              dplyr::filter(Event == "Death" &
                              time == horizon_yrs) |>
              dplyr::select(state_prob_lower)
          ) * 100,
          digits = 1
        ),
        ", ",
        fmt(
          x = as.numeric(
            state_prob_df |>
              dplyr::filter(Event == "Death" &
                              time == horizon_yrs) |>
              dplyr::select(state_prob_upper)
          ) * 100,
          digits = 1
        ),
        ")"
      ),
      hjust = 0,
      vjust = 1,
      size = 3
    ) +
    ggplot2::annotate(
      "text",
      x = 1.6,
      y = 1,
      label = paste0(
        "months, 95% CI\n",
        fmt(x = state_prob_result$RMST$RMST_11, digits = 1),
        " (",
        fmt(x = RMST_lower[1], digits = 1),
        ", ",
        fmt(x = RMST_upper[1], digits = 1),
        ")\n",
        fmt(x = state_prob_result$RMST$RMST_12, digits = 1),
        " (",
        fmt(x = RMST_lower[2], digits = 1),
        ", ",
        fmt(x = RMST_upper[2], digits = 1),
        ")\n",
        fmt(x = state_prob_result$RMST$RMST_13, digits = 1),
        " (",
        fmt(x = RMST_lower[3], digits = 1),
        ", ",
        fmt(x = RMST_upper[3], digits = 1),
        ")"
      ),
      hjust = 0,
      vjust = 1,
      size = 3
    )

  ## Right: stacked state probabilities ------------------------------------------
  # Long format for stacked plot
  state_prob_long <- state_prob_df[, 1:3] |>
    tidyr::pivot_longer(cols = state_prob,
                        names_to = "State",
                        values_to = "Probability") |>
    dplyr::mutate(Event = factor(Event, levels = c("Dialysis", "Event_free", "Death")))
  state_prob_stacked_plot <- ggplot2::ggplot(state_prob_long,
                                             ggplot2::aes(x = time, y = Probability, fill = Event)) +
    ggplot2::geom_area(color = "black",
                       linewidth = 0.2,
                       alpha = 0.8) +
    ggplot2::scale_fill_manual(
      values = c(
        "Event_free" = state_colors[1],
        "Dialysis" = state_colors[2],
        "Death" = state_colors[3]
      ),
      labels = c("Dialysis", "Alive dialysis-free", "Death")
    ) +
    ggplot2::scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                                breaks = seq(0, 1, by = 0.1)) +
    ggplot2::labs(x = "Time (years)") +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.title.y = ggplot2::element_blank(),
      legend.position = "bottom",
      # move legend below plot
      legend.direction = "horizontal",
      # horizontal layout
      legend.title = ggplot2::element_blank()
    )
  
  # plots side by side
  return(gridExtra::grid.arrange(state_prob_curves_plot, state_prob_stacked_plot, ncol = 2))
}

#==============================================================================#
# 6. Home time (07) ------------------------------------------------------------
#==============================================================================#

#------------------------------------------------------------------------------#
# brace_path()
#   Curly brace (accolade) as a path along x0..x1 next to a bar edge at y0. side
#   = +1 draws it above the edge (tip pointing up), -1 below. rx (x units) and
#   ry (y units) set the size of the rounded corners; narrow segments get a
#   smaller rx.
#------------------------------------------------------------------------------#
brace_path <- function(x0,
                       x1,
                       y0,
                       side,
                       rx_max = 0.35,
                       ry = 0.05,
                       n = 12) {
  w  <- x1 - x0
  rx <- min(rx_max, w / 4)
  xm <- (x0 + x1) / 2
  th <- seq(0, pi / 2, length.out = n)
  lx <- c(x0 + rx - rx * cos(th), xm - rx + rx * sin(th))
  ly <- c(y0 + side * ry * sin(th), y0 + side * (2 * ry - ry * cos(th)))
  return(data.frame(x = c(lx, rev(2 * xm - lx)), y = c(ly, rev(ly))))
}

#------------------------------------------------------------------------------#
# create_time_bar_figure()
#   Figure 2 (months at home / in-center / dead) from the bootstrap results: CM
#   bar, dialysis bar and a bar splitting dialysis home time into before / after
#   dialysis start. Dead = horizon_days - days alive (not total_months *
#   days_per_month, which adds 0.56 day). Returns a ggplot.
#------------------------------------------------------------------------------#
create_time_bar_figure <- function(estimate_ci_dt,
                                   bootstrap_dt,
                                   days_per_patient,
                                   days_per_month = 30.44,
                                   state_cols,
                                   state_colors,
                                   adjustment_level = "Adjusted for confounding and censoring",
                                   total_months = 24,
                                   horizon_days = total_months / 12 * 365,
                                   arm_names = c(`1` = "Choose dialysis", `0` = "Choose conservative<br>management"),
                                   legend_labels = c("Alive at home", "Alive in-center", "Dead"),
                                   text_size = 4.2,
                                   bar_height = 0.62,
                                   bar_gap_main = 0.5,
                                   bar_gap_brace = 0.4,
                                   legend_size = 1.2,
                                   ci_caption = FALSE,
                                   check_ci = TRUE) {
  # component names
  c_home_total  <- "Total time at home"
  c_home_before <- "Time at home before dialysis"
  c_home_after  <- "Time at home after dialysis"
  c_center      <- "Total time in-center"
  c_death       <- "Death"
  
  # colours: "after dialysis" is a lighter (opaque) version of the same colour
  # (55% colour, 45% white)
  lighten <- function(col) {
    return(grDevices::rgb(t(
      0.55 * grDevices::col2rgb(col) + 0.45 * 255
    ), maxColorValue = 255))
  }
  green <- state_colors[["At home"]]
  blue  <- state_colors[["Hospitalization"]]
  # names = components in stacking order (left to right within a bar)
  colors_all <- c(
    setNames(green, c_home_total),
    setNames(green, c_home_before),
    setNames(lighten(col = green), c_home_after),
    setNames(blue, c_center),
    setNames(state_colors[["Death"]], c_death)
  )
  bar_colors <- colors_all[c(c_home_before, c_home_after, c_home_total, c_center, c_death)]
  
  # estimates: one column per state (days) at the point estimate and per
  # bootstrap replicate; every component is a function of those columns, so its
  # CI is taken within each replicate
  alive_states <- setdiff(state_cols, "Death")
  arms <- c("1", "0")
  pt_wide  <- data.table::dcast(estimate_ci_dt[adjustment == adjustment_level &
                                                 as.character(trt) %in% arms], trt ~ state, value.var = "estimate")
  rep_wide <- data.table::dcast(bootstrap_dt[adjustment == adjustment_level &
                                               as.character(trt) %in% arms], b + trt ~ state, value.var = "value")
  pt_wide[, trt := as.character(trt)]
  rep_wide[, trt := as.character(trt)]
  
  # months for one component: f() takes a table with the state columns (days),
  # returns days. Also returns the mean / median of the bootstrap replicates for
  # the CI check
  component_row <- function(trt_value, component, f) {
    p <- pt_wide[trt == trt_value]
    r <- rep_wide[trt == trt_value]
    boot <- f(r) / days_per_month
    return(
      data.table::data.table(
        trt = trt_value,
        component = component,
        value = f(p) / days_per_month,
        lower = quantile(boot, 0.025, na.rm = TRUE, names = FALSE),
        upper = quantile(boot, 0.975, na.rm = TRUE, names = FALSE),
        boot_mean = mean(boot, na.rm = TRUE),
        boot_median = median(boot, na.rm = TRUE),
        n_boot = sum(!is.na(boot))
      )
    )
  }
  # days at home
  f_home_total  <- function(d)
    return(d[["Time at home"]])
  # in-center days
  f_center      <- function(d)
    return(d[["In-center"]])
  # days alive: sum of the states other than death
  f_alive       <- function(d)
    return(rowSums(as.matrix(d[, ..alive_states])))
  # days dead: horizon minus days alive
  f_death       <- function(d)
    return(horizon_days - f_alive(d = d))
  # after the start of dialysis: home = days after start - in-center days after
  # start (includes days at home while on HD/PD outside the in-center
  # sessions/visits); before = total - after, so before + after add up exactly
  # to the total
  f_home_after  <- function(d)
    return(d[["Days after dialysis"]] - d[["In-center after dialysis"]])
  # days at home before the start of dialysis
  f_home_before <- function(d)
    return(f_home_total(d = d) - f_home_after(d = d))
  
  # the three components shared by all versions, for both arms
  base_dt <- data.table::rbindlist(lapply(arms, function(tv)
    return(
      rbind(
        component_row(
          trt_value = tv,
          component = c_home_total,
          f = f_home_total
        ),
        component_row(
          trt_value = tv,
          component = c_center,
          f = f_center
        ),
        component_row(
          trt_value = tv,
          component = c_death,
          f = f_death
        )
      )
    )))
  # dialysis arm: home time split before / after the start of dialysis
  home_split_dt <- rbind(
    component_row(
      trt_value = "1",
      component = c_home_before,
      f = f_home_before
    ),
    component_row(
      trt_value = "1",
      component = c_home_after,
      f = f_home_after
    )
  )
  
  # check where each point estimate lies within its percentile CI (0 = lower, 1
  # = upper limit); near one end suggests bootstrap bias (e.g. fewer imputations
  # in the replicates)
  ci_check <- rbind(base_dt, home_split_dt)[, .(
    arm = ifelse(trt == "1", "dialysis", "conservative"),
    component,
    estimate = value,
    lower,
    upper,
    boot_mean,
    boot_median,
    bias = boot_mean - value,
    position = (value - lower) / (upper - lower),
    n_boot
  )]
  ci_check[, flag := position < 0.15 | position > 0.85]
  if (check_ci) {
    cat("\nCheck of point estimates versus percentile bootstrap CIs (months):\n")
    print(ci_check[, lapply(.SD, function(x)
      if (is.numeric(x))
        return(round(x, 2))
      else
        return(x))])
    if (any(ci_check$flag)) {
      message(
        "Point estimate lies in the outer 15% of its bootstrap CI for: ",
        paste(ci_check[flag == TRUE, paste0(component, " (", arm, ")")], collapse = "; "),
        ". Check that estimate and replicates come from the same procedure (same number of ",
        "imputations, same estimator) before reporting."
      )
    }
  }
  
  # axis labels: bold name, sample size in grey below it
  n_dt <- data.table::as.data.table(days_per_patient)[, .(n = .N), by = .(trt = as.character(trt))]
  # text in grey (HTML)
  grey_txt <- function(x)
    return(paste0("<span style='color:#6B6B6B'>", x, "</span>"))
  # axis label of an arm: bold name, sample size in grey below it
  arm_label <- function(trt_value) {
    return(paste0("<b>", arm_names[[trt_value]], "</b><br>", grey_txt(x = paste0(
      "N = ", format(n_dt[trt == trt_value, n], big.mark = ",", trim = TRUE)
    ))))
  }
  
  # ---- layout: conservative management / dialysis / time at home split ----------------
  y_split <- 1
  y_dial  <- y_split + bar_height + bar_gap_brace
  y_cm    <- y_dial  + bar_height + bar_gap_main
  h <- bar_height / 2
  bar_dt <- rbind(base_dt[, .(
    trt,
    component,
    value,
    lower,
    upper,
    y = ifelse(trt == "1", y_dial, y_cm),
    y_label = sapply(trt, arm_label),
    connect = TRUE
  )], home_split_dt[, .(
    trt,
    component,
    value,
    lower,
    upper,
    y = y_split,
    y_label = paste0(
      "<b>Time at home</b><br>",
      grey_txt(x = "choose dialysis group")
    ),
    connect = FALSE
  )])
  bar_dt[, side := ifelse(y == y_cm, 1, -1)]
  # connector groups: the parts of the time at home count as one segment
  bar_dt[, connector_group := data.table::fcase(
    grepl("home", component),
    "home",
    grepl("in-center", component),
    "center",
    default = "death"
  )]
  
  # one brace under the home segment of the dialysis bar (pointing at the split
  # bar), and the names of the two parts under the split bar
  home_total_dial <- base_dt[trt == "1" &
                               component == c_home_total, value]
  v_before <- home_split_dt[component == c_home_before, value]
  v_after  <- home_split_dt[component == c_home_after, value]
  braces_extra <- data.frame(
    x0 = 0,
    x1 = home_total_dial,
    y = y_dial - h - 0.05,
    side = -1
  )
  segment_labels <- data.frame(
    x = c(v_before / 2, v_before + v_after / 2),
    y = y_split - h - 0.1,
    label = c("Before dialysis start", "After dialysis start")
  )
  
  n_boot <- max(ci_check$n_boot)
  caption <- if (ci_caption) {
    sprintf(
      paste0(
        "Point estimates from the full cohort; 95%% confidence intervals are ",
        "percentile intervals from %s bootstrap replicates."
      ),
      format(n_boot, big.mark = ",")
    )
  } else
    NULL
  
  ## Draw the bars --------------------------------------------------------------
  # horizontal stacked bars of mean months per component (adding up to
  # total_months), with numbers inside or (narrow segments) outside with a
  # leader line, dashed connectors, the brace and the segment text. bar_dt: one
  # row per bar x component (y, component, value, CI, side)
  component_colors <- bar_colors
  small_threshold  <- 1.8                    # narrower segments: label outside
  base_size        <- 13
  min_label_dx     <- 4                      # min distance between outside labels
  label_gap        <- 0.08
  label_height     <- 0.09 * text_size
  level_step       <- label_height + 0.03
  x_break_by       <- 6
  axis_colour      <- "grey30"
  legend_title     <- NULL
  legend_nrow      <- 1
  legend_breaks    <- c(c_home_total, c_center, c_death)
  x_title          <- "Months"
  
  dt <- data.table::copy(data.table::as.data.table(bar_dt))
  dt[, component := factor(component, levels = names(component_colors))]
  if (!"bar_height" %in% names(dt))
    dt[, bar_height := bar_height]
  if (!"connector_group" %in% names(dt))
    dt[, connector_group := as.character(component)]
  if (!"connect" %in% names(dt))
    dt[, connect := TRUE]
  data.table::setorder(dt, -y, component)
  
  # segment limits within each bar
  dt[, xmax := cumsum(value), by = y]
  dt[, xmin := xmax - value]
  dt[, xmid := (xmin + xmax) / 2]
  dt[, h := bar_height / 2]
  
  # dark text on light fills, white on dark fills
  lum <- function(col) {
    rgb <- grDevices::col2rgb(col) / 255
    return(0.2126 * rgb[1, ] + 0.7152 * rgb[2, ] + 0.0722 * rgb[3, ])
  }
  dt[, text_col := ifelse(lum(col = component_colors[as.character(component)]) < 0.55, "white", "black")]
  
  # narrow segments get their label outside the bar
  dt[, outside := value < small_threshold]
  
  # labels: bold estimate + CI on the next line; narrow segments get one line
  # outside the bar
  dt[, label := ifelse(
    outside,
    sprintf("%.1f (%.1f, %.1f)", value, lower, upper),
    sprintf("<b>%.1f</b><br>(%.1f, %.1f)", value, lower, upper)
  )]
  dt[, lab_h := ifelse(outside, 0.55 * label_height, label_height)]
  
  # stagger overlapping outside labels (same bar, same side) over levels 0, 1,
  # 2, ...
  dt[, level := 0L]
  for (key in unique(dt[outside == TRUE, paste(y, side)])) {
    idx <- which(dt$outside & paste(dt$y, dt$side) == key)
    idx <- idx[order(dt$xmid[idx])]
    # x of the last label on each level
    last_x <- numeric(0)
    for (i in idx) {
      lv <- 0L
      while (lv < length(last_x) &&
             dt$xmid[i] - last_x[lv + 1] < min_label_dx)
        lv <- lv + 1L
      last_x[lv + 1] <- dt$xmid[i]
      data.table::set(dt, i, "level", lv)
    }
  }
  
  # geometry of the outside labels
  dt[, y_tip := y + side * h]
  dt[, lab_y := y_tip + side * (0.2 + level * level_step)]
  # leader lines stop label_gap short of the label so they never touch the text
  dt[, leader_end := lab_y - side * label_gap]
  
  # extra braces (e.g. one brace under a whole segment)
  extra_brace_dt <- NULL
  if (!is.null(braces_extra) && nrow(braces_extra) > 0) {
    extra_brace_dt <- data.table::rbindlist(lapply(seq_len(nrow(braces_extra)), function(i) {
      b <- brace_path(
        x0 = braces_extra$x0[i],
        x1 = braces_extra$x1[i],
        y0 = braces_extra$y[i],
        side = braces_extra$side[i],
        rx_max = 0.6,
        ry = 0.09
      )
      b$id <- i
      return(b)
    }))
  }
  
  # leader lines from the bar / brace tip to the label
  leader_dt <- dt[outside == TRUE]
  
  # dashed connectors between boundaries of neighbouring (connecting) bars
  connect_dt <- NULL
  cdt <- dt[connect == TRUE]
  ys <- sort(unique(cdt$y), decreasing = TRUE)
  if (length(ys) > 1) {
    grp_order <- unique(dt[order(as.integer(component)), connector_group])
    bnd <- cdt[, .(boundary = max(xmax), h = h[1]), by = .(y, connector_group)]
    bnd <- bnd[connector_group != grp_order[length(grp_order)]]
    bnd[, row := match(y, ys)]
    connect_dt <- merge(
      bnd,
      data.table::copy(bnd)[, row := row - 1],
      by = c("row", "connector_group"),
      suffixes = c("_top", "_bottom")
    )
  }
  
  bar_arms <- unique(dt[, .(y, y_label)])
  data.table::setorder(bar_arms, y)
  
  # panel limits: exactly as much room as the bars and their outside labels need
  out <- dt[outside == TRUE]
  lo <- min(c(dt$y - dt$h, out[side == -1, lab_y - lab_h]))
  hi <- max(c(dt$y + dt$h, out[side == 1, lab_y + lab_h]))
  if (!is.null(segment_labels))
    lo <- min(lo, segment_labels$y - 0.55 * label_height)
  ylim <- c(lo - 0.08, hi + 0.06)
  
  p <- ggplot2::ggplot()
  if (!is.null(connect_dt) && nrow(connect_dt) > 0) {
    p <- p + ggplot2::geom_segment(
      data = connect_dt,
      ggplot2::aes(
        x = boundary_top,
        xend = boundary_bottom,
        y = y_top - h_top,
        yend = y_bottom + h_bottom
      ),
      linetype = "dashed",
      colour = "grey70",
      linewidth = 0.3
    )
  }
  p <- p +
    ggplot2::geom_rect(
      data = dt,
      ggplot2::aes(
        xmin = xmin,
        xmax = xmax,
        ymin = y - h,
        ymax = y + h,
        fill = component
      ),
      colour = "white",
      linewidth = 0.4
    )
  
  # numbers inside the segments
  no_pad <- grid::unit(rep(0, 4), "pt")
  inside_dt <- dt[outside == FALSE]
  if (nrow(inside_dt) > 0) {
    p <- p + ggtext::geom_richtext(
      data = inside_dt,
      ggplot2::aes(
        x = xmid,
        y = y,
        label = label,
        colour = text_col
      ),
      size = text_size,
      lineheight = 0.95,
      fill = NA,
      label.colour = NA,
      label.padding = no_pad,
      label.margin = no_pad
    ) +
      ggplot2::scale_colour_identity()
  }
  
  # braces, leader lines and outside labels
  if (!is.null(extra_brace_dt)) {
    p <- p + ggplot2::geom_path(
      data = extra_brace_dt,
      ggplot2::aes(x = x, y = y, group = id),
      colour = "grey40",
      linewidth = 0.4
    )
  }
  if (nrow(leader_dt) > 0) {
    p <- p + ggplot2::geom_segment(
      data = leader_dt,
      ggplot2::aes(
        x = xmid,
        xend = xmid,
        y = y_tip,
        yend = leader_end
      ),
      colour = "grey30",
      linewidth = 0.3
    )
  }
  if (nrow(out) > 0) {
    p <- p + ggtext::geom_richtext(
      data = out,
      ggplot2::aes(
        x = xmid,
        y = lab_y,
        label = label,
        vjust = ifelse(side > 0, 0, 1)
      ),
      size = text_size,
      lineheight = 0.95,
      colour = "black",
      fill = NA,
      label.colour = NA,
      label.padding = no_pad,
      label.margin = no_pad
    )
  }
  if (!is.null(segment_labels)) {
    p <- p + ggplot2::geom_text(
      data = segment_labels,
      ggplot2::aes(x = x, y = y, label = label),
      vjust = 1,
      size = text_size,
      colour = "grey20"
    )
  }
  
  p <- p +
    ggplot2::scale_fill_manual(
      values = component_colors,
      name = legend_title,
      limits = names(component_colors)[names(component_colors) %in% as.character(dt$component)],
      breaks = if (is.null(legend_breaks))
        ggplot2::waiver()
      else
        legend_breaks,
      labels = if (is.null(legend_breaks))
        ggplot2::waiver()
      else
        legend_labels
    ) +
    ggplot2::scale_x_continuous(breaks = seq(0, total_months, by = x_break_by)) +
    ggplot2::scale_y_continuous(breaks = bar_arms$y, labels = bar_arms$y_label) +
    ggplot2::coord_cartesian(
      xlim = c(-0.1, total_months + 0.1),
      ylim = ylim,
      expand = FALSE
    ) +
    ggplot2::labs(x = x_title, y = NULL, caption = caption) +
    ggplot2::guides(fill = if (is.null(legend_title)) {
      ggplot2::guide_legend(nrow = legend_nrow)
    } else {
      ggplot2::guide_legend(nrow = legend_nrow, title.position = "top")
    }) +
    ggplot2::theme_classic(base_size = base_size) +
    ggplot2::theme(
      legend.position = "top",
      legend.title = if (is.null(legend_title))
        ggplot2::element_blank()
      else
        ggplot2::element_text(face = "bold", hjust = 0.5),
      legend.text = ggplot2::element_text(
        size = ggplot2::rel(legend_size),
        colour = "grey20"
      ),
      legend.key.size = grid::unit(1.2 * legend_size, "lines"),
      legend.spacing.x = grid::unit(8, "pt"),
      legend.margin = ggplot2::margin(0, 0, 0, 0),
      legend.box.spacing = grid::unit(4, "pt"),
      axis.text.y = ggtext::element_markdown(
        colour = "black",
        hjust = 1,
        lineheight = 1.1,
        margin = ggplot2::margin(r = 6)
      ),
      axis.ticks.y = ggplot2::element_blank(),
      axis.line.y = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(colour = axis_colour),
      axis.title.x = ggplot2::element_text(colour = axis_colour),
      axis.line.x = ggplot2::element_line(colour = "grey50"),
      axis.ticks.x = ggplot2::element_line(colour = "grey50"),
      plot.caption = ggplot2::element_text(
        hjust = 0,
        colour = "grey30",
        size = ggplot2::rel(0.75)
      ),
      plot.caption.position = "plot",
      plot.margin = ggplot2::margin(4, 10, 4, 4)
    )
  attr(p, "ci_check") <- ci_check
  return(p)
}

#==============================================================================#
# 7. Continuous HTE (08) -------------------------------------------------------
#==============================================================================#

#------------------------------------------------------------------------------#
# create_risk_model_hr_plot()
#   Hazard ratio curves of the risk model (eFigure M3-1): rms::Predict on the
#   hazard scale, one panel per predictor.
#------------------------------------------------------------------------------#
create_risk_model_hr_plot <- function(risk_model_rms) {
  return(plot(rms::Predict(risk_model_rms, fun = exp), ylab = "Hazard Ratio"))
}

#------------------------------------------------------------------------------#
# calibration_plot()
#   Calibration plot (smoothed pseudo-observations with 95% CI) and risk
#   histogram.
#------------------------------------------------------------------------------#
calibration_plot <- function(out_measures) {
  # compute calibration plot data
  calibration_data <- data.frame(
    risk = out_measures$pseudos$risk,
    observed = out_measures$smooth_pseudos$fit,
    lower = out_measures$smooth_pseudos$fit - 1.96 * out_measures$smooth_pseudos$se.fit,
    upper = out_measures$smooth_pseudos$fit + 1.96 * out_measures$smooth_pseudos$se.fit
  )
  calibration_data$lower <- pmax(0, calibration_data$lower)
  calibration_data$upper <- pmin(1, calibration_data$upper)
  
  # create plot
  cal_plot <- ggplot2::ggplot(calibration_data, ggplot2::aes(x = risk, y = observed)) +
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = lower, ymax = upper),
      fill = "steelblue",
      alpha = 0.2
    ) +
    ggplot2::geom_line(linewidth = 0.75, alpha = 0.8) +
    ggplot2::annotate(
      "segment",
      x = 0,
      y = 0,
      xend = 1,
      yend = 1,
      linetype = "dashed",
      color = "gray40"
    ) +
    ggplot2::scale_y_continuous(limits = c(0, 1)) +
    ggplot2::scale_x_continuous(limits = c(0, 1)) +
    ggplot2::labs(y = "Observed Risks") +
    ggthemes::theme_clean() +
    ggplot2::theme(
      axis.title.x = ggplot2::element_blank(),
      axis.line.x = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank(),
      legend.title = ggplot2::element_blank(),
      legend.background = ggplot2::element_rect(colour = NA),
      legend.position = "bottom",
      plot.subtitle = ggplot2::element_text(size = 10),
      panel.border = ggplot2::element_blank(),
      plot.background = ggplot2::element_blank()
    )
  
  # histogram of predicted risk
  cal_hist <- ggplot2::ggplot(calibration_data, ggplot2::aes(x = risk)) +
    ggplot2::geom_histogram(
      binwidth = 0.01,
      fill = "steelblue",
      color = "white"
    ) +
    ggthemes::theme_clean() +
    ggplot2::coord_cartesian(c(0, 1)) +
    ggplot2::labs(
      title = NULL,
      y = "Count",
      x = paste0("Predicted ", horizon_yrs, "-year mortality risk")
    ) +
    ggplot2::theme(
      panel.border = ggplot2::element_blank(),
      plot.background = ggplot2::element_blank()
    )
  
  return(list(cal_plot = cal_plot, cal_hist = cal_hist))
}

#------------------------------------------------------------------------------#
# annotate_cal_plot()
#   Adds the performance annotation to a calibration plot.
#------------------------------------------------------------------------------#
annotate_cal_plot <- function(cal_plot_obj,
                              apparent_vals,
                              boot_vals,
                              optimism_vals) {
  # text with the optimism-corrected intercept, slope and AUC and their 95% CIs
  # optimism-corrected value of a metric
  corr  <- function(metric)
    return(apparent_vals[metric] - optimism_vals[metric])
  # lower limit of the optimism-corrected 95% CI of a metric
  ci_lo <- function(metric)
    return(quantile(boot_vals[[metric]], 0.025) - optimism_vals[metric])
  # upper limit of the optimism-corrected 95% CI of a metric
  ci_hi <- function(metric)
    return(quantile(boot_vals[[metric]], 0.975) - optimism_vals[metric])
  
  annotation <- paste0(
    "Calibration intercept ",
    fmt_ci(
      estimate = corr(metric = "Intercept"),
      lower = ci_lo(metric = "Intercept"),
      upper = ci_hi(metric = "Intercept"),
      digits = 3
    ),
    "\nCalibration slope ",
    fmt_ci(
      estimate = corr(metric = "Slope"),
      lower = ci_lo(metric = "Slope"),
      upper = ci_hi(metric = "Slope"),
      digits = 3
    ),
    "\nAUC ",
    fmt_ci(
      estimate = corr(metric = "AUC"),
      lower = ci_lo(metric = "AUC"),
      upper = ci_hi(metric = "AUC"),
      digits = 3
    )
  )
  
  return(
    cal_plot_obj$cal_plot +
      ggplot2::annotate(
        "text",
        x     = 0.01,
        y     = 0.975,
        label = annotation,
        hjust = 0,
        vjust = 1,
        size  = 3
      )
  )
}

#------------------------------------------------------------------------------#
# save_cal_plot()
#   Saves the annotated calibration plot above its histogram.
#------------------------------------------------------------------------------#
save_cal_plot <- function(cal_plot_obj, annotated_plot, filename) {
  return(
    ggplot2::ggsave(
      plot     = annotated_plot / cal_plot_obj$cal_hist +
        patchwork::plot_layout(heights = c(3, 1)),
      filename = file.path(results_path, "Supplemental", filename),
      width    = 5,
      height   = 5,
      dpi      = 300
    )
  )
}

#------------------------------------------------------------------------------#
# create_histogram_stratified()
#   Histogram of the effect modifier by treatment arm (shown under the effect
#   plots).
#------------------------------------------------------------------------------#
create_histogram_stratified <- function(dt, var_name, trt_name, manual_colors) {
  # histogram plot
  hist_stratified <- ggplot2::ggplot(dt, ggplot2::aes(x = get(var_name), fill = as.factor(get(trt_name)))) +
    ggplot2::geom_histogram(
      binwidth = ifelse(var_name == "pred_risk", 0.01, 1),
      color = NA,
      position = "dodge"
    ) +
    ggplot2::labs(x = ifelse(
      var_name == "pred_risk",
      paste0("Predicted ", horizon_yrs, "-year mortality risk (%)"),
      "Age in years"
    ),
    y = NULL) +
    ggplot2::scale_fill_manual(
      values = c("0" = manual_colors[1], "1" = manual_colors[2]),
      labels = c("Conservative", "Dialysis")
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = "white", color = NA),
      panel.background = ggplot2::element_rect(fill = "white", color = NA),
      panel.grid = ggplot2::element_blank(),
      text = ggplot2::element_text(size = 18),
      axis.ticks.x = ggplot2::element_line(color = "black", linewidth = 0.5),
      axis.line.x = ggplot2::element_line(color = "black", linewidth = 0.5),
      axis.ticks.y = ggplot2::element_line(color = "black", linewidth = 0.5),
      axis.line.y = ggplot2::element_line(color = "black", linewidth = 0.5),
      legend.position = "bottom",
      legend.title = ggplot2::element_blank(),
      legend.direction = "horizontal"
    )
  
  # histogram x-axis limits
  if (var_name == "age") {
    hist_stratified <- hist_stratified +
      ggplot2::scale_x_continuous(breaks = seq(60, 100, 5),
                                  labels = seq(60, 100, 5)) +
      ggplot2::coord_cartesian(xlim = c(60, 100))
  } else if (var_name == "pred_risk") {
    hist_stratified <- hist_stratified +
      ggplot2::scale_x_continuous(
        breaks = seq(0, 1, 0.1),
        # scales::percent_format(accuracy = 1)) +
        labels = seq(0, 100, 10)
      ) +
      ggplot2::coord_cartesian(xlim = c(0, 1))
  }
  
  return(hist_stratified)
}

#------------------------------------------------------------------------------#
# effect_plot()
#   Effect plot of one measure (RD, RR, dRMST or HR) against the effect
#   modifier, with the bootstrap 95% CI band.
#------------------------------------------------------------------------------#
effect_plot <- function(estimates_df,
                        effect_modifier,
                        y_middle,
                        measure,
                        y_min_RD = -70,
                        y_max_RD,
                        y_min_RR = -1,
                        y_max_RR,
                        y_min_dRMST,
                        y_max_dRMST = 10,
                        y_step_dRMST = 1,
                        y_min_HR = 0,
                        y_max_HR,
                        show_favor_annotation = TRUE) {
  # add padding on y-axis
  padding_y <- ifelse(measure == "HR" |
                        measure == "RR",
                      0.1,
                      ifelse(measure == "RD", 5, 1))
  
  # Define y-axis breaks based on measure
  if (measure == "HR") {
    y_min <- y_min_HR
    y_max <- y_max_HR
    y_breaks <- sort(c(seq(y_min, y_max, by = 0.2), y_middle))
  } else if (measure == "RD") {
    y_min <- y_min_RD
    y_max <- y_max_RD
    y_breaks <- sort(c(seq(y_min, y_max, by = 10), y_middle))
  } else if (measure == "RR") {
    y_min <- y_min_RR
    y_max <- y_max_RR
    y_breaks <- sort(c(seq(y_min, y_max, by = 0.2), y_middle))
  } else {
    y_min <- y_min_dRMST
    y_max <- y_max_dRMST
    # breaks on multiples of the step (so through 0), not starting at y_min
    y_breaks <- sort(unique(c(
      seq(ceiling(y_min / y_step_dRMST) * y_step_dRMST,
          y_max,
          by = y_step_dRMST),
      y_middle
    )))
  }
  
  # x-axis minimum
  if (min(estimates_df$effect_modifier_range) < 1) {
    x_min <- 0
    x_min_text <- 0.05
  } else{
    x_min <- 60
    x_min_text <- 61.5
  }
  
  # label describing the effect measure (now used as plot title, not y-axis
  # label) dRMST uses a plotmath expression so the delta (Δ) symbol always
  # renders, regardless of font/device (unicode escapes can silently drop on
  # some devices)
  measure_label <- if (measure == "RD") {
    "Risk difference in pp"
  } else if (measure == "dRMST") {
    bquote(bold(Delta * "RMST in months"))
  } else if (measure == "RR") {
    "Risk ratio"
  } else {
    "Hazard ratio"
  }
  
  # effect plot
  plot <- ggplot2::ggplot(estimates_df,
                          ggplot2::aes(x = effect_modifier_range, y = get(measure))) +
    ggplot2::geom_line() +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = get(paste0(measure, "_lower")), ymax = get(paste0(measure, "_upper"))), alpha = 0.3) +
    ggplot2::geom_hline(yintercept = y_middle,
                        linetype = "dashed",
                        color = "black") +
    ggplot2::scale_y_continuous(limits = c(y_min, y_max), breaks = y_breaks) +
    ggplot2::labs(x = ifelse(
      effect_modifier == "age",
      "Age in years",
      paste0("Predicted ", horizon_yrs, "-year mortality risk (%)")
    ),
    y = NULL) +
    ggplot2::ggtitle(measure_label) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      panel.background = ggplot2::element_rect(fill = "white", color = NA),
      plot.background = ggplot2::element_rect(fill = "white", color = NA),
      text = ggplot2::element_text(size = 18),
      plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"),
      axis.ticks.x = ggplot2::element_line(color = "black", linewidth = 0.5),
      axis.line.x = ggplot2::element_line(color = "black", linewidth = 0.5),
      axis.ticks.y = ggplot2::element_line(color = "black", linewidth = 0.5),
      axis.line.y = ggplot2::element_line(color = "black", linewidth = 0.5)
    )
  
  # add "favor dialysis" arrow + text indicator (optional)
  if (show_favor_annotation) {
    plot <- plot +
      ggplot2::annotate(
        "text",
        x = x_min_text,
        y = ifelse(measure == "dRMST", y_middle + padding_y, y_middle - padding_y),
        label = "Favor dialysis",
        angle = 90,
        hjust = 1,
        vjust = 0.5,
        size = 6
      ) +
      ggplot2::annotate(
        "segment",
        x = x_min,
        xend = x_min,
        y = ifelse(measure == "dRMST", y_middle + padding_y, y_middle - padding_y),
        yend = ifelse(measure == "dRMST", y_max, y_min),
        arrow = ggplot2::arrow(length = ggplot2::unit(0.2, "cm")),
        color = "black"
      )
  }
  
  # reverse y-axis for dRMST
  if (measure == "dRMST") {
    plot <- plot +
      ggplot2::scale_y_reverse(limits = c(y_max, y_min),
                               breaks = rev(y_breaks))
  }
  
  return(plot)
}

#------------------------------------------------------------------------------#
# create_hte_effect_hist_plots()
#   Per effect measure (in the order of estimates_list: RD, dRMST, RR, HR) the
#   effect plot with bootstrap 95% CIs above the histogram of the effect
#   modifier by treatment (Figure 3, eFigure 10), without the histogram legend.
#   Returns a list of combined plots per measure.
#------------------------------------------------------------------------------#
create_hte_effect_hist_plots <- function(estimates_list,
                                         hist_stratified,
                                         effect_modifier,
                                         nr_analysis,
                                         horizon_yrs) {
  # no legend on the histograms
  hist_stratified <- hist_stratified +
    ggplot2::theme(legend.position = "none")
  plots <- list()
  for (measure in names(estimates_list)) {
    # make effect plot
    effect_plot_out <- effect_plot(
      estimates_df = estimates_list[[measure]],
      effect_modifier = effect_modifier,
      y_middle = ifelse(measure == "HR" |
                          measure == "RR", 1, 0),
      measure = measure,
      y_min_RD = -70,
      # limits chosen so the reference lines (0 or 1) are level across panels:
      # space above / below the reference line is 4.5 / 12 in Figure 3 and
      # 0.8 in eFigure 10
      y_max_RD = ifelse(nr_analysis == 1, 26.25, 56),
      y_min_RR = 0,
      y_max_RR = ifelse(nr_analysis == 1, 1.375, 1.8),
      # dRMST axis depends on the time horizon (2 years: -4.5/-9.6 to 12 by 2,
      # 5 years: -4.5/-9.6 to 30 by 5); the reversed axis puts y_max at the bottom
      y_min_dRMST = ifelse(nr_analysis == 1, -4.5, -9.6),
      y_max_dRMST = if (horizon_yrs <= 2)
        12
      else
        30,
      y_step_dRMST = if (horizon_yrs <= 2)
        2
      else
        5,
      y_min_HR = 0,
      y_max_HR = ifelse(nr_analysis == 1, 1.375, 1.8),
      show_favor_annotation = (measure == "RD")
    )
    
    # control x-axis of effect plot
    effect_plot_out <- effect_plot_out +
      ggplot2::theme(
        axis.title.x = ggplot2::element_blank(),
        axis.text.x = ggplot2::element_blank(),
        axis.ticks.x = ggplot2::element_blank(),
        axis.line.x = ggplot2::element_blank()
      )
    if (effect_modifier == "age") {
      effect_plot_out <- effect_plot_out +
        ggplot2::scale_x_continuous(limits = c(60, 100),
                                    breaks = seq(60, 100, 5))
    } else{
      effect_plot_out <- effect_plot_out +
        ggplot2::scale_x_continuous(
          limits = c(0, 1),
          breaks = seq(0, 1, 0.1),
          labels = seq(0, 100, 10) # scales::percent_format(accuracy = 1)
        )
    }
    
    # combine the effect and histogram (x-axis title on the histogram is
    # blanked here since a single shared x-axis label is added under each
    # full row of 4 plots in create_hte_figure())
    plots[[measure]] <- (effect_plot_out /
                           (
                             hist_stratified +
                               ggplot2::theme(axis.title.x = ggplot2::element_blank())
                           )) +
      patchwork::plot_layout(heights = c(1, 0.2))
  }
  return(plots)
}

#------------------------------------------------------------------------------#
# create_hte_figure()
#   Figure 3 / eFigure 10: row A effect modification by age, row B by predicted
#   risk (RD, RR, dRMST, HR), each with a title row and one shared x-axis label.
#   hte_plots: list (age, pred_risk) of the plots of create_hte_effect_hist_plots().
#------------------------------------------------------------------------------#
create_hte_figure <- function(hte_plots, horizon_yrs) {
  # small text-only panels used as row titles
  age_row_title <- ggplot2::ggplot() +
    ggplot2::theme_void() +
    ggplot2::labs(title = "A. Effect modification by age") +
    ggplot2::theme(plot.title = ggplot2::element_text(
      hjust = 0.5,
      face = "bold",
      size = 24
    ))
  
  pred_risk_row_title <- ggplot2::ggplot() +
    ggplot2::theme_void() +
    ggplot2::labs(
      title = paste0(
        "B. Effect modification by predicted ",
        horizon_yrs,
        "-year mortality risk (%)"
      )
    ) +
    ggplot2::theme(plot.title = ggplot2::element_text(
      hjust = 0.5,
      face = "bold",
      size = 24
    ))
  
  # small text-only panels used as one shared x-axis label per row
  # (the individual columns' own x-axis titles are blanked)
  age_x_label <- ggplot2::ggplot() +
    ggplot2::theme_void() +
    ggplot2::labs(title = "Age in years") +
    ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5, size = 18))
  
  pred_risk_x_label <- ggplot2::ggplot() +
    ggplot2::theme_void() +
    ggplot2::labs(title = paste0("Predicted ", horizon_yrs, "-year mortality risk (%)")) +
    ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5, size = 18))
  
  age <- hte_plots$age
  pred_risk <- hte_plots$pred_risk
  return((
    age_row_title /
      (age$RD | age$RR | age$dRMST | age$HR) /
      age_x_label /
      patchwork::plot_spacer() /
      pred_risk_row_title /
      (pred_risk$RD | pred_risk$RR | pred_risk$dRMST | pred_risk$HR) /
      pred_risk_x_label
  ) +
    patchwork::plot_layout(heights = c(0.05, 1, 0.04, 0.15, 0.05, 1, 0.04)))
}

#==============================================================================#
# 8. Illustration of HTE measures (10) -----------------------------------------
#==============================================================================#

#------------------------------------------------------------------------------#
# plot_metric()
#   Line plot of one HTE measure (RD, RR, dRMST or HR) against baseline
#   mortality risk.
#------------------------------------------------------------------------------#
plot_metric <- function(df,
                        y_var,
                        y_lab,
                        x_lab = "",
                        x_lim = c(0, 1),
                        y_lim = c(0, 1)) {
  if (y_var == "dRMST") {
    y_lab <- "\u0394RMST (months)"
  }
  
  if (y_var == "RD") {
    y_lab <- "RD (pp)"
  }
  
  plot <- ggplot2::ggplot(df, ggplot2::aes(x = mortality_risk, y = .data[[y_var]])) +
    ggplot2::geom_line(linewidth = 1, na.rm = TRUE) +
    ggplot2::scale_x_continuous(
      limits = c(x_lim[1] - 0.05, x_lim[2] + 0.05),
      breaks = seq(x_lim[1], x_lim[2], 0.1)
    ) +
    ggplot2::labs(y = y_lab, x = x_lab) +
    ggplot2::theme_classic()
  
  if (y_var == "RD") {
    plot <- plot + ggplot2::scale_y_continuous(
      limits = c(y_lim[1], y_lim[2]),
      breaks = seq(y_lim[1], y_lim[2], 0.1),
      labels = function(x)
        return(paste0(x * 100))
    )
  } else{
    plot <- plot + ggplot2::ylim(y_lim)
  }
  
  return(plot)
}

#------------------------------------------------------------------------------#
# create_hte_illustration_figure()
#   eFigure M4: RD, dRMST, RR and HR against the baseline mortality risk in
#   three scenarios (constant HR, increasing HR, constant RD), 3 x 4 grid.
#------------------------------------------------------------------------------#
create_hte_illustration_figure <- function(data_constant_HR,
                                           data_inc_HR,
                                           data_constant_RD,
                                           x_lim) {
  # y-axis limits
  y_lim_rd   <- c(-0.4, 0)
  y_lim_rmst <- c(0.3, 0)

  ## Row 1: constant HR ----------------------------------------------------------
  p_RD_constant_HR    <- plot_metric(
    df = data_constant_HR,
    y_var = "RD",
    y_lab = "RD",
    x_lim = x_lim,
    y_lim = y_lim_rd
  )
  p_RR_constant_HR    <- plot_metric(
    df = data_constant_HR,
    y_var = "RR",
    y_lab = "RR",
    x_lim = x_lim
  )
  p_dRMST_constant_HR <- plot_metric(
    df = data_constant_HR,
    y_var = "dRMST",
    y_lab = "dRMST",
    x_lim = x_lim,
    y_lim = y_lim_rmst
  )
  p_HR_constant_HR    <- plot_metric(
    df = data_constant_HR,
    y_var = "HR",
    y_lab = "HR",
    x_lim = x_lim
  )

  ## Row 2: increasing HR --------------------------------------------------------
  p_RD_inc_HR    <- plot_metric(
    df = data_inc_HR,
    y_var = "RD",
    y_lab = "RD",
    x_lim = x_lim,
    y_lim = y_lim_rd
  )
  p_RR_inc_HR    <- plot_metric(
    df = data_inc_HR,
    y_var = "RR",
    y_lab = "RR",
    x_lim = x_lim
  )
  p_dRMST_inc_HR <- plot_metric(
    df = data_inc_HR,
    y_var = "dRMST",
    y_lab = "dRMST",
    x_lim = x_lim,
    y_lim = y_lim_rmst
  )
  p_HR_inc_HR    <- plot_metric(
    df = data_inc_HR,
    y_var = "HR",
    y_lab = "HR",
    x_lim = x_lim
  )

  ## Row 3: constant RD ----------------------------------------------------------
  p_RD_constant_RD    <- plot_metric(
    df = data_constant_RD,
    y_var = "RD",
    y_lab = "RD",
    x_lab = "Mortality Risk",
    x_lim = x_lim,
    y_lim = y_lim_rd
  )
  p_RR_constant_RD    <- plot_metric(
    df = data_constant_RD,
    y_var = "RR",
    y_lab = "RR",
    x_lab = "Mortality Risk",
    x_lim = x_lim
  )
  p_dRMST_constant_RD <- plot_metric(
    df = data_constant_RD,
    y_var = "dRMST",
    y_lab = "dRMST",
    x_lab = "Mortality Risk",
    x_lim = x_lim,
    y_lim = y_lim_rmst
  )
  p_HR_constant_RD    <- plot_metric(
    df = data_constant_RD,
    y_var = "HR",
    y_lab = "HR",
    x_lab = "Mortality Risk",
    x_lim = x_lim
  )

  # 3 x 4 grid: rows = scenarios, columns = RD, dRMST, RR, HR
  return(ggpubr::ggarrange(
    p_RD_constant_HR,
    p_dRMST_constant_HR,
    p_RR_constant_HR,
    p_HR_constant_HR,
    p_RD_inc_HR,
    p_dRMST_inc_HR,
    p_RR_inc_HR,
    p_HR_inc_HR,
    p_RD_constant_RD,
    p_dRMST_constant_RD,
    p_RR_constant_RD,
    p_HR_constant_RD,
    nrow = 3,
    ncol = 4
  ))
}

#==============================================================================#
# 9. Unmeasured confounding (11) -----------------------------------------------
#==============================================================================#

#------------------------------------------------------------------------------#
# draw_confounding_3d_plot()
#   eFigure M5A: 3D surface of the prevalence in the CM group (P_C0) needed for
#   each confounder-outcome strength (RR_CD) and prevalence in the dialysis
#   group (P_C1), coloured blue -> purple -> green4 along P_C0. Base graphics:
#   draws on the open device.
#------------------------------------------------------------------------------#
draw_confounding_3d_plot <- function(RR_CD, P_C1, P_C0_matrix, grid_size) {
  # Color mapping: blue -> purple -> green4 along the P_C0 (z) axis
  nbcol         <- grid_size
  color_palette <- colorRampPalette(c("blue", "purple", "green4"))(nbcol)

  z_facet <- (P_C0_matrix[-1, -1] +
                P_C0_matrix[-1, -ncol(P_C0_matrix)] +
                P_C0_matrix[-nrow(P_C0_matrix), -1] +
                P_C0_matrix[-nrow(P_C0_matrix), -ncol(P_C0_matrix)]) / 4
  facet_col <- color_palette[cut(z_facet, nbcol)]

  par(mar = c(2, 2, 4, 2))
  return(invisible(persp(
    RR_CD,
    P_C1,
    P_C0_matrix,
    theta     = 310,
    phi       = 20,
    expand    = 0.8,
    col       = facet_col,
    lwd       = 0.2,
    ticktype  = "detailed",
    border    = "black",
    xlab      = "Confounder-outcome strength (RR_CD)",
    ylab      = "Prevalence dialysis (%, P_C1)",
    zlab      = "Prevalence conservative management (%, P_C0)",
    main      = "A. Varying RR_CD, P_C0, and P_C1",
    cex.main  = 1.2,
    cex.axis  = 0.8,
    cex.lab   = 1
  )))
}

#------------------------------------------------------------------------------#
# create_fixed_P_C0_plot()
#   eFigure M5B: prevalence in the dialysis group (P_C1) needed to explain the
#   observed RR away against the confounder strength (RR_CD), one line per
#   fixed prevalence in the CM group (P_C0).
#------------------------------------------------------------------------------#
create_fixed_P_C0_plot <- function(df_fixed_P_C0, colours_by_P_C0, rr_confounded, rr_unconfounded) {
  return(ggplot2::ggplot(df_fixed_P_C0, ggplot2::aes(x = RR_CD, y = P_C1, colour = P_C0_fixed)) +
    ggplot2::geom_line(linewidth = 1) +
    ggplot2::scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 20)) +
    ggplot2::scale_x_continuous(limits = c(1, 10), breaks = seq(1, 10, 1)) +
    ggplot2::scale_colour_manual(values = colours_by_P_C0) +
    ggplot2::labs(
      x      = "Confounder strength (RR_CD)",
      y      = "Prevalence in dialysis group (%, P_C1)",
      title  = "B. Fixed prevalence in conservative management group",
      subtitle = paste0(
        "RR_confounded = ",
        rr_confounded,
        ", RR_unconfounded = ",
        rr_unconfounded
      ),
      colour = NULL
    ) +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(linetype = "dotted", colour = "gray80"),
      legend.position  = "bottom",
      plot.title       = ggplot2::element_text(face = "bold", size = 14)
    ))
}

#------------------------------------------------------------------------------#
# create_fixed_RR_CD_plot()
#   eFigure M5C: prevalence in the dialysis group (P_C1) needed to explain the
#   observed RR away against the prevalence in the CM group (P_C0), one line per
#   fixed confounder strength (RR_CD).
#------------------------------------------------------------------------------#
create_fixed_RR_CD_plot <- function(df_fixed_RR_CD, colours_by_RR_CD, rr_confounded, rr_unconfounded) {
  return(ggplot2::ggplot(df_fixed_RR_CD, ggplot2::aes(x = P_C0_fixed, 
                                                 y = P_C1, 
                                                 colour = RR_CD)) +
    ggplot2::geom_line(linewidth = 1) +
    ggplot2::scale_x_continuous(limits = c(0, 100), breaks = seq(0, 100, 20)) +
    ggplot2::scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 20)) +
    ggplot2::scale_colour_manual(values = colours_by_RR_CD) +
    ggplot2::labs(
      x        = "Prevalence in conservative management group (%, P_C0)",
      y        = "Prevalence in dialysis group (%, P_C1)",
      title    = "C. Fixed strength between unmeasured confounder and outcome",
      subtitle = paste0(
        "RR_confounded = ",
        rr_confounded,
        ", RR_unconfounded = ",
        rr_unconfounded
      ),
      colour   = NULL
    ) +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(linetype = "dotted", colour = "gray80"),
      legend.position  = "bottom",
      plot.title       = ggplot2::element_text(face = "bold", size = 14)
    ))
}

#==============================================================================#
# 10. Positivity (12) ----------------------------------------------------------
#==============================================================================#

#------------------------------------------------------------------------------#
# create_ps_distribution_plot()
#   Histogram and scaled histogram of the (weighted) propensity score by
#   treatment arm.
#------------------------------------------------------------------------------#
create_ps_distribution_plot <- function(data,
                                        PS_varname,
                                        trt_varname,
                                        weights = NULL,
                                        PS_title_hist,
                                        PS_title_scaled_hist,
                                        titleSize = 22,
                                        TextSize = 26,
                                        xlab = TRUE,
                                        ylab = TRUE,
                                        palette = c("blue", "darkgreen"),
                                        x_axis_text = "Propensity score") {
  # extract ps and trt
  data <- copy(data)
  data$ps <- data[, PS_varname, with = FALSE][[1]]
  data$trt <- data[, trt_varname, with = FALSE][[1]]
  
  # calculate unadjusted AUC
  AUC <- pROC::auc(pROC::roc(
    predictor = data$ps,
    response = data$trt,
    quiet = TRUE
  ))
  
  # create histogram for propensity scores
  # !! added to make sure to use weights from data
  hist <- ggplot2::ggplot(data, ggplot2::aes(
    x = ps,
    fill = as.factor(trt),
    weight = !!weights
  )) +
    ggplot2::geom_histogram(
      alpha = 0.6,
      position = "dodge",
      binwidth = 0.01,
      boundary = 0
    ) +
    ggplot2::scale_x_continuous(x_axis_text, limits = c(0, 1)) +
    ggplot2::scale_fill_manual(values = palette) +
    ggplot2::theme(
      text = ggplot2::element_text(size = TextSize),
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      panel.background = ggplot2::element_blank(),
      legend.position = "none",
      plot.title = ggplot2::element_text(
        hjust = 0.5,
        face = "bold",
        size = titleSize
      )
    ) +
    ggplot2::ggtitle(PS_title_hist)
  
  # create scaled density for propensity scores
  scaled_hist <- ggplot2::ggplot(
    data,
    ggplot2::aes(
      x = ps,
      fill = as.factor(trt),
      weight = !!weights,
      y = ggplot2::after_stat(scaled)
    )
  ) +
    ggplot2::geom_density(alpha = 0.6, bw = 0.05) +
    ggplot2::scale_x_continuous(x_axis_text, limits = c(0, 1)) +
    ggplot2::scale_fill_manual(values = palette) +
    ggplot2::theme(
      text = ggplot2::element_text(size = TextSize),
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      panel.background = ggplot2::element_blank(),
      legend.position = "none",
      plot.title = ggplot2::element_text(
        hjust = 0.5,
        face = "bold",
        size = titleSize
      )
    ) +
    ggplot2::ggtitle(PS_title_scaled_hist)
  
  if (!xlab) {
    hist <- hist +
      ggplot2::theme(
        axis.title.x = ggplot2::element_blank(),
        axis.text.x = ggplot2::element_blank(),
        axis.ticks.x = ggplot2::element_blank()
      )
    scaled_hist <- scaled_hist +
      ggplot2::theme(
        axis.title.x = ggplot2::element_blank(),
        axis.text.x = ggplot2::element_blank(),
        axis.ticks.x = ggplot2::element_blank()
      )
  }
  
  if (!ylab) {
    hist <- hist +
      ggplot2::theme(
        axis.title.y = ggplot2::element_blank(),
        axis.text.y = ggplot2::element_blank(),
        axis.ticks.y = ggplot2::element_blank()
      )
    scaled_hist <- scaled_hist +
      ggplot2::theme(
        axis.title.y = ggplot2::element_blank(),
        axis.text.y = ggplot2::element_blank(),
        axis.ticks.y = ggplot2::element_blank()
      )
  }
  
  return(list(
    hist = hist,
    scaled_hist = scaled_hist,
    AUC = AUC
  ))
}

#------------------------------------------------------------------------------#
# create_ps_distribution_figure()
#   eFigure 8: the histogram (A) and scaled histogram (B) of the propensity
#   scores for each analysis, in a 4-column layout. ps_figs is a list named
#   "<number>. <title>", in order, of objects with $hist and $scaled_hist. The
#   second row starts at column 3 (# is an empty space).
#------------------------------------------------------------------------------#
create_ps_distribution_figure <- function(ps_figs) {
  layout_design <- "
  ABCD
  ##EF
  GHIJ
  KLMN
  OPQR
"
  
  # "1. Total population" -> "1A. Total population" and "1B. Total population"
  plot_list <- list()
  for (nm in names(ps_figs)) {
    nr <- sub("\\..*$", "", nm)
    title <- sub("^[0-9]+\\. ", "", nm)
    plot_list <- c(plot_list, list(
      ps_figs[[nm]]$hist + ggplot2::labs(title = paste0(nr, "A. ", title)),
      ps_figs[[nm]]$scaled_hist + ggplot2::labs(title = paste0(nr, "B. ", title))
    ))
  }
  
  ps_distribution_plot <- patchwork::wrap_plots(plot_list, design = layout_design) +
    patchwork::plot_layout(guides = "collect")
  
  return(ps_distribution_plot)
}

#------------------------------------------------------------------------------#
# create_forest_plot_all_measures()
#   Forest plots of RD, dRMST and HR across analyses, with N / non-overlap /
#   imbalance columns.
#------------------------------------------------------------------------------#
create_forest_plot_all_measures <- function(dt,
                                            print_metrics = c("N", "Nonoverlap", "Imbalance")) {
  # Loop over each measure to generate forest plots
  plot_list <- list()
  for (measure in c("RD", "dRMST", "HR")) {
    # create label
    dt[, paste0(measure, "_label") :=
         fmt_ci(
           estimate = get(measure),
           lower = get(paste0(measure, "_lower")),
           upper = get(paste0(measure, "_upper")),
           digits = ifelse(measure == "RD", 1, 2)
         )]
    
    # fix the order
    dt$analysis_name <- factor(dt$analysis_name, levels = rev(dt$analysis_name))
    
    #------------------------------------------------------------
    # Base header
    #------------------------------------------------------------
    header_table <- ggplot2::ggplot(data.frame(y = 0), ggplot2::aes(y = y)) +
      ggplot2::geom_text(
        x = 0,
        label = "Subgroup",
        hjust = 0,
        vjust = 0,
        fontface = "bold"
      ) +
      ggplot2::geom_text(
        x = 1,
        label = ifelse(
          measure == "RD",
          paste0(horizon_yrs, "-year RD\npp (95% CI)"),
          ifelse(
            measure == "dRMST",
            paste0(horizon_yrs, "-year \u0394RMST\nmonths (95% CI)"),
            paste0(horizon_yrs, "-year HR\n(95% CI)")
          )
        ),
        hjust = 1,
        vjust = 0,
        fontface = "bold"
      ) +
      ggplot2::theme_void() +
      ggplot2::scale_y_continuous(limits = c(0, 1))
    
    
    #------------------------------------------------------------
    # Base table
    #------------------------------------------------------------
    table <- ggplot2::ggplot(dt, ggplot2::aes(y = analysis_name)) +
      ggplot2::geom_text(ggplot2::aes(x = 0, label = analysis_name), hjust = 0) +
      ggplot2::geom_text(ggplot2::aes(x = 1, label = .data[[paste0(measure, "_label")]]), hjust = 1) +
      ggplot2::theme_void() +
      ggplot2::geom_segment(
        ggplot2::aes(
          x = 0,
          xend = 1,
          y = as.numeric(analysis_name) + 0.45,
          yend = as.numeric(analysis_name) + 0.45
        ),
        color = "gray90"
      )
    
    
    #------------------------------------------------------------
    # Dynamic metric columns
    #------------------------------------------------------------
    # positions of the metric columns (1, 2 or 3 metrics)
    metric_positions <- if (length(print_metrics) == 1) {
      c(0.50)
    } else if (length(print_metrics) == 2) {
      c(0.40, 0.60)
    } else {
      c(0.37, 0.49, 0.65)
    }
    names(metric_positions) <- print_metrics
    metric_labels    <- c(N = "Patients,\nNo.",
                          Nonoverlap = "Non overlap,\nNo.",
                          Imbalance = "SMD > 0.1,\nNo.")
    
    for (m in print_metrics) {
      # Header label
      header_table <- header_table +
        ggplot2::geom_text(
          x = metric_positions[m],
          label = metric_labels[m],
          hjust = 0,
          vjust = 0,
          fontface = "bold"
        )
      
      # Table column
      table <- table +
        ggplot2::geom_text(
          data = dt,
          mapping = ggplot2::aes(y = analysis_name, label = .data[[m]]),
          x = metric_positions[m],
          hjust = 0,
          inherit.aes = FALSE
        )
    }
    
    # header plot
    header_forest <- ggplot2::ggplot(data.frame(y = 0), ggplot2::aes(y = y)) +
      ggplot2::geom_text(
        x = 0.4,
        label = ifelse(measure == "dRMST", "Favor conservative", "Favor dialysis"),
        hjust = 1,
        vjust = 0,
        fontface = "bold"
      ) +
      ggplot2::geom_text(
        x = 0.6,
        label = ifelse(measure == "dRMST", "Favor dialysis", "Favor conservative"),
        hjust = 0,
        vjust = 0,
        fontface = "bold"
      ) +
      ggplot2::theme_void() +
      ggplot2::scale_y_continuous(limits = c(0, 1))
    
    # forest plot
    if (measure == "HR") {
      center <- 1
    } else {
      center <- 0  # default fallback
    }
    
    x_dev <- max(abs(dt[[paste0(measure, "_lower")]] - center), abs(dt[[paste0(measure, "_upper")]] - center), na.rm = TRUE)
    x_min <- ifelse(measure == "RD", -75, ifelse(measure == "dRMST", -14, 0))
    x_max <- ifelse(measure == "RD", 75, ifelse(measure == "dRMST", 14, 2))
    x_break <- ifelse(measure == "RD", 10, ifelse(measure == "dRMST", 2, 0.2))
    forest <- ggplot2::ggplot(dt, ggplot2::aes(y = analysis_name)) +
      ggplot2::geom_point(ggplot2::aes(x = .data[[measure]]),
                          shape = 15,
                          size = 2) +
      ggplot2::geom_errorbar(
        ggplot2::aes(
          xmin = .data[[paste0(measure, "_lower")]],
          xmax = .data[[paste0(measure, "_upper")]],
          y = analysis_name
        ),
        width = 0,
        orientation = "y"
      ) +
      ggplot2::geom_vline(
        xintercept = center,
        linetype = "dashed",
        color = "gray50"
      ) +
      # x-axis line in padding area
      ggplot2::geom_hline(
        yintercept = 0.5,
        # below the first row (padding area)
        color = "black"
      ) +
      ggplot2::coord_cartesian(clip = "off") +  # allow drawing in the padding area
      ggplot2::scale_x_continuous(
        limits = c(x_min, x_max),
        breaks = seq(x_min, x_max, x_break),
        labels = seq(x_min, x_max, x_break)
      ) +
      ggplot2::theme(
        axis.title.x = ggplot2::element_blank(),
        axis.title.y = ggplot2::element_blank(),
        axis.text.y = ggplot2::element_blank(),
        axis.ticks.y = ggplot2::element_blank(),
        panel.background = ggplot2::element_blank(),
        plot.margin = ggplot2::margin(0, 0, -10, 0)
      )
    
    plot_list[[paste0("header_table_", measure)]] <- header_table
    plot_list[[paste0("table_", measure)]] <- table
    plot_list[[paste0("header_forest_", measure)]] <- header_forest
    plot_list[[paste0("forest_", measure)]] <- forest
  }
  
  # Save plot to results folder
  blank_plot <- ggplot2::ggplot() + ggplot2::theme_void()
  combined_plot <- cowplot::plot_grid(
    plot_list$header_table_RD,
    plot_list$header_forest_RD,
    plot_list$table_RD,
    plot_list$forest_RD,
    plot_list$header_table_dRMST,
    plot_list$header_forest_dRMST,
    plot_list$table_dRMST,
    plot_list$forest_dRMST,
    plot_list$header_table_HR,
    plot_list$header_forest_HR,
    plot_list$table_HR,
    plot_list$forest_HR,
    blank_plot,
    blank_plot,
    ncol = 2,
    nrow = 7,
    rel_heights = c(0.4, 1, 0.4, 1, 0.4, 1, 0.1),
    rel_widths = c(1, 0.5)
  ) +
    ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white", color = NA))
  
  return(list(combined_plot = combined_plot, dt = dt))
}
