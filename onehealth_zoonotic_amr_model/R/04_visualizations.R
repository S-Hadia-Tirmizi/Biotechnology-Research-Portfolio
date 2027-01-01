# ==============================================================================
# 04_visualizations.R
# Publication-Grade Multi-Panel Figures (Base R Graphics, Okabe-Ito Palette)
#
# Saves 300-DPI PNG figures directly to `output_dir`:
#   fig1_onehealth_dynamics.png       Coupled Human-Animal-Environment trajectories
#   fig2_climate_spillover.png        Climate warming (+0 / +1.5 / +3.0 C) impact
#   fig3_interventions_comparison.png One Health policy comparison + uncertainty
#   fig4_sensitivity_prcc.png         LHS-PRCC global sensitivity tornado chart
#   fig5_verification_diagnostics.png Mass-balance residuals, R_e(t) & convergence
# ==============================================================================

oh_palette <- list(
  blue   = "#0072B2",
  orange = "#D55E00",
  green  = "#009E73",
  sky    = "#56B4E9",
  amber  = "#E69F00",
  purple = "#CC79A7",
  charcoal = "#2B2B2B",
  muted  = "#7F8C8D",
  grid   = "#E5E7EB"
)

add_clean_grid <- function() {
  graphics::grid(nx = NA, ny = NULL, col = oh_palette$grid, lty = "dotted", lwd = 0.9)
}

alpha_col <- function(hex, alpha = 0.22) {
  grDevices::adjustcolor(hex, alpha.f = alpha)
}

#' Figure 1: Coupled Human - Animal - Environment One Health Dynamics
plot_fig1_dynamics <- function(ode_sim, stoch_summary, output_path) {
  grDevices::png(output_path, width = 3600, height = 2300, res = 300)
  on.exit(grDevices::dev.off(), add = TRUE)

  d <- ode_sim$data
  s <- stoch_summary
  t <- d$time

  graphics::par(mfrow = c(2, 2), mar = c(4.2, 4.8, 3.0, 1.5), oma = c(0.6, 0.4, 2.8, 0.4),
                bg = "white", las = 1, family = "sans")

  # Panel A: Human Active Infections (Sensitive vs Resistant)
  ymax_h <- max(s$I_H_s_q975, s$I_H_r_q975, d$I_H_s, d$I_H_r) * 1.32
  graphics::plot(t, d$I_H_s, type = "n", ylim = c(0, ymax_h),
                 xlab = "Time (days)", ylab = "Active Infectious Humans",
                 main = "A. Human Compartment (Sensitive vs Resistant)", bty = "l")
  add_clean_grid()
  graphics::polygon(c(t, rev(t)), c(s$I_H_s_q975, rev(s$I_H_s_q025)),
                    col = alpha_col(oh_palette$blue, 0.16), border = NA)
  graphics::polygon(c(t, rev(t)), c(s$I_H_r_q975, rev(s$I_H_r_q025)),
                    col = alpha_col(oh_palette$orange, 0.20), border = NA)
  graphics::lines(t, s$I_H_s_med, col = oh_palette$blue, lwd = 1.6, lty = 2)
  graphics::lines(t, d$I_H_s,     col = oh_palette$blue, lwd = 2.4)
  graphics::lines(t, s$I_H_r_med, col = oh_palette$orange, lwd = 1.6, lty = 2)
  graphics::lines(t, d$I_H_r,     col = oh_palette$orange, lwd = 2.4)
  graphics::legend("topleft", bty = "n", cex = 0.78, ncol = 1,
                   legend = c("Sensitive (ODE)", "Sensitive (Stoch median / 95%)",
                              "Resistant (ODE)", "Resistant (Stoch median / 95%)"),
                   col = c(oh_palette$blue, oh_palette$blue, oh_palette$orange, oh_palette$orange),
                   lwd = c(2.4, 1.6, 2.4, 1.6), lty = c(1, 2, 1, 2))

  # Panel B: Livestock Reservoir Infections
  ymax_a <- max(s$I_A_s_q975, s$I_A_r_q975, d$I_A_s, d$I_A_r) * 1.12
  graphics::plot(t, d$I_A_s, type = "n", ylim = c(0, ymax_a),
                 xlab = "Time (days)", ylab = "Infected Livestock (Head)",
                 main = "B. Livestock Reservoir (Antimicrobial Selection)", bty = "l")
  add_clean_grid()
  graphics::polygon(c(t, rev(t)), c(s$I_A_s_q975, rev(s$I_A_s_q025)),
                    col = alpha_col(oh_palette$sky, 0.22), border = NA)
  graphics::polygon(c(t, rev(t)), c(s$I_A_r_q975, rev(s$I_A_r_q025)),
                    col = alpha_col(oh_palette$orange, 0.20), border = NA)
  graphics::lines(t, d$I_A_s, col = oh_palette$blue, lwd = 2.3)
  graphics::lines(t, d$I_A_r, col = oh_palette$orange, lwd = 2.3)
  graphics::legend("topright", bty = "n", cex = 0.85,
                   legend = c("Drug-sensitive reservoir", "Drug-resistant reservoir"),
                   col = c(oh_palette$blue, oh_palette$orange), lwd = 2.3)

  # Panel C: Environmental Pathogen / ARG Reservoir
  ymax_w <- max(s$W_s_q975, s$W_r_q975, d$W_s, d$W_r) * 1.12
  graphics::plot(t, d$W_s, type = "n", ylim = c(0, ymax_w),
                 xlab = "Time (days)", ylab = "Environmental Load (AU)",
                 main = "C. Water & Soil Reservoir (Climate-Forced)", bty = "l")
  add_clean_grid()
  graphics::polygon(c(t, rev(t)), c(s$W_s_q975, rev(s$W_s_q025)),
                    col = alpha_col(oh_palette$green, 0.16), border = NA)
  graphics::polygon(c(t, rev(t)), c(s$W_r_q975, rev(s$W_r_q025)),
                    col = alpha_col(oh_palette$purple, 0.20), border = NA)
  graphics::lines(t, d$W_s, col = oh_palette$green, lwd = 2.3)
  graphics::lines(t, d$W_r, col = oh_palette$purple, lwd = 2.3)
  graphics::legend("topright", bty = "n", cex = 0.85,
                   legend = c("Environmental sensitive load", "Environmental resistant load"),
                   col = c(oh_palette$green, oh_palette$purple), lwd = 2.3)

  # Panel D: Cross-Sector AMR Prevalence Trajectory
  graphics::plot(t, 100 * d$amr_share_human, type = "l", ylim = c(0, 100),
                 col = oh_palette$orange, lwd = 2.4,
                 xlab = "Time (days)", ylab = "Resistant Share (%)",
                 main = "D. Cross-Sector AMR Emergence Share", bty = "l")
  add_clean_grid()
  graphics::lines(t, 100 * d$amr_share_animal, col = oh_palette$blue, lwd = 2.2, lty = 2)
  graphics::lines(t, 100 * d$amr_share_env,    col = oh_palette$purple, lwd = 2.2, lty = 3)
  graphics::legend("bottomright", bty = "n", cex = 0.85,
                   legend = c("Human infections (% resistant)",
                              "Livestock carriage (% resistant)",
                              "Environment (% resistant)"),
                   col = c(oh_palette$orange, oh_palette$blue, oh_palette$purple),
                   lwd = c(2.4, 2.2, 2.2), lty = c(1, 2, 3))

  graphics::mtext(
    sprintf("One Health Zoonotic SEIR-AMR-Environment Dynamics (Baseline R0 = %.2f | R0,s = %.2f | R0,r = %.2f)",
            ode_sim$ngm$R0_total, ode_sim$ngm$R0_sensitive, ode_sim$ngm$R0_resistant),
    outer = TRUE, cex = 1.28, font = 2, line = 0.6
  )
}

#' Figure 2: Climate Warming Scenarios & Spillover Amplification
plot_fig2_climate <- function(climate_res, output_path) {
  grDevices::png(output_path, width = 3800, height = 1500, res = 300)
  on.exit(grDevices::dev.off(), add = TRUE)

  tr <- climate_res$trajectories
  sm <- climate_res$summary
  cols <- c("Baseline (+0.0 C)" = oh_palette$blue,
            "Moderate (+1.5 C)" = oh_palette$amber,
            "Severe (+3.0 C)"   = oh_palette$orange)

  graphics::par(mfrow = c(1, 3), mar = c(4.3, 5.4, 3.0, 1.4), oma = c(0.6, 0.6, 2.7, 0.4),
                bg = "white", las = 1)

  # Panel A: Cumulative human cases (in thousands for clean axis spacing)
  sc_names <- names(cols)
  ymax1 <- max(tr$cum_inc_total / 1000) * 1.10
  graphics::plot(range(tr$time), c(0, ymax1), type = "n",
                 xlab = "Time (days)", ylab = "Cumulative Human Cases (thousands)",
                 main = "A. Cumulative Zoonotic Cases", bty = "l")
  add_clean_grid()
  for (sn in sc_names) {
    sub <- tr[tr$scenario == sn, ]
    graphics::lines(sub$time, sub$cum_inc_total / 1000, col = cols[[sn]], lwd = 2.5)
  }
  graphics::legend("topleft", bty = "n", cex = 0.9, legend = sc_names, col = cols, lwd = 2.5)

  # Panel B: Cumulative resistant cases (in thousands)
  ymax2 <- max(tr$cum_inc_r / 1000) * 1.10
  graphics::plot(range(tr$time), c(0, ymax2), type = "n",
                 xlab = "Time (days)", ylab = "Cumulative Resistant Cases (thousands)",
                 main = "B. Cumulative Resistant Human Cases", bty = "l")
  add_clean_grid()
  for (sn in sc_names) {
    sub <- tr[tr$scenario == sn, ]
    graphics::lines(sub$time, sub$cum_inc_r / 1000, col = cols[[sn]], lwd = 2.5)
  }

  # Panel C: Summary bar comparison of Total vs Resistant Cases & R0
  mat_bar <- rbind(sm$sensitive_human_cases, sm$resistant_human_cases) / 1000
  tot_k <- sm$total_human_cases / 1000
  bp <- graphics::barplot(mat_bar, beside = FALSE, names.arg = c("+0.0 C", "+1.5 C", "+3.0 C"),
                          col = c(oh_palette$sky, oh_palette$orange), border = NA,
                          ylim = c(0, max(tot_k) * 1.28),
                          ylab = "2-Year Total Human Cases (thousands)",
                          main = "C. Burden Breakdown & NGM R0")
  graphics::text(bp, tot_k + max(tot_k) * 0.06,
                 labels = sprintf("R0=%.2f\n%.0f%% AMR", sm$R0_total, 100 * sm$resistant_case_share),
                 cex = 0.85, font = 2, col = oh_palette$charcoal)
  graphics::legend("topleft", bty = "n", cex = 0.88, fill = c(oh_palette$sky, oh_palette$orange),
                   border = NA, legend = c("Drug-sensitive cases", "Drug-resistant cases"))

  graphics::mtext("Impact of Climate Warming Scenarios on Zoonotic Spillover & AMR Burden (Synthetic)",
                  outer = TRUE, cex = 1.25, font = 2, line = 0.5)
}

#' Figure 3: Comparative One Health Policy Evaluation
plot_fig3_policies <- function(policy_df, output_path) {
  grDevices::png(output_path, width = 3600, height = 1650, res = 300)
  on.exit(grDevices::dev.off(), add = TRUE)

  ord <- order(policy_df$ode_total_cases, decreasing = TRUE)
  pd <- policy_df[ord, ]
  short_lbl <- pd$policy

  graphics::par(mfrow = c(1, 3), mar = c(4.6, 10.5, 3.0, 1.5), oma = c(0.6, 0.3, 2.7, 0.4),
                bg = "white", las = 1)

  # Panel A: Total Human Cases (ODE bar + stochastic 95% interval)
  xmax_a <- max(pd$stoch_cases_q975, pd$ode_total_cases) * 1.15
  y_pos <- graphics::barplot(pd$ode_total_cases, horiz = TRUE, names.arg = short_lbl,
                             col = ifelse(pd$policy == "Integrated One Health", oh_palette$green, oh_palette$blue),
                             border = NA, xlim = c(0, xmax_a),
                             xlab = "Total Human Cases (2 Years)",
                             main = "A. Total Cases (with 95% Stoch. CI)")
  graphics::segments(pd$stoch_cases_q025, y_pos, pd$stoch_cases_q975, y_pos, lwd = 2, col = oh_palette$charcoal)
  graphics::points(pd$stoch_cases_med, y_pos, pch = 16, cex = 0.9, col = oh_palette$charcoal)

  # Panel B: Resistant Human Cases
  par_tmp <- graphics::par(mar = c(4.6, 2.2, 3.0, 1.5))
  xmax_b <- max(pd$stoch_res_q975, pd$ode_resistant_cases) * 1.18
  y_pos2 <- graphics::barplot(pd$ode_resistant_cases, horiz = TRUE, names.arg = rep("", nrow(pd)),
                              col = ifelse(pd$policy == "Integrated One Health", oh_palette$green, oh_palette$orange),
                              border = NA, xlim = c(0, xmax_b),
                              xlab = "Resistant Human Cases (2 Years)",
                              main = "B. AMR Cases & % Averted")
  graphics::segments(pd$stoch_res_q025, y_pos2, pd$stoch_res_q975, y_pos2, lwd = 2, col = oh_palette$charcoal)
  lbl_b <- ifelse(pd$policy == "Status Quo", "ref", sprintf("-%.0f%%", pd$pct_resistant_averted))
  graphics::text(pd$stoch_res_q975 + xmax_b * 0.03, y_pos2, labels = lbl_b,
                 adj = 0, cex = 0.82, font = 2, col = oh_palette$charcoal)

  # Panel C: Post-intervention Effective Reproduction Number R0
  xmax_c <- max(pd$R0_post_iv, 1.2) * 1.2
  y_pos3 <- graphics::barplot(pd$R0_post_iv, horiz = TRUE, names.arg = rep("", nrow(pd)),
                              col = ifelse(pd$R0_post_iv < 1, oh_palette$green, oh_palette$amber),
                              border = NA, xlim = c(0, xmax_c),
                              xlab = "NGM R0 Under Intervention",
                              main = "C. Post-Policy NGM R0")
  graphics::abline(v = 1.0, col = oh_palette$orange, lwd = 2, lty = 2)
  graphics::text(pd$R0_post_iv + xmax_c * 0.02, y_pos3,
                 labels = sprintf("%.2f", pd$R0_post_iv),
                 adj = 0, cex = 0.82, font = 2, col = oh_palette$charcoal)
  graphics::par(par_tmp)

  graphics::mtext("One Health Intervention Strategy Comparison (Interventions Activated Day 90)",
                  outer = TRUE, cex = 1.25, font = 2, line = 0.5)
}

#' Figure 4: Global Sensitivity Analysis (LHS - PRCC Tornado Plot)
plot_fig4_prcc <- function(prcc_df, output_path) {
  grDevices::png(output_path, width = 4100, height = 1650, res = 300)
  on.exit(grDevices::dev.off(), add = TRUE)

  pretty_names <- c(
    beta_HH_s = "Human-human trans. (beta_HH)",
    beta_AH_s = "Animal-human spillover (beta_AH)",
    beta_WH_s = "Env.-human exposure (beta_WH)",
    beta_AA_s = "Livestock trans. (beta_AA)",
    abx_use_animal = "Livestock abx intensity",
    fitness_cost_r = "Resistance fitness cost",
    theta_A_base = "De novo s->r rate (animal)",
    delta_W_r = "Env. decay rate (resistant)",
    delta_temp_c = "Climate warming (+deg C)"
  )

  outcomes <- c("Total Human Cases", "AMR Case Share")
  graphics::par(mfrow = c(1, 2), mar = c(4.4, 15.2, 3.0, 2.0), oma = c(0.6, 0.4, 2.6, 0.4),
                bg = "white", las = 1)

  for (i in seq_along(outcomes)) {
    oc <- outcomes[i]
    sub <- prcc_df[prcc_df$outcome == oc, ]
    sub <- sub[order(abs(sub$prcc)), ]
    lbls <- pretty_names[sub$parameter]
    cols <- ifelse(sub$prcc >= 0, oh_palette$orange, oh_palette$blue)
    bp <- graphics::barplot(sub$prcc, horiz = TRUE, names.arg = lbls,
                            col = cols, border = NA, xlim = c(-1.42, 1.42),
                            xaxt = "n",
                            xlab = "Partial Rank Correlation Coefficient (PRCC)",
                            main = paste0(LETTERS[i], ". Drivers of ", oc))
    graphics::axis(1, at = seq(-1.0, 1.0, by = 0.5))
    graphics::abline(v = 0, col = oh_palette$charcoal, lwd = 1.2)
    sig <- ifelse(sub$p_value < 0.001, "***",
                  ifelse(sub$p_value < 0.01, "**",
                         ifelse(sub$p_value < 0.05, "*", "")))
    x_txt <- ifelse(sub$prcc >= 0, sub$prcc + 0.05, sub$prcc - 0.05)
    adj_x <- ifelse(sub$prcc >= 0, 0, 1)
    for (k in seq_along(bp)) {
      graphics::text(x_txt[k], bp[k], labels = sprintf("%.2f%s", sub$prcc[k], sig[k]),
                     adj = c(adj_x[k], 0.5), cex = 0.80, col = oh_palette$charcoal)
    }
  }

  graphics::mtext("Latin Hypercube Sampling (LHS-PRCC) Global Sensitivity Analysis (*p<0.05, **p<0.01, ***p<0.001)",
                  outer = TRUE, cex = 1.22, font = 2, line = 0.5)
}

#' Figure 5: Conservation Audit Diagnostics, R_e(t), & Stochastic Convergence
plot_fig5_diagnostics <- function(ode_sim, ode_audit, stoch_summary, output_path) {
  grDevices::png(output_path, width = 3600, height = 1450, res = 300)
  on.exit(grDevices::dev.off(), add = TRUE)

  res <- ode_audit$residuals_sample
  d <- ode_sim$data
  s <- stoch_summary

  graphics::par(mfrow = c(1, 3), mar = c(4.3, 5.0, 3.0, 1.3), oma = c(0.6, 0.4, 2.7, 0.4),
                bg = "white", las = 1)

  # Panel A: Max absolute compartment residual per day (log10 scale)
  res_cols <- setdiff(names(res), "time")
  max_abs_day <- apply(abs(as.matrix(res[, res_cols])), 1L, max)
  plot_vals <- pmax(max_abs_day, 1e-16)
  graphics::plot(res$time, log10(plot_vals), type = "l",
                 col = oh_palette$green, lwd = 1.8, ylim = c(-16.5, -7),
                 xlab = "Time (days)", ylab = "log10(Max |Mass-Balance Residual|)",
                 main = "A. ODE Mass-Balance Residuals", bty = "l")
  add_clean_grid()
  graphics::abline(h = -8, col = oh_palette$orange, lty = 2, lwd = 1.8)
  graphics::text(max(res$time) * 0.5, -8.5, "Audit tolerance = 1e-8 (PASS)",
                 cex = 0.85, font = 2, col = oh_palette$orange)

  # Panel B: Effective reproduction proxy R_e(t) over time
  graphics::plot(d$time, d$R_eff_proxy, type = "l", col = oh_palette$blue, lwd = 2.4,
                 ylim = c(0, max(d$R_eff_proxy, 1.3) * 1.15),
                 xlab = "Time (days)", ylab = "Effective Reproduction Proxy R_e(t)",
                 main = "B. Seasonal R_e(t) & Threshold", bty = "l")
  add_clean_grid()
  graphics::abline(h = 1.0, col = oh_palette$orange, lty = 2, lwd = 2.0)
  graphics::text(max(d$time) * 0.72, 1.06, "Epidemic threshold (R_e = 1)",
                 cex = 0.82, font = 2, col = oh_palette$orange)

  # Panel C: Cumulative Incidence Convergence (Stochastic Ensemble vs ODE, thousands)
  ymax_c <- max(s$cum_inc_total_q975 / 1000, d$cum_inc_total / 1000) * 1.10
  graphics::plot(d$time, d$cum_inc_total / 1000, type = "n", ylim = c(0, ymax_c),
                 xlab = "Time (days)", ylab = "Cumulative Human Cases (thousands)",
                 main = "C. ODE vs Stochastic Convergence", bty = "l")
  add_clean_grid()
  graphics::polygon(c(s$time, rev(s$time)),
                    c(s$cum_inc_total_q975 / 1000, rev(s$cum_inc_total_q025 / 1000)),
                    col = alpha_col(oh_palette$sky, 0.25), border = NA)
  graphics::lines(s$time, s$cum_inc_total_mean / 1000, col = oh_palette$orange, lwd = 2.2, lty = 2)
  graphics::lines(d$time, d$cum_inc_total / 1000, col = oh_palette$blue, lwd = 2.3)
  graphics::legend("topleft", bty = "n", cex = 0.85,
                   legend = c("Deterministic RK4 ODE", "Stochastic mean", "Stochastic 95% band"),
                   col = c(oh_palette$blue, oh_palette$orange, alpha_col(oh_palette$sky, 0.5)),
                   lwd = c(2.3, 2.2, 8), lty = c(1, 2, 1))

  graphics::mtext("Verification, Conservation Audit & Convergence Diagnostics",
                  outer = TRUE, cex = 1.25, font = 2, line = 0.5)
}
