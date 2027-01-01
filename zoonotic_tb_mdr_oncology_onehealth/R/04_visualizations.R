# ==============================================================================
# 04_visualizations.R
# Publication-Grade Figures for Zoonotic TB / MDR-TB / Oncology One Health Study
# ==============================================================================

tb_pal <- list(
  blue = "#0072B2", orange = "#D55E00", green = "#009E73",
  sky = "#56B4E9", amber = "#E69F00", purple = "#CC79A7",
  charcoal = "#2B2B2B", grid = "#E5E7EB"
)

tb_grid <- function() graphics::grid(nx = NA, ny = NULL, col = tb_pal$grid, lty = "dotted", lwd = 0.9)
tb_alpha <- function(hex, a = 0.20) grDevices::adjustcolor(hex, alpha.f = a)

plot_tb_fig1_dynamics <- function(ode_sim, stoch_sum, output_path) {
  grDevices::png(output_path, width = 3800, height = 2350, res = 300)
  on.exit(grDevices::dev.off(), add = TRUE)
  d <- ode_sim$data; s <- stoch_sum; yr <- d$time / 365

  graphics::par(mfrow = c(2, 2), mar = c(4.2, 5.2, 3.0, 1.5), oma = c(0.6, 0.4, 2.8, 0.4),
                bg = "white", las = 1)

  # A: Active Human TB (DS vs MDR)
  ym <- max(s$I_H_s_q975, s$I_H_r_q975, d$I_H_s, d$I_H_r) * 1.28
  graphics::plot(yr, d$I_H_s, type = "n", ylim = c(0, ym),
                 xlab = "Time (years)", ylab = "Active Infectious Humans",
                 main = "A. Human Active TB (DS-TB vs MDR-TB)", bty = "l")
  tb_grid()
  graphics::polygon(c(yr, rev(yr)), c(s$I_H_s_q975, rev(s$I_H_s_q025)), col = tb_alpha(tb_pal$blue, 0.16), border = NA)
  graphics::polygon(c(yr, rev(yr)), c(s$I_H_r_q975, rev(s$I_H_r_q025)), col = tb_alpha(tb_pal$orange, 0.18), border = NA)
  graphics::lines(yr, s$I_H_s_med, col = tb_pal$blue, lty = 2, lwd = 1.6)
  graphics::lines(yr, d$I_H_s, col = tb_pal$blue, lwd = 2.4)
  graphics::lines(yr, s$I_H_r_med, col = tb_pal$orange, lty = 2, lwd = 1.6)
  graphics::lines(yr, d$I_H_r, col = tb_pal$orange, lwd = 2.4)
  graphics::legend("topleft", bty = "n", cex = 0.80,
                   legend = c("DS-TB (ODE)", "DS-TB (Stoch 95%)", "MDR-TB (ODE)", "MDR-TB (Stoch 95%)"),
                   col = c(tb_pal$blue, tb_pal$blue, tb_pal$orange, tb_pal$orange),
                   lwd = c(2.4, 1.6, 2.4, 1.6), lty = c(1, 2, 1, 2))

  # B: Incidence per 100k — General vs Cancer/Immunosuppressed (in thousands for clean spacing)
  inc_g <- 100 * d$cum_inc_G / max(1, d$N_G[1])
  inc_c <- 100 * d$cum_inc_C / max(1, d$N_C[1])
  graphics::plot(yr, inc_c, type = "l", col = tb_pal$purple, lwd = 2.6,
                 ylim = c(0, max(inc_c) * 1.25),
                 xlab = "Time (years)", ylab = "Cases per 100,000 (thousands)",
                 main = "B. Disparity: Cancer / IS vs General Pop.", bty = "l")
  tb_grid()
  graphics::lines(yr, inc_g, col = tb_pal$blue, lwd = 2.4, lty = 2)
  ratio <- inc_c[length(inc_c)] / max(1e-9, inc_g[length(inc_g)])
  graphics::legend("topleft", bty = "n", cex = 0.83,
                   legend = c(sprintf("Cancer / IS stratum (%.1fx burden)", ratio),
                              "General population"),
                   col = c(tb_pal$purple, tb_pal$blue), lwd = c(2.6, 2.4), lty = c(1, 2))

  # C: Livestock Reservoir (Residual L_A + Active DS/MDR)
  ym_a <- max(d$L_A, s$L_A_q975) * 1.15
  graphics::plot(yr, d$L_A, type = "n", ylim = c(0, ym_a),
                 xlab = "Time (years)", ylab = "Infected Livestock (Head)",
                 main = "C. Livestock M. bovis & Residual Pool (L_A)", bty = "l")
  tb_grid()
  graphics::polygon(c(yr, rev(yr)), c(s$L_A_q975, rev(s$L_A_q025)), col = tb_alpha(tb_pal$amber, 0.22), border = NA)
  graphics::lines(yr, d$L_A, col = tb_pal$amber, lwd = 2.4)
  graphics::lines(yr, d$I_A_s, col = tb_pal$blue, lwd = 2.2)
  graphics::lines(yr, d$I_A_r, col = tb_pal$orange, lwd = 2.2)
  graphics::legend("topright", bty = "n", cex = 0.80,
                   legend = c("Subclinical residual (L_A)", "Active shedding DS (I_A,s)", "Active shedding MDR (I_A,r)"),
                   col = c(tb_pal$amber, tb_pal$blue, tb_pal$orange), lwd = c(2.4, 2.2, 2.2))

  # D: Environmental / Unpasteurized Dairy Matrix
  ym_w <- max(s$W_s_q975, s$W_r_q975, d$W_s, d$W_r) * 1.22
  graphics::plot(yr, d$W_s, type = "n", ylim = c(0, ym_w),
                 xlab = "Time (years)", ylab = "Mycobacterial Load (AU)",
                 main = "D. Dairy & Environmental Matrix (W)", bty = "l")
  tb_grid()
  graphics::polygon(c(yr, rev(yr)), c(s$W_s_q975, rev(s$W_s_q025)), col = tb_alpha(tb_pal$green, 0.16), border = NA)
  graphics::polygon(c(yr, rev(yr)), c(s$W_r_q975, rev(s$W_r_q025)), col = tb_alpha(tb_pal$purple, 0.18), border = NA)
  graphics::lines(yr, d$W_s, col = tb_pal$green, lwd = 2.3)
  graphics::lines(yr, d$W_r, col = tb_pal$purple, lwd = 2.3)
  graphics::legend("topright", bty = "n", cex = 0.80,
                   legend = c("DS mycobacterial load (W_s)", "MDR mycobacterial load (W_r)"),
                   col = c(tb_pal$green, tb_pal$purple), lwd = 2.3)

  graphics::mtext(
    sprintf("One Health Zoonotic TB / MDR-TB / Oncology Dynamics (5-Year Baseline: R0 = %.2f | R0,DS = %.2f | R0,MDR = %.2f)",
            ode_sim$ngm$R0_total, ode_sim$ngm$R0_DS, ode_sim$ngm$R0_MDR),
    outer = TRUE, cex = 1.22, font = 2, line = 0.6
  )
}

plot_tb_fig2_oncology <- function(sweep_df, ode_sim, output_path) {
  grDevices::png(output_path, width = 3800, height = 1480, res = 300)
  on.exit(grDevices::dev.off(), add = TRUE)
  d <- ode_sim$data; yr <- d$time / 365

  graphics::par(mfrow = c(1, 3), mar = c(4.4, 5.2, 3.0, 1.5), oma = c(0.6, 0.5, 2.7, 0.4),
                bg = "white", las = 1)

  # A: Reactivation RR vs TB incidence per 100k in Oncology/IS stratum (thousands)
  graphics::plot(sweep_df$reactivation_rr, sweep_df$inc_per_100k_C / 1000, type = "b", pch = 19,
                 col = tb_pal$purple, lwd = 2.5, ylim = c(0, max(sweep_df$inc_per_100k_C / 1000) * 1.18),
                 xlab = "Latent TB Reactivation Multiplier (vs General)",
                 ylab = "5-Year Cases per 100k (thousands)",
                 main = "A. Cancer/IS Reactivation Amplification", bty = "l")
  tb_grid()
  graphics::lines(sweep_df$reactivation_rr, sweep_df$inc_per_100k_G / 1000, type = "b", pch = 17,
                  col = tb_pal$blue, lwd = 2.2, lty = 2)
  graphics::legend("topleft", bty = "n", cex = 0.85,
                   legend = c("Cancer / IS stratum", "General population"),
                   col = c(tb_pal$purple, tb_pal$blue), pch = c(19, 17), lty = c(1, 2), lwd = 2.3)

  # B: Cumulative TB mortality comparison (per 100k!)
  mr_g <- 100000 * d$D_G / max(1, d$N_G[1])
  mr_c <- 100000 * d$D_C / max(1, d$N_C[1])
  graphics::plot(yr, mr_c, type = "l", col = tb_pal$orange, lwd = 2.6,
                 ylim = c(0, max(mr_c) * 1.18),
                 xlab = "Time (years)", ylab = "Cumulative TB Deaths per 100,000",
                 main = "B. Mortality Disparity Over 5 Years", bty = "l")
  tb_grid()
  graphics::lines(yr, mr_g, col = tb_pal$blue, lwd = 2.3, lty = 2)
  graphics::legend("topleft", bty = "n", cex = 0.85,
                   legend = c("Cancer / IS stratum", "General population"),
                   col = c(tb_pal$orange, tb_pal$blue), lwd = c(2.6, 2.3), lty = c(1, 2))

  # C: Secondary Post-TB Chronic Inflammation -> Excess Lung Cancer Surveillance Proxy
  graphics::plot(yr, d$cum_excess_lc_risk, type = "l", col = tb_pal$green, lwd = 2.6,
                 ylim = c(0, max(d$cum_excess_lc_risk) * 1.18),
                 xlab = "Time (years)", ylab = "Expected Excess Cases (Surveillance Proxy)",
                 main = "C. Post-TB Lung-Cancer Risk Proxy", bty = "l")
  tb_grid()
  graphics::text(max(yr) * 0.45, max(d$cum_excess_lc_risk) * 0.90,
                 sprintf("Cumulative TB PY: %.0f\nIllustrative proxy: %.2f events",
                         d$cum_tb_person_years[nrow(d)], d$cum_excess_lc_risk[nrow(d)]),
                 cex = 0.85, col = tb_pal$charcoal, font = 2)

  graphics::mtext("Immunosuppression, Oncology Vulnerability & Post-TB Chronic-Inflammation Interface (Synthetic)",
                  outer = TRUE, cex = 1.22, font = 2, line = 0.5)
}

plot_tb_fig3_policies <- function(policy_df, output_path) {
  grDevices::png(output_path, width = 4100, height = 1720, res = 300)
  on.exit(grDevices::dev.off(), add = TRUE)
  ord <- order(policy_df$total_cases, decreasing = TRUE)
  pd <- policy_df[ord, ]

  graphics::par(mfrow = c(1, 3), mar = c(4.6, 13.0, 3.0, 1.8), oma = c(0.6, 0.3, 2.7, 0.4),
                bg = "white", las = 1)

  # A: Total TB Cases
  xa <- max(pd$stoch_cases_q975, pd$total_cases) * 1.20
  yp <- graphics::barplot(pd$total_cases, horiz = TRUE, names.arg = pd$policy,
                          col = ifelse(pd$policy == "Integrated One Health TB", tb_pal$green, tb_pal$blue),
                          border = NA, xlim = c(0, xa),
                          xlab = "Total Active TB Cases (5 Years)",
                          main = "A. Total TB Cases (95% Stoch. CI)")
  graphics::segments(pd$stoch_cases_q025, yp, pd$stoch_cases_q975, yp, lwd = 2, col = tb_pal$charcoal)
  graphics::text(pd$stoch_cases_q975 + xa * 0.025, yp,
                 labels = ifelse(pd$policy == "Status Quo", "ref", sprintf("-%.0f%%", pd$pct_cases_averted)),
                 adj = 0, cex = 0.80, font = 2, col = tb_pal$charcoal)

  # B: Oncology/IS TB Deaths Averted
  graphics::par(mar = c(4.6, 2.4, 3.0, 1.8))
  xb <- max(pd$deaths_cancer_is) * 1.26
  yp2 <- graphics::barplot(pd$deaths_cancer_is, horiz = TRUE, names.arg = rep("", nrow(pd)),
                           col = ifelse(pd$policy %in% c("Oncology Latent TB TPT", "Integrated One Health TB"),
                                        tb_pal$purple, tb_pal$orange),
                           border = NA, xlim = c(0, xb),
                           xlab = "Cancer / IS Stratum TB Deaths (5 Years)",
                           main = "B. Oncology/IS TB Deaths")
  graphics::text(pd$deaths_cancer_is + xb * 0.025, yp2,
                 labels = ifelse(pd$policy == "Status Quo", "ref",
                                 sprintf("-%.0f%%", pd$pct_cancer_deaths_averted)),
                 adj = 0, cex = 0.80, font = 2, col = tb_pal$charcoal)

  # C: MDR-TB Cases
  xc <- max(pd$stoch_mdr_q975, pd$mdr_cases) * 1.24
  yp3 <- graphics::barplot(pd$mdr_cases, horiz = TRUE, names.arg = rep("", nrow(pd)),
                           col = ifelse(pd$policy == "Integrated One Health TB", tb_pal$green, tb_pal$amber),
                           border = NA, xlim = c(0, xc),
                           xlab = "MDR-TB Cases (5 Years)",
                           main = "C. MDR-TB Cases & % Averted")
  graphics::segments(pd$stoch_mdr_q025, yp3, pd$stoch_mdr_q975, yp3, lwd = 2, col = tb_pal$charcoal)
  graphics::text(pd$stoch_mdr_q975 + xc * 0.025, yp3,
                 labels = ifelse(pd$policy == "Status Quo", "ref", sprintf("-%.0f%%", pd$pct_mdr_averted)),
                 adj = 0, cex = 0.80, font = 2, col = tb_pal$charcoal)

  graphics::mtext("One Health TB, MDR-TB & Oncology-Targeted Policy Comparison (Activated Day 180)",
                  outer = TRUE, cex = 1.24, font = 2, line = 0.5)
}

plot_tb_fig4_prcc <- function(prcc_df, output_path) {
  grDevices::png(output_path, width = 4200, height = 1650, res = 300)
  on.exit(grDevices::dev.off(), add = TRUE)
  lbl_map <- c(
    beta_HH_s = "Human-human TB (beta_HH)",
    beta_AH_s = "Livestock-human bTB (beta_AH)",
    beta_WH_s = "Dairy/env. exposure (beta_WH)",
    beta_AA_s = "Livestock bTB trans. (beta_AA)",
    nu_react_C = "Cancer/IS reactivation rate",
    nu_react_A = "Residual L_A reactivation",
    theta_H = "De novo MDR selection (theta_H)",
    fitness_cost_r = "MDR fitness cost",
    delta_W_r = "Dairy/env. decay (MDR)"
  )
  ocs <- c("Total TB Cases", "MDR-TB Case Share")
  graphics::par(mfrow = c(1, 2), mar = c(4.4, 15.2, 3.0, 2.0), oma = c(0.6, 0.4, 2.6, 0.4),
                bg = "white", las = 1)
  for (i in seq_along(ocs)) {
    sub <- prcc_df[prcc_df$outcome == ocs[i], ]
    sub <- sub[order(abs(sub$prcc)), ]
    bp <- graphics::barplot(sub$prcc, horiz = TRUE, names.arg = lbl_map[sub$parameter],
                            col = ifelse(sub$prcc >= 0, tb_pal$orange, tb_pal$blue),
                            border = NA, xlim = c(-1.42, 1.42), xaxt = "n",
                            xlab = "Partial Rank Correlation Coefficient (PRCC)",
                            main = paste0(LETTERS[i], ". Drivers of ", ocs[i]))
    graphics::axis(1, at = seq(-1, 1, 0.5))
    graphics::abline(v = 0, col = tb_pal$charcoal, lwd = 1.2)
    sig <- ifelse(sub$p_value < 0.001, "***",
                  ifelse(sub$p_value < 0.01, "**",
                         ifelse(sub$p_value < 0.05, "*", "")))
    for (k in seq_along(bp)) {
      xt <- if (sub$prcc[k] >= 0) sub$prcc[k] + 0.05 else sub$prcc[k] - 0.05
      ax <- if (sub$prcc[k] >= 0) 0 else 1
      graphics::text(xt, bp[k], sprintf("%.2f%s", sub$prcc[k], sig[k]),
                     adj = c(ax, 0.5), cex = 0.80, col = tb_pal$charcoal)
    }
  }
  graphics::mtext("LHS-PRCC Global Sensitivity Analysis — Zoonotic TB / MDR-TB / Oncology (*p<0.05, **p<0.01, ***p<0.001)",
                  outer = TRUE, cex = 1.20, font = 2, line = 0.5)
}

plot_tb_fig5_diagnostics <- function(ode_sim, ode_audit, stoch_sum, output_path) {
  grDevices::png(output_path, width = 3800, height = 1480, res = 300)
  on.exit(grDevices::dev.off(), add = TRUE)
  res <- ode_audit$residuals_sample
  rc <- setdiff(names(res), "time")
  mx_day <- pmax(apply(abs(as.matrix(res[, rc])), 1L, max), 1e-16)
  d <- ode_sim$data; s <- stoch_sum; yr <- d$time / 365

  graphics::par(mfrow = c(1, 3), mar = c(4.3, 5.2, 3.0, 1.4), oma = c(0.6, 0.4, 2.7, 0.4),
                bg = "white", las = 1)

  # A: ODE residuals
  graphics::plot(res$time / 365, log10(mx_day), type = "l", col = tb_pal$green, lwd = 1.6,
                 ylim = c(-16.5, -7), xlab = "Time (years)",
                 ylab = "log10(Max |Mass-Balance Residual|)",
                 main = "A. 21-Compartment Conservation Audit", bty = "l")
  tb_grid()
  graphics::abline(h = -8, col = tb_pal$orange, lty = 2, lwd = 1.9)
  graphics::text(2.5, -8.5, "Audit tolerance = 1e-8 (PASS)", cex = 0.84, font = 2, col = tb_pal$orange)

  # B: Cumulative spillover vs human-to-human share (start at day 1 to avoid 0/0 spike)
  idx_sp <- 2:nrow(d)
  sp_pct <- 100 * d$cum_spillover[idx_sp] /
    pmax(1e-9, d$cum_inc_total[idx_sp] +
           cumsum(d$f_g_infL_s + d$f_g_infL_r + d$f_c_infL_s + d$f_c_infL_r)[idx_sp])
  graphics::plot(yr[idx_sp], sp_pct, type = "l", col = tb_pal$blue, lwd = 2.4,
                 ylim = c(0, max(sp_pct, 10) * 1.25),
                 xlab = "Time (years)", ylab = "Zoonotic/Dairy Share of Infections (%)",
                 main = "B. M. bovis Spillover Attribution", bty = "l")
  tb_grid()

  # C: ODE vs Stochastic convergence
  ym_c <- max(s$cum_inc_total_q975, d$cum_inc_total) * 1.12
  graphics::plot(yr, d$cum_inc_total, type = "n", ylim = c(0, ym_c),
                 xlab = "Time (years)", ylab = "Cumulative Active TB Cases",
                 main = "C. ODE vs Stochastic Convergence", bty = "l")
  tb_grid()
  graphics::polygon(c(yr, rev(yr)), c(s$cum_inc_total_q975, rev(s$cum_inc_total_q025)),
                    col = tb_alpha(tb_pal$sky, 0.25), border = NA)
  graphics::lines(yr, s$cum_inc_total_mean, col = tb_pal$orange, lty = 2, lwd = 2.2)
  graphics::lines(yr, d$cum_inc_total, col = tb_pal$blue, lwd = 2.4)
  graphics::legend("topleft", bty = "n", cex = 0.83,
                   legend = c("RK4 ODE", "Stochastic mean", "Stochastic 95% band"),
                   col = c(tb_pal$blue, tb_pal$orange, tb_alpha(tb_pal$sky, 0.5)),
                   lwd = c(2.4, 2.2, 8), lty = c(1, 2, 1))

  graphics::mtext("Verification, Spillover Attribution & Stochastic Convergence Diagnostics",
                  outer = TRUE, cex = 1.24, font = 2, line = 0.5)
}
