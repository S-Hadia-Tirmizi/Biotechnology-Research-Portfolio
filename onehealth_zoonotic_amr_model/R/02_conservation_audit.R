# ==============================================================================
# 02_conservation_audit.R
# Mass-Balance Conservation & Epidemiological Invariant Audit Engine
#
# Provides structured, machine-checkable verification across deterministic ODE
# and stochastic multinomial One Health simulations:
#   - Exact per-step compartment flow-accounting residuals (Human, Animal, Env)
#   - Total demographic closure checks (including disease-induced mortality D_H)
#   - Positivity, finiteness, integrality (stochastic), and proportion bounds
#   - Cumulative incidence & mortality monotonicity checks
#   - Stochastic-ensemble vs. deterministic-ODE agreement check
#
# Returns tidy audit tables suitable for automated CI gates and thesis appendices.
# ==============================================================================

#' Compute per-step residual vectors for all 13 compartments + totals
#'
#' @param df Single-trajectory data frame from ODE or stochastic simulation.
#' @return Data frame of residuals (LHS - RHS) indexed by time step (t >= 1).
compute_balance_residuals <- function(df) {
  idx <- 2:nrow(df)
  prev <- idx - 1L

  data.frame(
    time = df$time[idx],
    # Human compartments
    res_S_H = (df$S_H[idx] - df$S_H[prev]) -
      (df$f_h_birth[idx] - df$f_h_exp_s[idx] - df$f_h_exp_r[idx] + df$f_h_wane[idx] - df$f_h_nat_SH[idx]),
    res_E_H_s = (df$E_H_s[idx] - df$E_H_s[prev]) -
      (df$f_h_exp_s[idx] - df$f_h_inc_s[idx] - df$f_h_nat_EHs[idx]),
    res_E_H_r = (df$E_H_r[idx] - df$E_H_r[prev]) -
      (df$f_h_exp_r[idx] - df$f_h_inc_r[idx] - df$f_h_nat_EHr[idx]),
    res_I_H_s = (df$I_H_s[idx] - df$I_H_s[prev]) -
      (df$f_h_inc_s[idx] - df$f_h_rec_s[idx] - df$f_h_dth_s[idx] - df$f_h_sel_sr[idx] - df$f_h_nat_IHs[idx]),
    res_I_H_r = (df$I_H_r[idx] - df$I_H_r[prev]) -
      (df$f_h_inc_r[idx] + df$f_h_sel_sr[idx] - df$f_h_rec_r[idx] - df$f_h_dth_r[idx] - df$f_h_nat_IHr[idx]),
    res_R_H = (df$R_H[idx] - df$R_H[prev]) -
      (df$f_h_rec_s[idx] + df$f_h_rec_r[idx] - df$f_h_wane[idx] - df$f_h_nat_RH[idx]),
    res_D_H = (df$D_H[idx] - df$D_H[prev]) -
      (df$f_h_dth_s[idx] + df$f_h_dth_r[idx]),
    # Human total demographic closure
    res_N_H_closure = ((df$N_H[idx] + df$D_H[idx]) - (df$N_H[prev] + df$D_H[prev])) -
      (df$f_h_birth[idx] - (df$f_h_nat_SH[idx] + df$f_h_nat_EHs[idx] + df$f_h_nat_EHr[idx] +
                            df$f_h_nat_IHs[idx] + df$f_h_nat_IHr[idx] + df$f_h_nat_RH[idx])),
    # Animal compartments
    res_S_A = (df$S_A[idx] - df$S_A[prev]) -
      (df$f_a_birth[idx] - df$f_a_inf_s[idx] - df$f_a_inf_r[idx] - df$f_a_vac[idx] +
       df$f_a_rec_s[idx] + df$f_a_rec_r[idx] + df$f_a_wane[idx] - df$f_a_nat_SA[idx]),
    res_I_A_s = (df$I_A_s[idx] - df$I_A_s[prev]) -
      (df$f_a_inf_s[idx] + df$f_a_vinf_s[idx] - df$f_a_rec_s[idx] - df$f_a_sel_sr[idx] - df$f_a_nat_IAs[idx]),
    res_I_A_r = (df$I_A_r[idx] - df$I_A_r[prev]) -
      (df$f_a_inf_r[idx] + df$f_a_vinf_r[idx] + df$f_a_sel_sr[idx] - df$f_a_rec_r[idx] - df$f_a_nat_IAr[idx]),
    res_V_A = (df$V_A[idx] - df$V_A[prev]) -
      (df$f_a_vac[idx] - df$f_a_wane[idx] - df$f_a_vinf_s[idx] - df$f_a_vinf_r[idx] - df$f_a_nat_VA[idx]),
    # Animal total demographic closure
    res_N_A_closure = (df$N_A[idx] - df$N_A[prev]) -
      (df$f_a_birth[idx] - (df$f_a_nat_SA[idx] + df$f_a_nat_IAs[idx] + df$f_a_nat_IAr[idx] + df$f_a_nat_VA[idx])),
    # Environmental compartments
    res_W_s = (df$W_s[idx] - df$W_s[prev]) - (df$f_w_shed_s[idx] - df$f_w_dec_s[idx]),
    res_W_r = (df$W_r[idx] - df$W_r[prev]) - (df$f_w_shed_r[idx] - df$f_w_dec_r[idx])
  )
}

#' Audit a single trajectory dataframe for conservation and epidemiological invariants
#'
#' @param df Single simulation data frame.
#' @param label Run label (e.g., "ODE_baseline" or "Stoch_rep_01").
#' @param tol Numerical tolerance for conservation checks (default 1e-8).
#' @param check_integers Logical; verify living host compartments are exact integers.
#' @return Data frame summarizing each check (check_name, domain, max_violation,
#'         tolerance, status, worst_time).
audit_trajectory <- function(df, label = "run", tol = 1e-8, check_integers = FALSE) {
  res <- compute_balance_residuals(df)
  res_cols <- setdiff(names(res), "time")

  records <- list()
  add_rec <- function(name, domain, max_viol, t_worst, pass) {
    records[[length(records) + 1L]] <<- data.frame(
      run = label,
      check_name = name,
      domain = domain,
      max_violation = max_viol,
      tolerance = tol,
      worst_time = t_worst,
      status = if (isTRUE(pass)) "PASS" else "FAIL",
      stringsAsFactors = FALSE
    )
  }

  # 1. Compartment & total demographic flow-balance checks
  for (col in res_cols) {
    abs_v <- abs(res[[col]])
    mx <- max(abs_v, na.rm = TRUE)
    wt <- if (any(!is.na(abs_v))) res$time[which.max(abs_v)] else NA_integer_
    dom <- if (grepl("_H", col)) "Human" else if (grepl("_A", col)) "Animal" else "Environment"
    add_rec(col, dom, mx, wt, is.finite(mx) && mx <= tol)
  }

  # 2. Finiteness and non-negativity across all compartments
  comp_cols <- c("S_H", "E_H_s", "E_H_r", "I_H_s", "I_H_r", "R_H", "D_H",
                 "S_A", "I_A_s", "I_A_r", "V_A", "W_s", "W_r")
  min_val <- min(as.matrix(df[, comp_cols]), na.rm = TRUE)
  any_bad <- any(!is.finite(as.matrix(df[, comp_cols])))
  add_rec("non_negative_and_finite", "All", max(0, -min_val), NA_integer_, !any_bad && min_val >= -tol)

  # 3. Monotonicity of cumulative trackers
  mono_cols <- c("D_H", "cum_inc_s", "cum_inc_r", "cum_inc_total", "cum_spillover")
  for (mc in mono_cols) {
    d <- diff(df[[mc]])
    neg_mx <- max(0, -min(d))
    wt <- if (min(d) < 0) df$time[which.min(d) + 1L] else NA_integer_
    add_rec(paste0("monotone_", mc), "Epidemiology", neg_mx, wt, neg_mx <= tol)
  }

  # 4. AMR proportion bounds [0, 1]
  prop_cols <- c("amr_share_human", "amr_share_animal", "amr_share_env")
  for (pc in prop_cols) {
    v <- df[[pc]]
    viol <- max(c(0, -min(v, na.rm = TRUE), max(v, na.rm = TRUE) - 1))
    add_rec(paste0("bounds_01_", pc), "AMR", viol, NA_integer_, all(is.finite(v)) && viol <= tol)
  }

  # 5. Integrality check for discrete stochastic hosts
  if (check_integers) {
    host_cols <- c("S_H", "E_H_s", "E_H_r", "I_H_s", "I_H_r", "R_H", "D_H",
                   "S_A", "I_A_s", "I_A_r", "V_A")
    mat_h <- as.matrix(df[, host_cols])
    int_err <- max(abs(mat_h - round(mat_h)))
    add_rec("integer_host_counts", "Stochastic", int_err, NA_integer_, int_err == 0)
  }

  do.call(rbind, records)
}

#' Audit an `oh_sim` (deterministic ODE) or `oh_stochastic_sim` object
#'
#' @param sim_obj Simulation object returned by simulate_onehealth_ode() or
#'                simulate_onehealth_stochastic().
#' @param tol Tolerance threshold (default 1e-8 for ODE, 1e-9 for stochastic).
#' @return List containing full audit table, aggregate pass flag, and residual frame.
audit_simulation <- function(sim_obj, tol = NULL) {
  if (inherits(sim_obj, "oh_sim")) {
    tol_use <- if (is.null(tol)) 1e-8 else tol
    tbl <- audit_trajectory(sim_obj$data, label = "ODE", tol = tol_use, check_integers = FALSE)
    res_df <- compute_balance_residuals(sim_obj$data)
  } else if (inherits(sim_obj, "oh_stochastic_sim")) {
    tol_use <- if (is.null(tol)) 1e-9 else tol
    tbls <- lapply(seq_along(sim_obj$replicates), function(i) {
      audit_trajectory(sim_obj$replicates[[i]], label = sprintf("Stoch_%02d", i),
                       tol = tol_use, check_integers = TRUE)
    })
    tbl <- do.call(rbind, tbls)
    res_df <- compute_balance_residuals(sim_obj$replicates[[1L]])
  } else {
    stop("Unsupported object class for audit_simulation(): ", paste(class(sim_obj), collapse = ", "))
  }

  list(
    passed = all(tbl$status == "PASS"),
    n_checks = nrow(tbl),
    n_failed = sum(tbl$status != "PASS"),
    max_residual = max(tbl$max_violation, na.rm = TRUE),
    audit_table = tbl,
    residuals_sample = res_df
  )
}

#' Compare stochastic ensemble mean against deterministic ODE trajectory
#'
#' @param ode_sim Object of class `oh_sim`.
#' @param stoch_summary Output of summarize_stochastic_ensemble().
#' @return Data frame with normalized RMSE and Pearson correlation per key metric.
check_stochastic_ode_agreement <- function(ode_sim, stoch_summary) {
  metrics <- c("I_H_total", "I_H_r", "I_A_total", "W_total", "cum_inc_total")
  rows <- lapply(metrics, function(m) {
    y_ode <- ode_sim$data[[m]]
    y_sto <- stoch_summary[[paste0(m, "_mean")]]
    rmse <- sqrt(mean((y_ode - y_sto)^2))
    scale_ref <- max(1e-9, max(y_ode) - min(y_ode))
    nrmse <- rmse / scale_ref
    corr <- if (stats::sd(y_ode) > 0 && stats::sd(y_sto) > 0) stats::cor(y_ode, y_sto) else NA_real_
    data.frame(
      metric = m,
      rmse = rmse,
      nrmse = nrmse,
      pearson_r = corr,
      ode_final = y_ode[length(y_ode)],
      stoch_mean_final = y_sto[length(y_sto)],
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}
