# ==============================================================================
# 02_conservation_audit.R
# Mass-Balance Conservation & Epidemiological Invariant Auditor (TB One Health)
#
# Checks exact per-step stock-flow balancing across all 21 compartments plus
# independent demographic closures for:
#   - General human stratum (N_G + D_G)
#   - Cancer / immunosuppressed human stratum (N_C + D_C)
#   - Domestic livestock reservoir (N_A)
#   - Environmental / unpasteurized dairy matrix (W_s, W_r)
# Plus finiteness, non-negativity, monotonicity, proportion bounds, integer
# host counts (stochastic), and stochastic-vs-ODE convergence checks.
# ==============================================================================

compute_tb_residuals <- function(df) {
  i <- 2:nrow(df)
  p <- i - 1L

  data.frame(
    time = df$time[i],
    # General human stratum
    res_S_G = (df$S_G[i] - df$S_G[p]) - (df$f_g_birth[i] - df$f_g_infL_s[i] - df$f_g_infI_s[i] -
               df$f_g_infL_r[i] - df$f_g_infI_r[i] - df$f_g_nat_S[i]),
    res_L_G_s = (df$L_G_s[i] - df$L_G_s[p]) - (df$f_g_infL_s[i] + df$f_g_reinfL_s[i] -
                 df$f_g_react_s[i] - df$f_g_nat_Ls[i]),
    res_L_G_r = (df$L_G_r[i] - df$L_G_r[p]) - (df$f_g_infL_r[i] + df$f_g_reinfL_r[i] -
                 df$f_g_react_r[i] - df$f_g_nat_Lr[i]),
    res_I_G_s = (df$I_G_s[i] - df$I_G_s[p]) - (df$f_g_infI_s[i] + df$f_g_reinfI_s[i] + df$f_g_react_s[i] -
                 df$f_g_rec_s[i] - df$f_g_dth_s[i] - df$f_g_sel_sr[i] - df$f_g_nat_Is[i]),
    res_I_G_r = (df$I_G_r[i] - df$I_G_r[p]) - (df$f_g_infI_r[i] + df$f_g_reinfI_r[i] + df$f_g_react_r[i] +
                 df$f_g_sel_sr[i] - df$f_g_rec_r[i] - df$f_g_dth_r[i] - df$f_g_nat_Ir[i]),
    res_R_G = (df$R_G[i] - df$R_G[p]) - (df$f_g_rec_s[i] + df$f_g_rec_r[i] -
               df$f_g_reinfL_s[i] - df$f_g_reinfI_s[i] - df$f_g_reinfL_r[i] - df$f_g_reinfI_r[i] - df$f_g_nat_R[i]),
    res_D_G = (df$D_G[i] - df$D_G[p]) - (df$f_g_dth_s[i] + df$f_g_dth_r[i]),
    res_N_G_closure = ((df$N_G[i] + df$D_G[i]) - (df$N_G[p] + df$D_G[p])) -
      (df$f_g_birth[i] - (df$f_g_nat_S[i] + df$f_g_nat_Ls[i] + df$f_g_nat_Lr[i] +
                          df$f_g_nat_Is[i] + df$f_g_nat_Ir[i] + df$f_g_nat_R[i])),

    # Cancer / immunosuppressed human stratum
    res_S_C = (df$S_C[i] - df$S_C[p]) - (df$f_c_birth[i] - df$f_c_infL_s[i] - df$f_c_infI_s[i] -
               df$f_c_infL_r[i] - df$f_c_infI_r[i] - df$f_c_nat_S[i]),
    res_L_C_s = (df$L_C_s[i] - df$L_C_s[p]) - (df$f_c_infL_s[i] + df$f_c_reinfL_s[i] -
                 df$f_c_react_s[i] - df$f_c_tpt_s[i] - df$f_c_nat_Ls[i]),
    res_L_C_r = (df$L_C_r[i] - df$L_C_r[p]) - (df$f_c_infL_r[i] + df$f_c_reinfL_r[i] -
                 df$f_c_react_r[i] - df$f_c_tpt_r[i] - df$f_c_nat_Lr[i]),
    res_I_C_s = (df$I_C_s[i] - df$I_C_s[p]) - (df$f_c_infI_s[i] + df$f_c_reinfI_s[i] + df$f_c_react_s[i] -
                 df$f_c_rec_s[i] - df$f_c_dth_s[i] - df$f_c_sel_sr[i] - df$f_c_nat_Is[i]),
    res_I_C_r = (df$I_C_r[i] - df$I_C_r[p]) - (df$f_c_infI_r[i] + df$f_c_reinfI_r[i] + df$f_c_react_r[i] +
                 df$f_c_sel_sr[i] - df$f_c_rec_r[i] - df$f_c_dth_r[i] - df$f_c_nat_Ir[i]),
    res_R_C = (df$R_C[i] - df$R_C[p]) - (df$f_c_rec_s[i] + df$f_c_rec_r[i] + df$f_c_tpt_s[i] + df$f_c_tpt_r[i] -
               df$f_c_reinfL_s[i] - df$f_c_reinfI_s[i] - df$f_c_reinfL_r[i] - df$f_c_reinfI_r[i] - df$f_c_nat_R[i]),
    res_D_C = (df$D_C[i] - df$D_C[p]) - (df$f_c_dth_s[i] + df$f_c_dth_r[i]),
    res_N_C_closure = ((df$N_C[i] + df$D_C[i]) - (df$N_C[p] + df$D_C[p])) -
      (df$f_c_birth[i] - (df$f_c_nat_S[i] + df$f_c_nat_Ls[i] + df$f_c_nat_Lr[i] +
                          df$f_c_nat_Is[i] + df$f_c_nat_Ir[i] + df$f_c_nat_R[i])),

    # Livestock reservoir
    res_S_A = (df$S_A[i] - df$S_A[p]) - (df$f_a_birth[i] - df$f_a_infL_s[i] - df$f_a_infI_s[i] -
               df$f_a_infL_r[i] - df$f_a_infI_r[i] - df$f_a_vac[i] + df$f_a_wane[i] +
               df$f_a_cull_LA[i] + df$f_a_rec_s[i] + df$f_a_rec_r[i] - df$f_a_nat_S[i]),
    res_L_A = (df$L_A[i] - df$L_A[p]) - (df$f_a_infL_s[i] + df$f_a_infL_r[i] + df$f_a_vinfL_s[i] +
               df$f_a_vinfL_r[i] - df$f_a_react_s[i] - df$f_a_react_r[i] - df$f_a_cull_LA[i] - df$f_a_nat_LA[i]),
    res_I_A_s = (df$I_A_s[i] - df$I_A_s[p]) - (df$f_a_infI_s[i] + df$f_a_vinfI_s[i] + df$f_a_react_s[i] -
                 df$f_a_rec_s[i] - df$f_a_sel_sr[i] - df$f_a_nat_Is[i]),
    res_I_A_r = (df$I_A_r[i] - df$I_A_r[p]) - (df$f_a_infI_r[i] + df$f_a_vinfI_r[i] + df$f_a_react_r[i] +
                 df$f_a_sel_sr[i] - df$f_a_rec_r[i] - df$f_a_nat_Ir[i]),
    res_V_A = (df$V_A[i] - df$V_A[p]) - (df$f_a_vac[i] - df$f_a_wane[i] - df$f_a_vinfL_s[i] -
               df$f_a_vinfI_s[i] - df$f_a_vinfL_r[i] - df$f_a_vinfI_r[i] - df$f_a_nat_V[i]),
    res_N_A_closure = (df$N_A[i] - df$N_A[p]) -
      (df$f_a_birth[i] - (df$f_a_nat_S[i] + df$f_a_nat_LA[i] + df$f_a_nat_Is[i] +
                          df$f_a_nat_Ir[i] + df$f_a_nat_V[i])),

    # Environmental / dairy matrix
    res_W_s = (df$W_s[i] - df$W_s[p]) - (df$f_w_shed_s[i] - df$f_w_dec_s[i]),
    res_W_r = (df$W_r[i] - df$W_r[p]) - (df$f_w_shed_r[i] - df$f_w_dec_r[i])
  )
}

audit_tb_trajectory <- function(df, label = "run", tol = 1e-8, check_integers = FALSE) {
  res <- compute_tb_residuals(df)
  res_cols <- setdiff(names(res), "time")
  recs <- list()
  add <- function(nm, dom, mx, wt, ok) {
    recs[[length(recs) + 1L]] <<- data.frame(
      run = label, check_name = nm, domain = dom,
      max_violation = mx, tolerance = tol, worst_time = wt,
      status = if (isTRUE(ok)) "PASS" else "FAIL",
      stringsAsFactors = FALSE
    )
  }

  for (col in res_cols) {
    av <- abs(res[[col]])
    mx <- max(av, na.rm = TRUE)
    wt <- if (any(!is.na(av))) res$time[which.max(av)] else NA_integer_
    dom <- if (grepl("_G", col)) "General_Human"
           else if (grepl("_C", col)) "Cancer_IS_Human"
           else if (grepl("_A", col)) "Livestock"
           else "Environment_Dairy"
    add(col, dom, mx, wt, is.finite(mx) && mx <= tol)
  }

  comps <- c("S_G","L_G_s","L_G_r","I_G_s","I_G_r","R_G","D_G",
             "S_C","L_C_s","L_C_r","I_C_s","I_C_r","R_C","D_C",
             "S_A","L_A","I_A_s","I_A_r","V_A","W_s","W_r")
  m <- as.matrix(df[, comps])
  min_v <- min(m, na.rm = TRUE)
  add("non_negative_and_finite", "All", max(0, -min_v), NA_integer_, all(is.finite(m)) && min_v >= -tol)

  for (mc in c("D_G", "D_C", "cum_inc_total", "cum_inc_MDR", "cum_spillover", "cum_excess_lc_risk")) {
    d <- diff(df[[mc]])
    neg_mx <- max(0, -min(d))
    add(paste0("monotone_", mc), "Epidemiology", neg_mx, NA_integer_, neg_mx <= tol)
  }

  for (pc in c("mdr_share_human", "mdr_share_animal", "mdr_share_env")) {
    v <- df[[pc]]
    viol <- max(c(0, -min(v, na.rm = TRUE), max(v, na.rm = TRUE) - 1))
    add(paste0("bounds_01_", pc), "AMR_MDR", viol, NA_integer_, all(is.finite(v)) && viol <= tol)
  }

  if (check_integers) {
    hosts <- setdiff(comps, c("W_s", "W_r"))
    mh <- as.matrix(df[, hosts])
    ie <- max(abs(mh - round(mh)))
    add("integer_host_counts", "Stochastic", ie, NA_integer_, ie == 0)
  }
  do.call(rbind, recs)
}

audit_tb_simulation <- function(sim_obj, tol = NULL) {
  if (inherits(sim_obj, "tb_oh_sim")) {
    tu <- if (is.null(tol)) 1e-8 else tol
    tbl <- audit_tb_trajectory(sim_obj$data, "ODE", tol = tu, check_integers = FALSE)
    rdf <- compute_tb_residuals(sim_obj$data)
  } else if (inherits(sim_obj, "tb_oh_stoch")) {
    tu <- if (is.null(tol)) 1e-9 else tol
    tbl <- do.call(rbind, lapply(seq_along(sim_obj$replicates), function(i) {
      audit_tb_trajectory(sim_obj$replicates[[i]], sprintf("Stoch_%02d", i), tol = tu, check_integers = TRUE)
    }))
    rdf <- compute_tb_residuals(sim_obj$replicates[[1L]])
  } else {
    stop("Unsupported object class.")
  }
  list(passed = all(tbl$status == "PASS"), n_checks = nrow(tbl),
       n_failed = sum(tbl$status != "PASS"), max_residual = max(tbl$max_violation, na.rm = TRUE),
       audit_table = tbl, residuals_sample = rdf)
}

check_tb_agreement <- function(ode_sim, stoch_summary) {
  metrics <- c("I_H_tot", "I_C_tot", "I_A_tot", "L_A", "cum_inc_total")
  do.call(rbind, lapply(metrics, function(m) {
    yo <- ode_sim$data[[m]]
    ys <- stoch_summary[[paste0(m, "_mean")]]
    rmse <- sqrt(mean((yo - ys)^2))
    nrmse <- rmse / max(1e-9, max(yo) - min(yo))
    r <- if (stats::sd(yo) > 0 && stats::sd(ys) > 0) stats::cor(yo, ys) else NA_real_
    data.frame(metric = m, rmse = rmse, nrmse = nrmse, pearson_r = r,
               ode_final = yo[length(yo)], stoch_mean_final = ys[length(ys)],
               stringsAsFactors = FALSE)
  }))
}
