# ==============================================================================
# 03_policies_sensitivity.R
# One Health TB / MDR-TB / Oncology Policy Evaluation & LHS-PRCC Sensitivity
#
# Evaluates 6 realistic cross-sectoral TB control packages over a 5-year horizon:
#   1. Status Quo
#   2. Dairy Pasteurization & Env. Biosafety
#   3. Livestock bTB Vaccination + Residual-Infection Test-and-Cull
#   4. GeneXpert Molecular Rapid Dx & MDR-TB Care
#   5. Oncology-Targeted Latent TB Screening & TPT (5% high-risk stratum ONLY)
#   6. Integrated One Health TB Elimination Package
#
# Plus LHS-PRCC global sensitivity analysis across biological, microbiological,
# antimicrobial-resistance, climate, and oncology-vulnerability parameters.
# ==============================================================================

run_tb_policy_comparison <- function(base_params = default_tb_params(), n_reps = 15L, seed = 2027L) {
  policies <- list(
    "Status Quo" = list(overrides = list(), annual_cost_k_eur = 0),
    "Dairy Pasteurization" = list(
      overrides = list(eta_milk = 0.08, milk_block = 0.80),
      annual_cost_k_eur = 85
    ),
    "Livestock Vac + Test-Cull" = list(
      overrides = list(nu_A = 0.0045, cull_LA = 0.0018, cull_IA = 0.0045),
      annual_cost_k_eur = 165
    ),
    "GeneXpert Dx + MDR Care" = list(
      overrides = list(dx_speedup = 1.25, mdr_stop_frac = 0.72),
      annual_cost_k_eur = 140
    ),
    "Oncology Latent TB TPT" = list(
      overrides = list(tpt_C = 0.012),
      annual_cost_k_eur = 45
    ),
    "Integrated One Health TB" = list(
      overrides = list(eta_milk = 0.08, milk_block = 0.80,
                       nu_A = 0.0040, cull_LA = 0.0015, cull_IA = 0.0040,
                       dx_speedup = 1.15, mdr_stop_frac = 0.70, tpt_C = 0.010),
      annual_cost_k_eur = 340
    )
  )

  sq_sim <- simulate_tb_ode(base_params)
  sq <- extract_tb_kpis(sq_sim$data)
  daly_sq <- sq$deaths_total * 24 + sq$total_cases * 0.35 + sq$mdr_cases * 0.45

  rows <- vector("list", length(policies))
  for (i in seq_along(policies)) {
    nm <- names(policies)[i]
    sp <- policies[[nm]]
    p <- default_tb_params(utils::modifyList(base_params, sp$overrides))
    ode_s <- simulate_tb_ode(p)
    k <- extract_tb_kpis(ode_s$data)
    ngm_iv <- compute_tb_ngm_r0(p, t_ref = NULL, use_interventions = TRUE)

    sto <- simulate_tb_stochastic(p, n_reps = n_reps, seed = seed + i * 73L)
    st_tot <- vapply(sto$replicates, function(d) d$cum_inc_total[nrow(d)], numeric(1))
    st_mdr <- vapply(sto$replicates, function(d) d$cum_inc_MDR[nrow(d)], numeric(1))
    st_dc  <- vapply(sto$replicates, function(d) d$D_C[nrow(d)], numeric(1))

    daly_iv <- k$deaths_total * 24 + k$total_cases * 0.35 + k$mdr_cases * 0.45
    dalys_av <- daly_sq - daly_iv
    cost_tot <- sp$annual_cost_k_eur * (p$t_max / 365)

    rows[[i]] <- data.frame(
      policy = nm,
      R0_post_iv = ngm_iv$R0_total,
      R0_MDR_post_iv = ngm_iv$R0_MDR,
      total_cases = k$total_cases,
      mdr_cases = k$mdr_cases,
      mdr_share_pct = 100 * k$mdr_share_cases,
      cases_cancer_is = k$cases_cancer_is,
      deaths_total = k$deaths_total,
      deaths_cancer_is = k$deaths_cancer_is,
      excess_lc_proxy = k$excess_lc_surveillance_proxy,
      final_LA = k$final_LA_residual,
      pct_cases_averted = 100 * (sq$total_cases - k$total_cases) / max(1e-9, sq$total_cases),
      pct_mdr_averted = 100 * (sq$mdr_cases - k$mdr_cases) / max(1e-9, sq$mdr_cases),
      pct_cancer_deaths_averted = 100 * (sq$deaths_cancer_is - k$deaths_cancer_is) / max(1e-9, sq$deaths_cancer_is),
      stoch_cases_q025 = stats::quantile(st_tot, 0.025, names = FALSE),
      stoch_cases_med  = stats::quantile(st_tot, 0.50,  names = FALSE),
      stoch_cases_q975 = stats::quantile(st_tot, 0.975, names = FALSE),
      stoch_mdr_q025   = stats::quantile(st_mdr, 0.025, names = FALSE),
      stoch_mdr_q975   = stats::quantile(st_mdr, 0.975, names = FALSE),
      stoch_dc_med     = stats::quantile(st_dc,  0.50,  names = FALSE),
      dalys_averted_proxy = dalys_av,
      program_cost_k_eur = cost_tot,
      eur_per_daly_proxy = if (dalys_av > 1) (cost_tot * 1000) / dalys_av else NA_real_,
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, rows)
}

run_tb_oncology_risk_sweep <- function(base_params = default_tb_params()) {
  mults <- c(1, 2, 4, 6.4, 10)
  do.call(rbind, lapply(mults, function(m) {
    p <- base_params
    p$nu_react_C <- base_params$nu_react_G * m
    sim <- simulate_tb_ode(p)
    k <- extract_tb_kpis(sim$data)
    data.frame(
      reactivation_rr = m,
      inc_per_100k_G = k$inc_per_100k_general,
      inc_per_100k_C = k$inc_per_100k_cancer_is,
      inc_rate_ratio = k$inc_per_100k_cancer_is / max(1e-9, k$inc_per_100k_general),
      deaths_C = k$deaths_cancer_is,
      mdr_cases_total = k$mdr_cases,
      excess_lc_proxy = k$excess_lc_surveillance_proxy,
      stringsAsFactors = FALSE
    )
  }))
}

generate_lhs <- function(bounds, n_samples = 120L, seed = 2027L) {
  set.seed(seed)
  mat <- matrix(0, n_samples, length(bounds))
  colnames(mat) <- names(bounds)
  for (j in seq_along(bounds)) {
    lo <- bounds[[j]][1L]; hi <- bounds[[j]][2L]
    strata <- (seq_len(n_samples) - stats::runif(n_samples)) / n_samples
    mat[, j] <- lo + sample(strata) * (hi - lo)
  }
  as.data.frame(mat)
}

calc_prcc <- function(X, y) {
  n <- nrow(X); p <- ncol(X)
  Xr <- apply(as.matrix(X), 2L, rank); yr <- rank(y)
  do.call(rbind, lapply(seq_len(p), function(j) {
    oth <- setdiff(seq_len(p), j)
    df_o <- as.data.frame(Xr[, oth, drop = FALSE])
    rx <- stats::residuals(stats::lm(Xr[, j] ~ ., data = df_o))
    ry <- stats::residuals(stats::lm(yr ~ ., data = df_o))
    rv <- stats::cor(rx, ry)
    dfg <- max(1L, n - 2L - (p - 1L))
    ts <- rv * sqrt(dfg / max(1e-12, 1 - rv^2))
    pv <- 2 * stats::pt(-abs(ts), df = dfg)
    data.frame(parameter = colnames(X)[j], prcc = rv, p_value = pv, stringsAsFactors = FALSE)
  }))
}

run_tb_lhs_prcc <- function(base_params = default_tb_params(), n_samples = 120L, seed = 2027L) {
  bounds <- list(
    beta_HH_s = c(0.005, 0.018),
    beta_AH_s = c(0.0002, 0.0010),
    beta_WH_s = c(0.00015, 0.0009),
    beta_AA_s = c(0.0035, 0.0120),
    nu_react_C = c(0.00015, 0.0012),
    nu_react_A = c(0.00025, 0.0012),
    theta_H = c(0.0002, 0.0016),
    fitness_cost_r = c(0.02, 0.28),
    delta_W_r = c(0.015, 0.060)
  )
  X <- generate_lhs(bounds, n_samples, seed)
  tot <- numeric(n_samples); mdr_sh <- numeric(n_samples); dth_c <- numeric(n_samples)
  for (i in seq_len(n_samples)) {
    p <- default_tb_params(utils::modifyList(base_params, as.list(X[i, ])))
    p$substeps_ode <- 1L
    k <- extract_tb_kpis(simulate_tb_ode(p)$data)
    tot[i] <- k$total_cases
    mdr_sh[i] <- k$mdr_share_cases
    dth_c[i] <- k$deaths_cancer_is
  }
  p1 <- calc_prcc(X, tot);    p1$outcome <- "Total TB Cases"
  p2 <- calc_prcc(X, mdr_sh); p2$outcome <- "MDR-TB Case Share"
  p3 <- calc_prcc(X, dth_c);  p3$outcome <- "Oncology/IS TB Deaths"
  list(prcc = rbind(p1, p2, p3), samples = cbind(X, tot = tot, mdr_sh = mdr_sh, dth_c = dth_c))
}
