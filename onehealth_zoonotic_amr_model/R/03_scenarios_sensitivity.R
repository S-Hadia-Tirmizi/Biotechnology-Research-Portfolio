# ==============================================================================
# 03_scenarios_sensitivity.R
# Climate Warming Scenarios, One Health Policy Evaluation & Global Sensitivity
#
# Directly aligns with IDOH NEXT (2027-2029) strategic themes:
#   - Climate change & environmental persistence (Baseline, +1.5C, +3.0C)
#   - Integrated One Health crisis management (livestock vaccination, AMR
#     stewardship, environmental decontamination, rapid human diagnostics/isolation)
#   - One Health economic proxy (DALY-like burden averted & cost per case averted)
#   - Global parameter uncertainty via Latin Hypercube Sampling (LHS) and
#     Partial Rank Correlation Coefficients (PRCC) in base R.
# ==============================================================================

#' Run climate warming scenarios across baseline, +1.5C, and +3.0C pathways
#'
#' @param base_params Base parameter list.
#' @return List with scenario trajectories dataframe and summary KPI table.
run_climate_scenarios <- function(base_params = default_oh_params()) {
  scenarios <- list(
    "Baseline (+0.0 C)" = 0.0,
    "Moderate (+1.5 C)" = 1.5,
    "Severe (+3.0 C)"   = 3.0
  )

  trajs <- list()
  kpis <- list()
  for (sc_name in names(scenarios)) {
    p <- base_params
    p$delta_temp_c <- scenarios[[sc_name]]
    sim <- simulate_onehealth_ode(p)
    df <- sim$data
    df$scenario <- sc_name
    df$delta_temp_c <- scenarios[[sc_name]]
    trajs[[sc_name]] <- df

    k <- extract_endpoint_kpis(df)
    k$scenario <- sc_name
    k$delta_temp_c <- scenarios[[sc_name]]
    k$R0_total <- sim$ngm$R0_total
    k$R0_sensitive <- sim$ngm$R0_sensitive
    k$R0_resistant <- sim$ngm$R0_resistant
    kpis[[sc_name]] <- k
  }

  list(
    trajectories = do.call(rbind, trajs),
    summary = do.call(rbind, kpis)
  )
}

#' Compare 6 One Health policy packages under deterministic & stochastic uncertainty
#'
#' Interventions activate at day `base_params$intervention_start` (default day 90).
#' Economic figures are illustrative relative program-cost units (EUR thousands
#' over a 2-year horizon for a 100k human / 40k livestock catchment) to demonstrate
#' cost-effectiveness reasoning rather than empirical budgeting.
#'
#' @param base_params Base parameter list.
#' @param n_reps Stochastic replicates per policy for uncertainty intervals.
#' @param seed Random seed.
#' @return Data frame comparing epidemiology, AMR share, and cost-effectiveness.
run_policy_comparison <- function(base_params = default_oh_params(), n_reps = 20L, seed = 2027L) {
  policies <- list(
    "Status Quo" = list(
      overrides = list(),
      annual_cost_k_eur = 0
    ),
    "Livestock Vaccination" = list(
      overrides = list(nu_A = 0.012),
      annual_cost_k_eur = 140
    ),
    "AMR Stewardship" = list(
      overrides = list(abx_stewardship = 0.70),
      annual_cost_k_eur = 75
    ),
    "Water Decontamination" = list(
      overrides = list(eta_W = 0.14),
      annual_cost_k_eur = 110
    ),
    "Rapid Dx + Isolation" = list(
      overrides = list(iso_H = 0.45),
      annual_cost_k_eur = 160
    ),
    "Integrated One Health" = list(
      overrides = list(nu_A = 0.010, abx_stewardship = 0.65, eta_W = 0.12, iso_H = 0.35),
      annual_cost_k_eur = 295
    )
  )

  # Reference status quo ODE for averted calculations
  sq_sim <- simulate_onehealth_ode(base_params)
  sq_kpi <- extract_endpoint_kpis(sq_sim$data)

  rows <- list()
  for (i in seq_along(policies)) {
    pname <- names(policies)[i]
    spec <- policies[[pname]]
    p <- default_oh_params(utils::modifyList(base_params, spec$overrides))

    ode_sim <- simulate_onehealth_ode(p)
    k_ode <- extract_endpoint_kpis(ode_sim$data)
    ngm_iv <- compute_ngm_r0(p, t_ref = NULL, use_interventions = TRUE)

    sto_sim <- simulate_onehealth_stochastic(p, n_reps = n_reps, seed = seed + i * 101L)
    sto_tot <- vapply(sto_sim$replicates, function(d) d$cum_inc_total[nrow(d)], numeric(1))
    sto_res <- vapply(sto_sim$replicates, function(d) d$cum_inc_r[nrow(d)], numeric(1))
    sto_dth <- vapply(sto_sim$replicates, function(d) d$D_H[nrow(d)], numeric(1))

    cases_averted <- sq_kpi$total_human_cases - k_ode$total_human_cases
    res_averted <- sq_kpi$resistant_human_cases - k_ode$resistant_human_cases
    deaths_averted <- sq_kpi$human_deaths - k_ode$human_deaths

    # Illustrative DALY proxy: 25 YLL per death + 0.02 YLD per non-fatal case + 0.03 extra per resistant case
    daly_sq <- sq_kpi$human_deaths * 25 + sq_kpi$total_human_cases * 0.02 + sq_kpi$resistant_human_cases * 0.03
    daly_iv <- k_ode$human_deaths * 25 + k_ode$total_human_cases * 0.02 + k_ode$resistant_human_cases * 0.03
    dalys_averted <- daly_sq - daly_iv

    horizon_cost_k_eur <- spec$annual_cost_k_eur * (p$t_max / 365)
    eur_per_case_averted <- if (cases_averted > 1) (horizon_cost_k_eur * 1000) / cases_averted else NA_real_
    eur_per_daly_averted <- if (dalys_averted > 0.1) (horizon_cost_k_eur * 1000) / dalys_averted else NA_real_

    rows[[i]] <- data.frame(
      policy = pname,
      R0_post_iv = ngm_iv$R0_total,
      ode_total_cases = k_ode$total_human_cases,
      ode_resistant_cases = k_ode$resistant_human_cases,
      ode_amr_case_share = k_ode$resistant_case_share,
      ode_deaths = k_ode$human_deaths,
      ode_spillover_events = k_ode$total_spillover_events,
      stoch_cases_q025 = stats::quantile(sto_tot, 0.025, names = FALSE),
      stoch_cases_med  = stats::quantile(sto_tot, 0.50,  names = FALSE),
      stoch_cases_q975 = stats::quantile(sto_tot, 0.975, names = FALSE),
      stoch_res_q025   = stats::quantile(sto_res, 0.025, names = FALSE),
      stoch_res_med    = stats::quantile(sto_res, 0.50,  names = FALSE),
      stoch_res_q975   = stats::quantile(sto_res, 0.975, names = FALSE),
      stoch_dth_med    = stats::quantile(sto_dth, 0.50,  names = FALSE),
      cases_averted = cases_averted,
      pct_cases_averted = 100 * cases_averted / max(1e-9, sq_kpi$total_human_cases),
      resistant_cases_averted = res_averted,
      pct_resistant_averted = 100 * res_averted / max(1e-9, sq_kpi$resistant_human_cases),
      deaths_averted = deaths_averted,
      dalys_averted_proxy = dalys_averted,
      program_cost_k_eur = horizon_cost_k_eur,
      eur_per_case_averted = eur_per_case_averted,
      eur_per_daly_averted = eur_per_daly_averted,
      stringsAsFactors = FALSE
    )
  }

  do.call(rbind, rows)
}

#' Generate a Latin Hypercube Sample matrix over named parameter ranges
#'
#' @param bounds Named list of numeric length-2 vectors c(min, max).
#' @param n_samples Number of LHS design points.
#' @param seed Random seed.
#' @return Data frame with n_samples rows and length(bounds) columns.
generate_lhs_design <- function(bounds, n_samples = 160L, seed = 2027L) {
  set.seed(seed)
  k <- length(bounds)
  mat <- matrix(0, nrow = n_samples, ncol = k)
  colnames(mat) <- names(bounds)
  for (j in seq_len(k)) {
    lo <- bounds[[j]][1L]
    hi <- bounds[[j]][2L]
    strata <- (seq_len(n_samples) - stats::runif(n_samples)) / n_samples
    mat[, j] <- lo + sample(strata) * (hi - lo)
  }
  as.data.frame(mat)
}

#' Compute Partial Rank Correlation Coefficients (PRCC) for one response vector
#'
#' @param X Data frame or matrix of sampled parameters.
#' @param y Numeric response vector aligned with rows of X.
#' @return Named data frame of PRCC estimates and two-sided t-test p-values.
compute_prcc <- function(X, y) {
  n <- nrow(X)
  p <- ncol(X)
  Xr <- apply(as.matrix(X), 2L, rank)
  yr <- rank(y)

  res <- lapply(seq_len(p), function(j) {
    others <- setdiff(seq_len(p), j)
    df_tmp <- as.data.frame(Xr[, others, drop = FALSE])
    rx <- stats::residuals(stats::lm(Xr[, j] ~ ., data = df_tmp))
    ry <- stats::residuals(stats::lm(yr ~ ., data = df_tmp))
    r_val <- stats::cor(rx, ry)
    df_deg <- max(1L, n - 2L - (p - 1L))
    t_stat <- r_val * sqrt(df_deg / max(1e-12, 1 - r_val^2))
    p_val <- 2 * stats::pt(-abs(t_stat), df = df_deg)
    data.frame(
      parameter = colnames(X)[j],
      prcc = r_val,
      p_value = p_val,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, res)
}

#' Global LHS-PRCC sensitivity analysis for One Health spillover & AMR burden
#'
#' @param base_params Base parameter list.
#' @param n_samples Number of LHS draws (default 140; fast and stable).
#' @param seed Random seed.
#' @return List with PRCC table and raw sample table.
run_lhs_prcc_sensitivity <- function(base_params = default_oh_params(), n_samples = 140L, seed = 2027L) {
  bounds <- list(
    beta_HH_s = c(0.025, 0.110),
    beta_AH_s = c(0.0010, 0.0055),
    beta_WH_s = c(0.0005, 0.0045),
    beta_AA_s = c(0.040, 0.105),
    abx_use_animal = c(0.10, 0.95),
    fitness_cost_r = c(0.02, 0.30),
    theta_A_base = c(0.002, 0.013),
    delta_W_r = c(0.03, 0.12),
    delta_temp_c = c(0.0, 3.0)
  )

  design <- generate_lhs_design(bounds, n_samples = n_samples, seed = seed)
  total_cases <- numeric(n_samples)
  resistant_cases <- numeric(n_samples)
  amr_share <- numeric(n_samples)
  r0_vals <- numeric(n_samples)

  for (i in seq_len(n_samples)) {
    ov <- as.list(design[i, ])
    p <- default_oh_params(utils::modifyList(base_params, ov))
    # Use coarser substeps = 2 during bulk LHS for speed while staying accurate
    p$substeps_ode <- 2L
    sim <- simulate_onehealth_ode(p)
    k <- extract_endpoint_kpis(sim$data)
    total_cases[i] <- k$total_human_cases
    resistant_cases[i] <- k$resistant_human_cases
    amr_share[i] <- k$resistant_case_share
    r0_vals[i] <- sim$ngm$R0_total
  }

  prcc_tot <- compute_prcc(design, total_cases)
  prcc_tot$outcome <- "Total Human Cases"
  prcc_amr <- compute_prcc(design, amr_share)
  prcc_amr$outcome <- "AMR Case Share"
  prcc_res <- compute_prcc(design, resistant_cases)
  prcc_res$outcome <- "Resistant Human Cases"

  prcc_all <- rbind(prcc_tot, prcc_res, prcc_amr)
  prcc_all$abs_prcc <- abs(prcc_all$prcc)

  list(
    prcc = prcc_all,
    samples = cbind(design,
                    total_cases = total_cases,
                    resistant_cases = resistant_cases,
                    amr_share = amr_share,
                    R0_total = r0_vals)
  )
}
