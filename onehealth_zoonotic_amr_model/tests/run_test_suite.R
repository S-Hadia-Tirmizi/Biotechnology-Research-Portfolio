# ==============================================================================
# tests/run_test_suite.R
# Automated Verification & Unit Test Suite for the One Health SEIR-AMR Model
#
# Run from the project root:
#   Rscript tests/run_test_suite.R
# ==============================================================================

args_all <- commandArgs(trailingOnly = FALSE)
script_flag <- grep("^--file=", args_all, value = TRUE)
if (length(script_flag) > 0L) {
  script_dir <- dirname(normalizePath(sub("^--file=", "", script_flag[1L])))
  project_root <- normalizePath(file.path(script_dir, ".."))
} else {
  project_root <- normalizePath(".")
}

source(file.path(project_root, "R", "01_onehealth_model.R"))
source(file.path(project_root, "R", "02_conservation_audit.R"))
source(file.path(project_root, "R", "03_scenarios_sensitivity.R"))

out_dir <- file.path(project_root, "outputs")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

log_lines <- character(0)
emit <- function(...) {
  msg <- paste0(...)
  cat(msg, "\n", sep = "")
  log_lines <<- c(log_lines, msg)
}

test_results <- list()
run_test <- function(name, expr) {
  t0 <- proc.time()[["elapsed"]]
  ok <- TRUE
  detail <- ""
  err_msg <- NULL
  tryCatch({
    res <- force(expr)
    if (is.list(res) && !is.null(res$ok)) {
      ok <- isTRUE(res$ok)
      detail <- if (!is.null(res$detail)) res$detail else ""
    } else if (is.logical(res) && length(res) == 1L) {
      ok <- isTRUE(res)
    }
  }, error = function(e) {
    ok <<- FALSE
    err_msg <<- conditionMessage(e)
  })
  dt <- proc.time()[["elapsed"]] - t0
  status <- if (ok) "PASS" else "FAIL"
  line <- sprintf("[%s] %-52s (%.2fs)%s", status, name, dt,
                  if (nzchar(detail)) paste0(" | ", detail) else "")
  if (!is.null(err_msg)) line <- paste0(line, " | ERROR: ", err_msg)
  emit(line)
  test_results[[length(test_results) + 1L]] <<- data.frame(
    test = name, status = status, elapsed_s = dt,
    detail = if (!is.null(err_msg)) err_msg else detail,
    stringsAsFactors = FALSE
  )
}

emit("==============================================================================")
emit("ONE HEALTH SEIR-AMR-ENVIRONMENT MODEL — AUTOMATED TEST SUITE")
emit(sprintf("Timestamp : %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")))
emit(sprintf("R Version : %s", R.version.string))
emit("==============================================================================\n")

# 1. Parameter validation catches illegal inputs
run_test("Parameter validation rejects invalid bounds", {
  caught_1 <- tryCatch({ default_oh_params(list(fitness_cost_r = 1.5)); FALSE }, error = function(e) TRUE)
  caught_2 <- tryCatch({ default_oh_params(list(beta_HH_s = -0.1)); FALSE }, error = function(e) TRUE)
  caught_3 <- tryCatch({ default_oh_params(list(unknown_param = 1)); FALSE }, error = function(e) TRUE)
  caught_4 <- tryCatch({ default_oh_params(list(K_W = 0)); FALSE }, error = function(e) TRUE)
  list(ok = caught_1 && caught_2 && caught_3 && caught_4,
       detail = "4/4 invalid inputs rejected")
})

# 2. Next-Generation Matrix R0 mathematical checks
run_test("NGM R0 responds monotonically to climate & vaccines", {
  p0 <- default_oh_params()
  p_warm <- default_oh_params(list(delta_temp_c = 3.0))
  p_vac <- default_oh_params(list(nu_A = 0.02))
  p_zero <- default_oh_params(list(beta_HH_s = 0, beta_AH_s = 0, beta_WH_s = 0,
                                   beta_AA_s = 0, beta_WA_s = 0))

  r0_base <- compute_ngm_r0(p0)$R0_total
  r0_warm <- compute_ngm_r0(p_warm)$R0_total
  r0_vac  <- compute_ngm_r0(p_vac, use_interventions = TRUE)$R0_total
  r0_zero <- compute_ngm_r0(p_zero)$R0_total

  ok <- (r0_zero == 0) && (r0_warm > r0_base) && (r0_vac < r0_base)
  list(ok = ok,
       detail = sprintf("zero=%.2f, base=%.3f, +3C=%.3f, vacc=%.3f",
                        r0_zero, r0_base, r0_warm, r0_vac))
})

# 3. Disease-free equilibrium (DFE) remains identically zero
run_test("Disease-free equilibrium invariance (ODE & Stoch)", {
  p_dfe <- default_oh_params(list(
    t_max = 180L, I_H_s0 = 0, I_H_r0 = 0, E_H_s0 = 0, E_H_r0 = 0,
    I_A_s0 = 0, I_A_r0 = 0, W_s0 = 0, W_r0 = 0
  ))
  ode_dfe <- simulate_onehealth_ode(p_dfe)
  sto_dfe <- simulate_onehealth_stochastic(p_dfe, n_reps = 3L, seed = 99L)
  inf_cols <- c("E_H_s", "E_H_r", "I_H_s", "I_H_r", "I_A_s", "I_A_r", "W_s", "W_r", "D_H")
  mx_ode <- max(abs(as.matrix(ode_dfe$data[, inf_cols])))
  mx_sto <- max(vapply(sto_dfe$replicates, function(d) max(abs(as.matrix(d[, inf_cols]))), numeric(1)))
  list(ok = (mx_ode == 0) && (mx_sto == 0),
       detail = sprintf("max ODE=%.1e, max Stoch=%.1e", mx_ode, mx_sto))
})

# 4. Deterministic ODE exact mass-balance conservation audit
run_test("ODE mass-balance & invariant audit (730 days)", {
  p <- default_oh_params(list(t_max = 730L))
  ode_sim <- simulate_onehealth_ode(p)
  aud <- audit_simulation(ode_sim, tol = 1e-8)
  list(ok = aud$passed,
       detail = sprintf("%d/%d checks passed, max_residual=%.2e",
                        aud$n_checks - aud$n_failed, aud$n_checks, aud$max_residual))
})

# 5. Deterministic ODE audit under active interventions & +3C warming
run_test("ODE audit under +3C warming & One Health package", {
  p <- default_oh_params(list(
    t_max = 730L, delta_temp_c = 3.0,
    nu_A = 0.015, abx_stewardship = 0.80, eta_W = 0.15, iso_H = 0.45
  ))
  ode_sim <- simulate_onehealth_ode(p)
  aud <- audit_simulation(ode_sim, tol = 1e-8)
  list(ok = aud$passed,
       detail = sprintf("%d/%d checks passed, max_residual=%.2e",
                        aud$n_checks - aud$n_failed, aud$n_checks, aud$max_residual))
})

# 6. Stochastic multinomial exact conservation & integer audit (10 replicates)
run_test("Stochastic exact integer conservation (10 reps)", {
  p <- default_oh_params(list(
    t_max = 365L, nu_A = 0.008, abx_stewardship = 0.40, eta_W = 0.08, iso_H = 0.20
  ))
  sto_sim <- simulate_onehealth_stochastic(p, n_reps = 10L, seed = 1234L)
  aud <- audit_simulation(sto_sim, tol = 1e-9)
  list(ok = aud$passed,
       detail = sprintf("%d/%d checks passed, max_residual=%.2e",
                        aud$n_checks - aud$n_failed, aud$n_checks, aud$max_residual))
})

# 7. Seed reproducibility for stochastic simulator
run_test("Stochastic seed reproducibility (bitwise exact)", {
  p <- default_oh_params(list(t_max = 180L))
  s1 <- simulate_onehealth_stochastic(p, n_reps = 2L, seed = 4242L)$replicates[[1L]]
  s2 <- simulate_onehealth_stochastic(p, n_reps = 2L, seed = 4242L)$replicates[[1L]]
  same <- identical(s1, s2)
  list(ok = same, detail = if (same) "identical trajectories" else "mismatch detected")
})

# 8. De novo AMR emergence switches off when selection = 0 and initial r = 0
run_test("Zero AMR selection & seed produces zero AMR cases", {
  p <- default_oh_params(list(
    t_max = 200L, I_H_r0 = 0, E_H_r0 = 0, I_A_r0 = 0, W_r0 = 0,
    theta_A_base = 0, theta_H = 0
  ))
  sim <- simulate_onehealth_ode(p)
  mx_r <- max(sim$data$I_H_r, sim$data$I_A_r, sim$data$W_r, sim$data$cum_inc_r)
  list(ok = mx_r == 0, detail = sprintf("max resistant state=%.2e", mx_r))
})

# 9. Integrated One Health package beats Status Quo on all key endpoints
run_test("Integrated One Health dominates Status Quo", {
  p_sq <- default_oh_params(list(t_max = 500L))
  p_oh <- default_oh_params(list(
    t_max = 500L, nu_A = 0.010, abx_stewardship = 0.65, eta_W = 0.12, iso_H = 0.35
  ))
  k_sq <- extract_endpoint_kpis(simulate_onehealth_ode(p_sq)$data)
  k_oh <- extract_endpoint_kpis(simulate_onehealth_ode(p_oh)$data)
  ok <- (k_oh$total_human_cases < k_sq$total_human_cases) &&
    (k_oh$resistant_human_cases < k_sq$resistant_human_cases) &&
    (k_oh$human_deaths < k_sq$human_deaths)
  pct <- 100 * (k_sq$total_human_cases - k_oh$total_human_cases) / k_sq$total_human_cases
  list(ok = ok, detail = sprintf("cases reduced %.1f%%, deaths %.1f vs %.1f",
                                 pct, k_oh$human_deaths, k_sq$human_deaths))
})

# 10. Stochastic ensemble mean converges to deterministic ODE
run_test("Stochastic mean agrees with deterministic ODE", {
  p <- default_oh_params(list(t_max = 365L))
  ode_sim <- simulate_onehealth_ode(p)
  sto_sim <- simulate_onehealth_stochastic(p, n_reps = 20L, seed = 2027L)
  sto_sum <- summarize_stochastic_ensemble(sto_sim)
  agr <- check_stochastic_ode_agreement(ode_sim, sto_sum)
  cum_row <- agr[agr$metric == "cum_inc_total", ]
  ok <- (cum_row$nrmse < 0.15) && (cum_row$pearson_r > 0.98)
  list(ok = ok,
       detail = sprintf("cum_inc NRMSE=%.4f, r=%.4f", cum_row$nrmse, cum_row$pearson_r))
})

# 11. LHS-PRCC produces valid finite correlations & expected biological signs
run_test("LHS-PRCC sensitivity shape & biological signs", {
  p <- default_oh_params(list(t_max = 365L))
  sens <- run_lhs_prcc_sensitivity(p, n_samples = 50L, seed = 77L)
  prcc <- sens$prcc
  r_beta_ah <- prcc$prcc[prcc$outcome == "Total Human Cases" & prcc$parameter == "beta_AH_s"]
  r_fcost   <- prcc$prcc[prcc$outcome == "AMR Case Share" & prcc$parameter == "fitness_cost_r"]
  ok <- all(is.finite(prcc$prcc)) && (r_beta_ah > 0) && (r_fcost < 0)
  list(ok = ok,
       detail = sprintf("PRCC(beta_AH->cases)=%.2f, PRCC(fitness_cost->AMR)=%.2f",
                        r_beta_ah, r_fcost))
})

# Summary
res_df <- do.call(rbind, test_results)
n_pass <- sum(res_df$status == "PASS")
n_fail <- sum(res_df$status != "PASS")
emit("\n------------------------------------------------------------------------------")
emit(sprintf("SUMMARY: %d / %d tests PASSED | %d FAILED | Total time: %.2fs",
             n_pass, nrow(res_df), n_fail, sum(res_df$elapsed_s)))
emit("------------------------------------------------------------------------------")

report_path <- file.path(out_dir, "test_run_report.txt")
writeLines(log_lines, con = report_path)
cat("Saved test report to:", report_path, "\n")

if (n_fail > 0L) {
  quit(status = 1L)
}
