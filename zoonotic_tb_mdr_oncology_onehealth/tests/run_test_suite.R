# ==============================================================================
# tests/run_test_suite.R
# Automated Verification Suite — Zoonotic TB / MDR-TB / Oncology One Health Model
# ==============================================================================

args_all <- commandArgs(trailingOnly = FALSE)
sf <- grep("^--file=", args_all, value = TRUE)
project_root <- if (length(sf) > 0L) normalizePath(file.path(dirname(sub("^--file=", "", sf[1L])), "..")) else normalizePath(".")

source(file.path(project_root, "R", "01_tb_onehealth_model.R"))
source(file.path(project_root, "R", "02_conservation_audit.R"))
source(file.path(project_root, "R", "03_policies_sensitivity.R"))

out_dir <- file.path(project_root, "outputs")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

logs <- character(0)
emit <- function(...) { m <- paste0(...); cat(m, "\n", sep = ""); logs <<- c(logs, m) }

results <- list()
run_test <- function(name, expr) {
  t0 <- proc.time()[["elapsed"]]
  ok <- TRUE; detail <- ""; err <- NULL
  tryCatch({
    res <- force(expr)
    if (is.list(res) && !is.null(res$ok)) { ok <- isTRUE(res$ok); detail <- res$detail }
    else ok <- isTRUE(res)
  }, error = function(e) { ok <<- FALSE; err <<- conditionMessage(e) })
  dt <- proc.time()[["elapsed"]] - t0
  st <- if (ok) "PASS" else "FAIL"
  emit(sprintf("[%s] %-52s (%.2fs)%s", st, name, dt,
               if (!is.null(err)) paste0(" | ERROR: ", err) else if (nzchar(detail)) paste0(" | ", detail) else ""))
  results[[length(results) + 1L]] <<- data.frame(test = name, status = st, elapsed_s = dt, stringsAsFactors = FALSE)
}

emit("==============================================================================")
emit("ZOONOTIC TB / MDR-TB / ONCOLOGY ONE HEALTH — AUTOMATED TEST SUITE")
emit(sprintf("Timestamp : %s | R %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), getRversion()))
emit("==============================================================================\n")

run_test("Parameter validation rejects invalid inputs", {
  c1 <- tryCatch({ default_tb_params(list(p_fast_C = 1.4)); FALSE }, error = function(e) TRUE)
  c2 <- tryCatch({ default_tb_params(list(beta_AA_s = -0.01)); FALSE }, error = function(e) TRUE)
  c3 <- tryCatch({ default_tb_params(list(bad_key = 1)); FALSE }, error = function(e) TRUE)
  c4 <- tryCatch({ default_tb_params(list(K_W = 0)); FALSE }, error = function(e) TRUE)
  list(ok = c1 && c2 && c3 && c4, detail = "4/4 invalid inputs rejected")
})

run_test("13x13 NGM R0 monotonicity (zero/base/vacc/dx)", {
  p0 <- default_tb_params()
  pz <- default_tb_params(list(beta_HH_s = 0, beta_AH_s = 0, beta_WH_s = 0, beta_AA_s = 0, beta_WA_s = 0))
  pv <- default_tb_params(list(nu_A = 0.006, cull_LA = 0.002, cull_IA = 0.005))
  pd <- default_tb_params(list(dx_speedup = 1.5, eta_milk = 0.08, milk_block = 0.8))
  r0_z <- compute_tb_ngm_r0(pz)$R0_total
  r0_0 <- compute_tb_ngm_r0(p0)$R0_total
  r0_v <- compute_tb_ngm_r0(pv, use_interventions = TRUE)$R0_total
  r0_d <- compute_tb_ngm_r0(pd, use_interventions = TRUE)$R0_total
  list(ok = (r0_z == 0) && (r0_v < r0_0) && (r0_d <= r0_0),
       detail = sprintf("zero=%.2f, base=%.3f, cattle_vac=%.3f, dx+milk=%.3f", r0_z, r0_0, r0_v, r0_d))
})

run_test("Disease-free equilibrium invariance (ODE & Stoch)", {
  pd <- default_tb_params(list(t_max = 365L, L_G_s0 = 0, L_G_r0 = 0, I_G_s0 = 0, I_G_r0 = 0,
                               L_C_s0 = 0, L_C_r0 = 0, I_C_s0 = 0, I_C_r0 = 0,
                               L_A0 = 0, I_A_s0 = 0, I_A_r0 = 0, W_s0 = 0, W_r0 = 0))
  inf_c <- c("L_G_s","L_G_r","I_G_s","I_G_r","L_C_s","L_C_r","I_C_s","I_C_r",
             "L_A","I_A_s","I_A_r","W_s","W_r","D_G","D_C")
  mo <- max(abs(as.matrix(simulate_tb_ode(pd)$data[, inf_c])))
  ms <- max(vapply(simulate_tb_stochastic(pd, n_reps = 3L, seed = 11L)$replicates,
                   function(d) max(abs(as.matrix(d[, inf_c]))), numeric(1)))
  list(ok = (mo == 0) && (ms == 0), detail = sprintf("max ODE=%.1e, max Stoch=%.1e", mo, ms))
})

run_test("ODE 21-compartment conservation audit (5 years)", {
  aud <- audit_tb_simulation(simulate_tb_ode(default_tb_params()), tol = 1e-8)
  list(ok = aud$passed, detail = sprintf("%d/%d PASS, max_res=%.2e",
                                         aud$n_checks - aud$n_failed, aud$n_checks, aud$max_residual))
})

run_test("ODE audit under Integrated One Health TB package", {
  p_int <- default_tb_params(list(eta_milk = 0.08, milk_block = 0.80, nu_A = 0.004,
                                  cull_LA = 0.0015, cull_IA = 0.004, dx_speedup = 1.15,
                                  mdr_stop_frac = 0.70, tpt_C = 0.010))
  aud <- audit_tb_simulation(simulate_tb_ode(p_int), tol = 1e-8)
  list(ok = aud$passed, detail = sprintf("%d/%d PASS, max_res=%.2e",
                                         aud$n_checks - aud$n_failed, aud$n_checks, aud$max_residual))
})

run_test("Stochastic exact integer conservation (8 reps)", {
  ps <- default_tb_params(list(t_max = 730L, nu_A = 0.003, tpt_C = 0.008, dx_speedup = 0.5))
  aud <- audit_tb_simulation(simulate_tb_stochastic(ps, n_reps = 8L, seed = 555L), tol = 1e-9)
  list(ok = aud$passed, detail = sprintf("%d/%d PASS, max_res=%.2e",
                                         aud$n_checks - aud$n_failed, aud$n_checks, aud$max_residual))
})

run_test("Stochastic seed reproducibility (bitwise exact)", {
  p <- default_tb_params(list(t_max = 365L))
  a <- simulate_tb_stochastic(p, n_reps = 2L, seed = 909L)$replicates[[1L]]
  b <- simulate_tb_stochastic(p, n_reps = 2L, seed = 909L)$replicates[[1L]]
  list(ok = identical(a, b), detail = "identical trajectories")
})

run_test("Cancer/IS stratum exhibits elevated TB & mortality", {
  k <- extract_tb_kpis(simulate_tb_ode(default_tb_params())$data)
  rr_inc <- k$inc_per_100k_cancer_is / k$inc_per_100k_general
  list(ok = rr_inc > 3.0, detail = sprintf("incidence RR=%.2fx (%.0f vs %.0f per 100k)",
                                           rr_inc, k$inc_per_100k_cancer_is, k$inc_per_100k_general))
})

run_test("Oncology-targeted TPT cuts Cancer/IS TB deaths", {
  k_sq <- extract_tb_kpis(simulate_tb_ode(default_tb_params())$data)
  k_tp <- extract_tb_kpis(simulate_tb_ode(default_tb_params(list(tpt_C = 0.012)))$data)
  pct <- 100 * (k_sq$deaths_cancer_is - k_tp$deaths_cancer_is) / k_sq$deaths_cancer_is
  list(ok = k_tp$deaths_cancer_is < k_sq$deaths_cancer_is,
       detail = sprintf("Cancer/IS deaths -%.1f%% (%.1f vs %.1f)", pct, k_tp$deaths_cancer_is, k_sq$deaths_cancer_is))
})

run_test("Integrated One Health TB dominates Status Quo", {
  k_sq <- extract_tb_kpis(simulate_tb_ode(default_tb_params())$data)
  k_oh <- extract_tb_kpis(simulate_tb_ode(default_tb_params(list(
    eta_milk = 0.08, milk_block = 0.80, nu_A = 0.004, cull_LA = 0.0015, cull_IA = 0.004,
    dx_speedup = 1.15, mdr_stop_frac = 0.70, tpt_C = 0.010)))$data)
  pc <- 100 * (k_sq$total_cases - k_oh$total_cases) / k_sq$total_cases
  pm <- 100 * (k_sq$mdr_cases - k_oh$mdr_cases) / k_sq$mdr_cases
  ok <- (pc > 20) && (pm > 30) && (k_oh$deaths_total < k_sq$deaths_total)
  list(ok = ok, detail = sprintf("cases -%.1f%%, MDR -%.1f%%, deaths %.1f vs %.1f",
                                 pc, pm, k_oh$deaths_total, k_sq$deaths_total))
})

run_test("Stochastic mean converges to deterministic ODE", {
  p <- default_tb_params(list(t_max = 730L))
  os <- simulate_tb_ode(p)
  ss <- summarize_tb_ensemble(simulate_tb_stochastic(p, n_reps = 15L, seed = 2027L))
  ag <- check_tb_agreement(os, ss)
  row <- ag[ag$metric == "cum_inc_total", ]
  list(ok = (row$nrmse < 0.08) && (row$pearson_r > 0.99),
       detail = sprintf("cum_inc NRMSE=%.4f, r=%.4f", row$nrmse, row$pearson_r))
})

run_test("Zero MDR seed & selection yields zero MDR-TB", {
  p <- default_tb_params(list(t_max = 500L, L_G_r0 = 0, I_G_r0 = 0, L_C_r0 = 0, I_C_r0 = 0,
                              I_A_r0 = 0, W_r0 = 0, theta_H = 0, theta_A = 0, frac_r_LA = 0))
  d <- simulate_tb_ode(p)$data
  mx <- max(d$I_G_r, d$I_C_r, d$I_A_r, d$W_r, d$cum_inc_MDR)
  list(ok = mx == 0, detail = sprintf("max MDR state=%.1e", mx))
})

rdf <- do.call(rbind, results)
np <- sum(rdf$status == "PASS"); nf <- sum(rdf$status != "PASS")
emit("\n------------------------------------------------------------------------------")
emit(sprintf("SUMMARY: %d / %d tests PASSED | %d FAILED | Total time: %.2fs",
             np, nrow(rdf), nf, sum(rdf$elapsed_s)))
emit("------------------------------------------------------------------------------")
writeLines(logs, file.path(out_dir, "test_run_report.txt"))
if (nf > 0L) quit(status = 1L)
