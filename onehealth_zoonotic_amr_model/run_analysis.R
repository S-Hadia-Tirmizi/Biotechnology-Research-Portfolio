# ==============================================================================
# run_analysis.R
# End-to-End Reproducible Pipeline for the One Health SEIR-AMR-Environment Study
#
# Run from the project directory:
#   Rscript run_analysis.R
#
# Produces all tabular outputs (CSV), verification audit logs, executive summary,
# and 5 publication-quality 300-DPI figures inside outputs/.
# ==============================================================================

args_all <- commandArgs(trailingOnly = FALSE)
script_flag <- grep("^--file=", args_all, value = TRUE)
if (length(script_flag) > 0L) {
  project_root <- dirname(normalizePath(sub("^--file=", "", script_flag[1L])))
} else {
  project_root <- normalizePath(".")
}

source(file.path(project_root, "R", "01_onehealth_model.R"))
source(file.path(project_root, "R", "02_conservation_audit.R"))
source(file.path(project_root, "R", "03_scenarios_sensitivity.R"))
source(file.path(project_root, "R", "04_visualizations.R"))

out_dir <- file.path(project_root, "outputs")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("==============================================================================\n")
cat("One Health Zoonotic Spillover & Climate-Driven AMR Modeling Pipeline\n")
cat("==============================================================================\n\n")

# 1. Baseline deterministic ODE + stochastic multinomial ensemble
params <- default_oh_params()
cat("[1/6] Running baseline deterministic RK4 ODE (730 days)...\n")
ode_base <- simulate_onehealth_ode(params)

cat("[2/6] Running stochastic multinomial ensemble (30 replicates, seed=2027)...\n")
sto_base <- simulate_onehealth_stochastic(params, n_reps = 30L, seed = 2027L)
sto_sum  <- summarize_stochastic_ensemble(sto_base)

# 2. Conservation & invariant audits
cat("[3/6] Executing mass-balance conservation & invariant audits...\n")
audit_ode <- audit_simulation(ode_base, tol = 1e-8)
audit_sto <- audit_simulation(sto_base, tol = 1e-9)
agreement <- check_stochastic_ode_agreement(ode_base, sto_sum)

if (!audit_ode$passed || !audit_sto$passed) {
  stop("Conservation audit FAILED! Inspect outputs for residual diagnostics.")
}

# 3. Climate warming scenarios
cat("[4/6] Running climate warming scenarios (+0.0C, +1.5C, +3.0C)...\n")
clim_res <- run_climate_scenarios(params)

# 4. One Health intervention & cost-effectiveness comparison
cat("[5/6] Evaluating 6 One Health policy strategies (ODE + 20 stochastic reps)...\n")
policy_df <- run_policy_comparison(params, n_reps = 20L, seed = 2027L)

# 5. Global sensitivity analysis (LHS + PRCC)
cat("[6/6] Running LHS-PRCC global sensitivity analysis (140 samples)...\n")
sens_res <- run_lhs_prcc_sensitivity(params, n_samples = 140L, seed = 2027L)

# Save structured tabular outputs
utils::write.csv(ode_base$data,           file.path(out_dir, "ode_trajectory.csv"),              row.names = FALSE)
utils::write.csv(sto_sum,                 file.path(out_dir, "stochastic_summary.csv"),          row.names = FALSE)
utils::write.csv(clim_res$summary,        file.path(out_dir, "climate_scenarios.csv"),           row.names = FALSE)
utils::write.csv(policy_df,               file.path(out_dir, "policy_comparison.csv"),           row.names = FALSE)
utils::write.csv(sens_res$prcc,           file.path(out_dir, "prcc_sensitivity.csv"),            row.names = FALSE)
utils::write.csv(audit_ode$audit_table,   file.path(out_dir, "conservation_audit_ode.csv"),      row.names = FALSE)
utils::write.csv(audit_sto$audit_table,   file.path(out_dir, "conservation_audit_stochastic.csv"), row.names = FALSE)
utils::write.csv(agreement,               file.path(out_dir, "ode_stochastic_agreement.csv"),    row.names = FALSE)

# Generate publication-grade figures
plot_fig1_dynamics(ode_base, sto_sum, file.path(out_dir, "fig1_onehealth_dynamics.png"))
plot_fig2_climate(clim_res, file.path(out_dir, "fig2_climate_spillover.png"))
plot_fig3_policies(policy_df, file.path(out_dir, "fig3_interventions_comparison.png"))
plot_fig4_prcc(sens_res$prcc, file.path(out_dir, "fig4_sensitivity_prcc.png"))
plot_fig5_diagnostics(ode_base, audit_ode, sto_sum, file.path(out_dir, "fig5_verification_diagnostics.png"))

# Write human-readable executive summary
kpi_base <- extract_endpoint_kpis(ode_base$data)
best_pol <- policy_df[which.min(policy_df$ode_total_cases), ]
ce_df <- policy_df[!is.na(policy_df$eur_per_daly_averted), ]
best_ce <- ce_df[which.min(ce_df$eur_per_daly_averted), ]

summary_lines <- c(
  "==============================================================================",
  "ONE HEALTH ZOONOTIC SPILLOVER & CLIMATE-DRIVEN AMR — ANALYSIS SUMMARY",
  "==============================================================================",
  "NOTE: All findings below derive from synthetic, illustrative parameters.",
  "      This project demonstrates reproducible modeling methodology and policy",
  "      evaluation concepts; it does not report real surveillance statistics.",
  "",
  "1. BASELINE EPIDEMIOLOGICAL METRICS (2-Year Horizon, 100k Humans / 40k Livestock)",
  sprintf("   Next-Generation Matrix R0 (total)     : %.3f", ode_base$ngm$R0_total),
  sprintf("   Sub-reproduction R0,sensitive         : %.3f", ode_base$ngm$R0_sensitive),
  sprintf("   Sub-reproduction R0,resistant         : %.3f (dominant: %s)",
          ode_base$ngm$R0_resistant, ode_base$ngm$dominant_strain),
  sprintf("   Total human cases (ODE)               : %.1f", kpi_base$total_human_cases),
  sprintf("   Resistant human cases (ODE)           : %.1f (%.1f%% AMR share)",
          kpi_base$resistant_human_cases, 100 * kpi_base$resistant_case_share),
  sprintf("   Estimated zoonotic spillover events   : %.1f", kpi_base$total_spillover_events),
  sprintf("   Disease-induced human deaths (ODE)    : %.1f", kpi_base$human_deaths),
  sprintf("   Final livestock AMR carriage share    : %.1f%%", 100 * kpi_base$final_animal_amr_share),
  sprintf("   Final environmental AMR burden share  : %.1f%%", 100 * kpi_base$final_env_amr_share),
  "",
  "2. VERIFICATION & CONSERVATION AUDIT STATUS",
  sprintf("   ODE audit                             : %s (%d/%d checks, max residual = %.2e)",
          if (audit_ode$passed) "PASS" else "FAIL",
          audit_ode$n_checks - audit_ode$n_failed, audit_ode$n_checks, audit_ode$max_residual),
  sprintf("   Stochastic audit (30 replicates)      : %s (%d/%d checks, max residual = %.2e)",
          if (audit_sto$passed) "PASS" else "FAIL",
          audit_sto$n_checks - audit_sto$n_failed, audit_sto$n_checks, audit_sto$max_residual),
  sprintf("   ODE vs. Stoch cumulative cases NRMSE  : %.4f (Pearson r = %.4f)",
          agreement$nrmse[agreement$metric == "cum_inc_total"],
          agreement$pearson_r[agreement$metric == "cum_inc_total"]),
  "",
  "3. CLIMATE WARMING SCENARIOS",
  apply(clim_res$summary, 1L, function(row) {
    sprintf("   %-20s | R0 = %.3f | Cases = %8.1f | AMR = %5.1f%% | Deaths = %6.1f",
            row[["scenario"]], as.numeric(row[["R0_total"]]),
            as.numeric(row[["total_human_cases"]]),
            100 * as.numeric(row[["resistant_case_share"]]),
            as.numeric(row[["human_deaths"]]))
  }),
  "",
  "4. ONE HEALTH POLICY COMPARISON (Activated Day 90)",
  apply(policy_df, 1L, function(row) {
    pct_c <- as.numeric(row[["pct_cases_averted"]])
    pct_r <- as.numeric(row[["pct_resistant_averted"]])
    fmt_pct <- function(x) if (x >= 0) sprintf("-%4.1f%%", x) else sprintf("+%4.1f%%", abs(x))
    sprintf("   %-22s | R0=%.2f | Cases=%7.1f (%s) | AMR=%6.1f (%s) | Deaths=%5.1f",
            row[["policy"]], as.numeric(row[["R0_post_iv"]]),
            as.numeric(row[["ode_total_cases"]]), fmt_pct(pct_c),
            as.numeric(row[["ode_resistant_cases"]]), fmt_pct(pct_r),
            as.numeric(row[["ode_deaths"]]))
  }),
  "",
  sprintf("   Lowest total burden strategy          : %s (%.1f%% cases averted, %.1f%% AMR averted)",
          best_pol$policy, best_pol$pct_cases_averted, best_pol$pct_resistant_averted),
  sprintf("   Lowest illustrative EUR/DALY strategy : %s (EUR %.0f / DALY proxy averted)",
          best_ce$policy, best_ce$eur_per_daly_averted),
  "",
  "5. TOP LHS-PRCC SENSITIVITY DRIVERS",
  {
    top_tot <- sens_res$prcc[sens_res$prcc$outcome == "Total Human Cases", ]
    top_tot <- top_tot[order(-abs(top_tot$prcc)), ][1:3, ]
    top_amr <- sens_res$prcc[sens_res$prcc$outcome == "AMR Case Share", ]
    top_amr <- top_amr[order(-abs(top_amr$prcc)), ][1:3, ]
    c(
      paste0("   Total Human Cases : ",
             paste(sprintf("%s (%.2f)", top_tot$parameter, top_tot$prcc), collapse = ", ")),
      paste0("   AMR Case Share    : ",
             paste(sprintf("%s (%.2f)", top_amr$parameter, top_amr$prcc), collapse = ", "))
    )
  },
  "=============================================================================="
)

writeLines(summary_lines, file.path(out_dir, "analysis_summary.txt"))
cat("\n", paste(summary_lines, collapse = "\n"), "\n", sep = "")
cat("\nAll outputs written to:", out_dir, "\n")
