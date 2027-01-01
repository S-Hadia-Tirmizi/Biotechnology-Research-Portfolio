# ==============================================================================
# run_analysis.R
# Full Reproducible Pipeline: Zoonotic TB (M. bovis / MTBC) + MDR-TB + Oncology
# ==============================================================================

args_all <- commandArgs(trailingOnly = FALSE)
sf <- grep("^--file=", args_all, value = TRUE)
project_root <- if (length(sf) > 0L) dirname(normalizePath(sub("^--file=", "", sf[1L]))) else normalizePath(".")

source(file.path(project_root, "R", "01_tb_onehealth_model.R"))
source(file.path(project_root, "R", "02_conservation_audit.R"))
source(file.path(project_root, "R", "03_policies_sensitivity.R"))
source(file.path(project_root, "R", "04_visualizations.R"))

out_dir <- file.path(project_root, "outputs")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("==============================================================================\n")
cat("Zoonotic TB (M. bovis / MTBC) + MDR-TB + Oncology One Health Pipeline\n")
cat("==============================================================================\n\n")

params <- default_tb_params()
cat("[1/6] Running baseline 5-year RK4 ODE (1,825 days)...\n")
ode_base <- simulate_tb_ode(params)

cat("[2/6] Running stochastic multinomial ensemble (20 replicates)...\n")
sto_base <- simulate_tb_stochastic(params, n_reps = 20L, seed = 2027L)
sto_sum  <- summarize_tb_ensemble(sto_base)

cat("[3/6] Executing 21-compartment conservation & invariant audits...\n")
aud_ode <- audit_tb_simulation(ode_base, tol = 1e-8)
aud_sto <- audit_tb_simulation(sto_base, tol = 1e-9)
agree   <- check_tb_agreement(ode_base, sto_sum)
if (!aud_ode$passed || !aud_sto$passed) stop("Conservation audit FAILED!")

cat("[4/6] Running oncology/immunosuppression reactivation risk sweep...\n")
onc_sweep <- run_tb_oncology_risk_sweep(params)

cat("[5/6] Comparing 6 One Health TB/MDR-TB/Oncology policy strategies...\n")
pol_df <- run_tb_policy_comparison(params, n_reps = 15L, seed = 2027L)

cat("[6/6] Running LHS-PRCC global sensitivity analysis (120 samples)...\n")
sens <- run_tb_lhs_prcc(params, n_samples = 120L, seed = 2027L)

# Export CSVs
utils::write.csv(ode_base$data,       file.path(out_dir, "ode_trajectory.csv"),              row.names = FALSE)
utils::write.csv(sto_sum,             file.path(out_dir, "stochastic_summary.csv"),          row.names = FALSE)
utils::write.csv(onc_sweep,           file.path(out_dir, "oncology_risk_sweep.csv"),         row.names = FALSE)
utils::write.csv(pol_df,              file.path(out_dir, "policy_comparison.csv"),           row.names = FALSE)
utils::write.csv(sens$prcc,           file.path(out_dir, "prcc_sensitivity.csv"),            row.names = FALSE)
utils::write.csv(aud_ode$audit_table, file.path(out_dir, "conservation_audit_ode.csv"),      row.names = FALSE)
utils::write.csv(aud_sto$audit_table, file.path(out_dir, "conservation_audit_stochastic.csv"), row.names = FALSE)
utils::write.csv(agree,               file.path(out_dir, "ode_stochastic_agreement.csv"),    row.names = FALSE)

# Generate 5 publication-grade figures
plot_tb_fig1_dynamics(ode_base, sto_sum, file.path(out_dir, "fig1_tb_onehealth_dynamics.png"))
plot_tb_fig2_oncology(onc_sweep, ode_base, file.path(out_dir, "fig2_oncology_tb_interface.png"))
plot_tb_fig3_policies(pol_df, file.path(out_dir, "fig3_tb_policy_comparison.png"))
plot_tb_fig4_prcc(sens$prcc, file.path(out_dir, "fig4_tb_sensitivity_prcc.png"))
plot_tb_fig5_diagnostics(ode_base, aud_ode, sto_sum, file.path(out_dir, "fig5_tb_verification_diagnostics.png"))

k <- extract_tb_kpis(ode_base$data)
ce <- pol_df[!is.na(pol_df$eur_per_daly_proxy), ]
best_ce <- ce[which.min(ce$eur_per_daly_proxy), ]
top_tot <- sens$prcc[sens$prcc$outcome == "Total TB Cases", ]
top_tot <- top_tot[order(-abs(top_tot$prcc)), ][1:3, ]
top_mdr <- sens$prcc[sens$prcc$outcome == "MDR-TB Case Share", ]
top_mdr <- top_mdr[order(-abs(top_mdr$prcc)), ][1:3, ]

summary_lines <- c(
  "==============================================================================",
  "ZOONOTIC TB (M. bovis / MTBC) + MDR-TB + ONCOLOGY — ANALYSIS SUMMARY",
  "==============================================================================",
  "NOTE: Literature-informed illustrative synthetic parameters over 5 years.",
  "      Designed for reproducible One Health methodology demonstration.",
  "",
  "1. BASELINE 5-YEAR EPIDEMIOLOGICAL METRICS (95k General / 5k Cancer-IS / 40k Livestock)",
  sprintf("   13x13 NGM R0 (total)                  : %.3f (R0,DS = %.3f | R0,MDR = %.3f)",
          ode_base$ngm$R0_total, ode_base$ngm$R0_DS, ode_base$ngm$R0_MDR),
  sprintf("   Total active human TB cases           : %.1f (MDR-TB: %.1f | %.1f%%)",
          k$total_cases, k$mdr_cases, 100 * k$mdr_share_cases),
  sprintf("   Incidence (General vs Cancer/IS)      : %.0f vs %.0f per 100,000 (%.1fx disparity)",
          k$inc_per_100k_general, k$inc_per_100k_cancer_is,
          k$inc_per_100k_cancer_is / max(1e-9, k$inc_per_100k_general)),
  sprintf("   TB deaths (Total | Cancer/IS stratum) : %.1f total | %.1f Cancer/IS (%.1f%% of deaths)",
          k$deaths_total, k$deaths_cancer_is, 100 * k$deaths_cancer_is / max(1e-9, k$deaths_total)),
  sprintf("   Post-TB lung-cancer risk proxy        : %.2f illustrative excess cases",
          k$excess_lc_surveillance_proxy),
  sprintf("   Final livestock residual pool (L_A)   : %.1f head", k$final_LA_residual),
  sprintf("   Zoonotic/dairy spillover infections   : %.1f", k$spillover_events),
  "",
  "2. VERIFICATION & CONSERVATION AUDIT STATUS",
  sprintf("   ODE audit (21 compartments + closures): PASS (%d/%d, max residual = %.2e)",
          aud_ode$n_checks - aud_ode$n_failed, aud_ode$n_checks, aud_ode$max_residual),
  sprintf("   Stochastic audit (20 replicates)      : PASS (%d/%d, max residual = %.2e)",
          aud_sto$n_checks - aud_sto$n_failed, aud_sto$n_checks, aud_sto$max_residual),
  sprintf("   ODE vs Stoch cumulative TB agreement  : NRMSE = %.4f, Pearson r = %.4f",
          agree$nrmse[agree$metric == "cum_inc_total"],
          agree$pearson_r[agree$metric == "cum_inc_total"]),
  "",
  "3. ONE HEALTH POLICY COMPARISON (Activated Day 180)",
  apply(pol_df, 1L, function(row) {
    fmt_p <- function(x) if (x >= 0) sprintf("-%4.1f%%", x) else sprintf("+%4.1f%%", abs(x))
    sprintf("   %-25s | R0=%.2f | TB=%6.1f (%s) | MDR=%5.1f (%s) | IS_Dth=%5.1f (%s)",
            row[["policy"]], as.numeric(row[["R0_post_iv"]]),
            as.numeric(row[["total_cases"]]), fmt_p(as.numeric(row[["pct_cases_averted"]])),
            as.numeric(row[["mdr_cases"]]), fmt_p(as.numeric(row[["pct_mdr_averted"]])),
            as.numeric(row[["deaths_cancer_is"]]), fmt_p(as.numeric(row[["pct_cancer_deaths_averted"]])))
  }),
  sprintf("\n   Most cost-effective (illustrative)    : %s (EUR %.0f / DALY proxy averted)",
          best_ce$policy, best_ce$eur_per_daly_proxy),
  "",
  "4. TOP LHS-PRCC GLOBAL SENSITIVITY DRIVERS",
  paste0("   Total TB Cases    : ", paste(sprintf("%s (%.2f)", top_tot$parameter, top_tot$prcc), collapse = ", ")),
  paste0("   MDR-TB Case Share : ", paste(sprintf("%s (%.2f)", top_mdr$parameter, top_mdr$prcc), collapse = ", ")),
  "=============================================================================="
)
writeLines(summary_lines, file.path(out_dir, "analysis_summary.txt"))
cat("\n", paste(summary_lines, collapse = "\n"), "\n", sep = "")
