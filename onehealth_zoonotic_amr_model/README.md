# Multi-Host One Health Zoonotic Spillover & Climate-Driven AMR Modeling Framework

A reproducible, dependency-free R modeling, verification, and policy-evaluation pipeline simulating coupled **Human–Livestock–Environment** transmission of a dual-strain (drug-sensitive vs. antimicrobial-resistant) zoonotic pathogen under seasonal climate forcing and warming scenarios.

> **Transparency Note:** All baseline parameters, catchment populations (`100,000` humans, `40,000` livestock), and relative program-cost figures are **illustrative synthetic inputs** constructed to demonstrate quantitative methodology, numerical verification, and One Health policy reasoning. Outputs do not represent empirical surveillance records or clinical/budgetary recommendations.

---

## 1. Strategic Alignment with IDOH NEXT (Erasmus Mundus Joint Master, 2027–2029)

This project was designed to unify the core scientific pillars and research strengths of the **Infectious Diseases and One Health (IDOH / IDOH NEXT)** consortium:

| IDOH NEXT Vision & Curriculum | How This Project Implements It |
| :--- | :--- |
| **Environmental Health** *(UT Tours Module 1.3; IDOH Day 2025: Climate Change)* | Explicit water/soil/effluent reservoir (`W_s`, `W_r`) with Holling Type II saturating dose-response, seasonal forcing, and warming scenarios (`+0.0 °C`, `+1.5 °C`, `+3.0 °C`). |
| **Virulence & Antimicrobial Resistance** *(UT Tours Module 1.6; UAB Module 2.2)* | Two-strain competition with explicit **resistance fitness cost**, **extended human illness**, **higher mortality (`phi_H_r > phi_H_s`)**, and **antimicrobial-selected *de novo* emergence** (`I_s -> I_r`) in livestock and humans. |
| **Major & Emergent Zoonoses & Surveillance** *(UAB Modules 2.1, 2.3, 2.4; IRTA-CReSA; ISGlobal)* | Multi-host cross-species spillover coupling, spillover attribution tracking, and stochastic epidemic variability across 30 Monte Carlo replicates. |
| **Digital Skills & AI-Driven Epidemiology** *(MHH Module 3.2; RKI; Helmholtz Institute for One Health)* | Automated mass-balance verification harness, exact **Next-Generation Matrix (NGM)** `R0` estimator, **Latin Hypercube Sampling (LHS) + Partial Rank Correlation Coefficients (PRCC)** global sensitivity analysis. |
| **Crisis Management, Biorisk & Policy Making** *(MHH Module 3.5; UT Winter School EU/HERA)* | Side-by-side comparison of 6 One Health intervention strategies (livestock vaccination, AMR stewardship, environmental decontamination, rapid diagnostics/isolation, and integrated One Health package) with illustrative DALY-proxy and cost-effectiveness metrics. |

---

## 2. Repository Structure

```text
onehealth_zoonotic_amr_model/
├── R/
│   ├── 01_onehealth_model.R        # Coupled SEIR-D / SIV / W two-strain model (RK4 ODE + Multinomial Stochastic) & NGM R0
│   ├── 02_conservation_audit.R     # Mass-balance, demographic closure, positivity, monotonicity & convergence auditor
│   ├── 03_scenarios_sensitivity.R  # Climate warming scenarios, 6 One Health policies, economic proxy & LHS-PRCC analysis
│   └── 04_visualizations.R         # Publication-grade 300-DPI Okabe-Ito multi-panel figures (base R)
├── tests/
│   └── run_test_suite.R            # 11-test automated verification suite (CI-ready exit status)
├── outputs/                        # Generated reproducible artifacts, CSVs, audit logs & figures
│   ├── fig1_onehealth_dynamics.png
│   ├── fig2_climate_spillover.png
│   ├── fig3_interventions_comparison.png
│   ├── fig4_sensitivity_prcc.png
│   ├── fig5_verification_diagnostics.png
│   ├── analysis_summary.txt
│   ├── test_run_report.txt
│   └── *.csv
├── run_analysis.R                  # One-command full reproducible pipeline
└── README.md
```

---

## 3. Mathematical Formulation

### Compartments (13 State Variables)
- **Human Host** (`N_H = S_H + E_H_s + E_H_r + I_H_s + I_H_r + R_H`, plus cumulative deaths `D_H`): SEIR-D structure with drug-sensitive (`_s`) and drug-resistant (`_r`) strain progression, treatment-failure transition (`I_H_s -> I_H_r` at rate `theta_H`), and waning immunity (`omega_H`).
- **Livestock Reservoir** (`N_A = S_A + I_A_s + I_A_r + V_A`): leaky vaccination (`nu_A`, efficacy `0.80`, waning `omega_A`), antimicrobial-use-driven resistance selection (`theta_A = theta_A_base * abx_eff`), and competitive-release clearance of sensitive carriage.
- **Environmental Reservoir** (`W_s`, `W_r`): pathogen/ARG load fed by animal and human shedding (`psi_A`, `psi_H`) and cleared by baseline decay (`delta_W`) plus water/effluent decontamination (`eta_W`).

### Climate-Forced Cross-Species Forces of Infection
```text
f_climate(t) = max(0.2, [1 + season_amp * sin(2*pi*(t - t0)/365)] * [1 + warming_sensitivity * delta_T])

lambda_{H,k}(t) = beta_{HH,k}(1 - iso_H) * (I_{H,k}/N_H)
                + beta_{AH,k} * f_climate(t) * (I_{A,k}/N_A)
                + beta_{WH,k} * f_climate(t) * W_k / (K_W + W_k)

lambda_{A,k}(t) = beta_{AA,k} * (I_{A,k}/N_A)
                + beta_{WA,k} * f_climate(t) * W_k / (K_W + W_k)   for k in {s, r}
```

### Analytical Next-Generation Matrix (`R0`)
Linearizing the 8-dimensional infected subsystem `(E_H_s, I_H_s, I_A_s, W_s, E_H_r, I_H_r, I_A_r, W_r)` at the disease-free equilibrium yields the exact next-generation operator `K = F V^{-1}`. Its spectral radius `rho(K)` gives `R0_total`, while the diagonal 4×4 blocks quantify strain-specific `R0_sensitive` and `R0_resistant`.

### Dual-Engine Numerical Implementation
1. **Deterministic RK4 ODE (`simulate_onehealth_ode`)**: integrates both states and cumulative flow trackers simultaneously (`substeps_ode = 4`, step `h = 0.25` day) so step-by-step mass balance closes to `~1e-11`.
2. **Discrete-Time Stochastic Multinomial Simulator (`simulate_onehealth_stochastic`)**: resolves competing compartment exits using exact `rmultinom()` probabilities — guaranteeing non-negative integer host counts and exact conservation (`< 1e-12` floating-point floor only from continuous environmental decay).

---

## 4. Conservation & Verification Framework

Inspired by standard epidemiological software verification principles (checking discrete-time balancing equations across compartment stocks and transition flows, as in packages such as `EpiModel`), `R/02_conservation_audit.R` implements an expanded, domain-specific audit engine covering:
- Per-step flow-balance closure for all **13 compartments** plus **human (`N_H + D_H`) and animal (`N_A`) demographic closures**
- Non-negativity and finiteness checks across all compartments
- Monotonicity checks for cumulative incidence, spillover counts, and mortality
- `[0, 1]` proportion bounds for cross-sector AMR shares
- Exact integer host-count verification for every stochastic replicate
- Normalized RMSE and Pearson correlation agreement between stochastic ensemble means and the deterministic ODE

---

## 5. Verified Test Run Results

Executed with **R version 4.6.2** (base R only — zero external packages required):

```text
SUMMARY: 11 / 11 tests PASSED | 0 FAILED | Total time: 13.63s
```

Key verified checks from [test_run_report.txt](outputs/test_run_report.txt):
- **ODE mass-balance audit (730 days):** `24/24 PASS`, max residual = `6.68e-11`
- **ODE audit (+3.0 °C warming + One Health package):** `24/24 PASS`, max residual = `5.54e-11`
- **Stochastic exact integer conservation (30 replicates in analysis):** `750/750 PASS`, max residual = `1.76e-12`
- **Disease-free equilibrium invariance:** exact `0.0e+00` (ODE & stochastic)
- **Stochastic-vs-ODE agreement:** cumulative incidence `NRMSE = 0.0450`, Pearson `r = 0.9996`
- **NGM `R0` monotonicity:** `0.00` (zero beta) < `0.624` (vaccinated) < `1.488` (baseline) < `1.625` (+3.0 °C)

---

## 6. Key Findings (Synthetic Scenario Experiment)

From [analysis_summary.txt](outputs/analysis_summary.txt) (2-year horizon, baseline `R0 = 1.488`, `R0,s = 1.173`, `R0,r = 1.488`):

### Climate Warming Scenarios
| Scenario | NGM `R0` | Total Human Cases | AMR Share | Deaths |
| :--- | :---: | :---: | :---: | :---: |
| Baseline (+0.0 °C) | 1.488 | 84,215.6 | 89.0% | 1,532.0 |
| Moderate (+1.5 °C) | 1.556 | 99,051.0 | 86.5% | 1,763.3 |
| Severe (+3.0 °C) | 1.625 | 112,293.4 | 84.1% | 1,955.5 |

### One Health Policy Comparison (Activated Day 90)
| Strategy | Post-Policy `R0` | Total Cases (vs. SQ) | Resistant Cases (vs. SQ) | Deaths |
| :--- | :---: | :---: | :---: | :---: |
| Status Quo | 1.49 | 84,215.5 (ref) | 74,966.7 (ref) | 1,532.0 |
| AMR Stewardship alone | 1.49 | 91,755.9 (+9.0%) | 57,250.5 (-23.6%) | 1,269.2 |
| Rapid Dx + Isolation | 1.49 | 71,300.6 (-15.3%) | 63,443.2 (-15.4%) | 1,295.5 |
| Water Decontamination | 1.26 | 51,051.8 (-39.4%) | 47,717.9 (-36.3%) | 962.7 |
| Livestock Vaccination | **0.68** | 8,643.8 (-89.7%) | 5,972.9 (-92.0%) | 130.9 |
| **Integrated One Health** | **0.59** | **3,679.9 (-95.6%)** | **1,754.9 (-97.7%)** | **42.7** |

> **Key One Health Insight:** Applying livestock **AMR stewardship in isolation** cuts resistant human cases by **23.6%** and saves **263 lives**, but slightly increases total cases (+9.0%) via **competitive release** of the faster-transmitting drug-sensitive strain. Pairing stewardship with **livestock vaccination and environmental decontamination** drives `R0` decisively below `1.0` (`0.59`), preventing **95.6% of total cases** and **97.7% of resistant infections**.

### Top Global Sensitivity Drivers (LHS-PRCC, `n = 140`)
- **Total Human Cases:** Livestock transmission `beta_AA_s` (`PRCC = +0.91`), environmental exposure `beta_WH_s` (`+0.71`), human-human transmission `beta_HH_s` (`+0.66`).
- **AMR Case Share:** Livestock antimicrobial intensity `abx_use_animal` (`+0.88`), resistance fitness cost `fitness_cost_r` (`-0.88`), resistant environmental decay `delta_W_r` (`-0.64`).

---

## 7. Quick Start (Reproduce Everything)

Requires only **base R** (tested on R 4.6.2; compatible with R ≥ 4.0):

```bash
cd onehealth_zoonotic_amr_model
Rscript tests/run_test_suite.R   # Runs 11 automated verification checks (~14s)
Rscript run_analysis.R           # Generates all CSVs, summary & 5 PNG figures (~65s)
```

---

## 8. Figures

| Figure | Description |
| :--- | :--- |
| ![One Health Dynamics](outputs/fig1_onehealth_dynamics.png) | **Fig 1.** Coupled Human, Livestock, and Environmental dynamics (deterministic ODE vs. 30 stochastic replicates) & cross-sector AMR emergence. |
| ![Climate Scenarios](outputs/fig2_climate_spillover.png) | **Fig 2.** Climate warming (+0.0 °C, +1.5 °C, +3.0 °C) amplification of cumulative spillover and resistant cases. |
| ![Policy Comparison](outputs/fig3_interventions_comparison.png) | **Fig 3.** Comparative evaluation of 6 One Health strategies with 95% stochastic uncertainty intervals and post-policy NGM `R0`. |
| ![LHS-PRCC Sensitivity](outputs/fig4_sensitivity_prcc.png) | **Fig 4.** Global sensitivity analysis (LHS-PRCC) identifying key ecological and antimicrobial levers. |
| ![Verification Diagnostics](outputs/fig5_verification_diagnostics.png) | **Fig 5.** ODE mass-balance residuals (`< 1e-10`), seasonal effective reproduction proxy `R_e(t)`, and stochastic convergence. |

---

## 9. Planned Extensions (MSc / PhD Thesis Direction)
- Fit model parameters to empirical regional AMR surveillance datasets (e.g., EARS-Net / ECDC / WOAH antimicrobial sales) via Bayesian SMC or MCMC.
- Extend the environmental reservoir into a spatially explicit watershed network using GIS covariates (echoing UAB Module 2.4).
- Incorporate genomic / metagenomic wastewater ARG prevalence indicators (echoing MHH Module 3.4 eDNA surveillance).
- Replace illustrative economic ratios with empirical country-specific One Health intervention cost data.

## References & Methodological Background
- Diekmann O, Heesterbeek JAP, Roberts MG (2010). *The construction of next-generation matrices for compartmental epidemic models.* J. R. Soc. Interface.
- WHO / FAO / WOAH (2023). *Competencies for One Health field epidemiology (COHFE) framework.*
- Jenness SM, Goodreau SM, Morris M (2018). *EpiModel: An R Package for Mathematical Modeling of Infectious Disease over Networks.* J. Stat. Softw. (referenced conceptually for discrete-time compartment-conservation testing practices).
- Marino S et al. (2008). *A methodology for performing global uncertainty and sensitivity analysis in systems biology.* J. Theor. Biol. (LHS-PRCC).
