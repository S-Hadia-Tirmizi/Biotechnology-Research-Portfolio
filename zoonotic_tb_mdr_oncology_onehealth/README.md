# Zoonotic Tuberculosis (*M. bovis* / MTBC), MDR-TB & Oncology Vulnerability: A One Health Modeling Framework

A reproducible, zero-dependency **base R** epidemiological modeling, verification, and policy-evaluation pipeline uniting **three interconnected research pillars**—**Tuberculosis**, **Microbiology & Antimicrobial Resistance (MDR-TB)**, and **Cancer / Host Immunosuppression Vulnerability**—directly aligned with the **IDOH NEXT Erasmus Mundus Joint Master (2027–2029)** curriculum and partner institutions.

> **Scientific Transparency Note:** All baseline parameters and catchment sizes (`95,000` general adults, `5,000` cancer/immunosuppressed high-risk individuals, `40,000` domestic livestock) are **literature-informed illustrative synthetic values** designed to demonstrate quantitative One Health modeling, rigorous numerical verification, and policy evaluation. Outputs do not represent empirical surveillance records or clinical/budgetary advice.

---

## 1. Research Rationale & IDOH NEXT (2027–2029) Alignment

Zoonotic tuberculosis caused by *Mycobacterium bovis* (within the *M. tuberculosis* complex, MTBC) is an archetype One Health threat where **microbiology, antimicrobial resistance, veterinary reservoirs, food safety, environmental persistence, and host oncology/immunosuppression** converge:

| Research Pillar / IDOH NEXT Module | Partner Strengths | How This Project Addresses It |
| :--- | :--- | :--- |
| **Zoonotic bTB & "Residual Infection"** *(UAB Module 2.1)* | **IRTA-CReSA** (*M. bovis* / *M. caprae* multi-host reservoirs & latent residual herd infection) | Explicit subclinical livestock compartment (`L_A`) driving slow herd progression and re-emergence unless paired with test-and-cull + vaccination. |
| **Microbiology & MDR-TB Evolution** *(UT Tours Module 1.6; UAB Module 2.2)* | **ISGlobal** (drug-resistant TB surveillance, rapid diagnostics & One Health AMR) | Dual-strain **DS-TB vs. MDR-TB** competition with transmission fitness cost (`fitness_cost_r = 0.14`), prolonged infectiousness, elevated CFR, and *de novo* resistance acquisition (`theta_H`, `theta_A`). |
| **Cancer, Immunosuppression & Post-TB Oncology** *(UT Tours Module 1.2; UAB Module 2.2; MHH)* | **MHH** (infection biology, translational medicine & oncology interface) | Dedicated **5% cancer/immunosuppressed human stratum (`_C`)** with higher primary progression (`0.28` vs. `0.08`), `6.4×` latent reactivation, elevated MDR-TB mortality, and a clearly labeled **post-TB chronic-inflammation lung-cancer risk surveillance proxy**. |
| **Food Safety & Environmental Persistence** *(UT Tours Module 1.3; UAB Module 2.3)* | **INRAE** & **FLI** (dairy/agro-ecosystem mycobacterial interfaces) | Explicit unpasteurized dairy & environmental matrix (`W_s`, `W_r`) with lipid-rich mycolic-acid persistence (`35–42 days`), Holling Type II dose-response, and pasteurization controls. |
| **Digital Epidemiology, Diagnostics & Biorisk** *(MHH Modules 3.1, 3.2, 3.5)* | **RKI**, **Helmholtz Institute for One Health**, **WHO/FAO/WOAH COHFE** | Exact **13×13 Next-Generation Matrix `R0`**, **LHS-PRCC** global sensitivity analysis, GeneXpert molecular rapid-Dx scaling, and automated conservation verification (`12/12` passing tests; TB is a core BSL-3 biorisk pathogen). |

---

## 2. Project Structure

```text
zoonotic_tb_mdr_oncology_onehealth/
├── R/
│   ├── 01_tb_onehealth_model.R     # 21-compartment Human (General + Cancer/IS) - Livestock - Dairy/Env model (RK4 ODE + Multinomial Stochastic) & 13x13 NGM R0
│   ├── 02_conservation_audit.R     # Automated flow-balance, demographic closure, positivity, monotonicity & convergence auditor
│   ├── 03_policies_sensitivity.R   # 6 One Health TB policies, oncology reactivation risk sweep & LHS-PRCC global sensitivity
│   └── 04_visualizations.R         # 5 publication-grade 300-DPI Okabe-Ito multi-panel figures (base R)
├── tests/
│   └── run_test_suite.R            # 12-test automated verification suite (CI-ready exit status)
├── outputs/                        # Verified reproducible CSVs, logs & 5 figures
├── run_analysis.R                  # One-command 5-year simulation & reporting pipeline
└── README.md
```

---

## 3. Mathematical Formulation & Numerical Verification

- **21 State Variables:**
  - *General Human Population (`N_G0 = 95,000`):* `S_G, L_G_s, L_G_r, I_G_s, I_G_r, R_G, D_G`
  - *Cancer / Immunosuppressed Stratum (`N_C0 = 5,000`):* `S_C, L_C_s, L_C_r, I_C_s, I_C_r, R_C, D_C`
  - *Domestic Livestock Reservoir (`N_A0 = 40,000`):* `S_A, L_A` (*residual infection*), `I_A_s, I_A_r, V_A`
  - *Unpasteurized Dairy / Environmental Matrix:* `W_s, W_r`
- **Dual Numerical Engines:**
  1. **Deterministic RK4 ODE (`simulate_tb_ode`)** integrating both state variables and cumulative transition flows simultaneously (`0.5`-day step), ensuring exact mass-balance closure (`max residual = 4.89e-11`).
  2. **Discrete-Time Stochastic Multinomial Simulator (`simulate_tb_stochastic`)** resolving competing hazards via `rmultinom()`, guaranteeing non-negative integer host counts and exact conservation (`700/700 PASS`, `max residual = 1.67e-13`).
- **Verification Design:** Drawing conceptually on standard epidemiological software conservation-testing practices (checking discrete-time stock–flow balancing equations, as used in frameworks like `EpiModel`), `R/02_conservation_audit.R` expands verification across all 21 coupled compartments, 3 independent demographic closures, monotonicity, AMR bounds, integer counts, and stochastic-to-ODE agreement.

---

## 4. Verified Test Run Results (`R 4.6.2`, Base R Only)

```text
SUMMARY: 12 / 12 tests PASSED | 0 FAILED | Total time: 14.46s
```

From [test_run_report.txt](outputs/test_run_report.txt) and [analysis_summary.txt](outputs/analysis_summary.txt):
- **ODE 21-compartment conservation (5 years):** `34/34 PASS`, max residual = `4.89e-11`
- **ODE under Integrated One Health TB package:** `34/34 PASS`, max residual = `5.86e-11`
- **Stochastic exact integer conservation (20 replicates in analysis):** `700/700 PASS`, max residual = `1.67e-13`
- **Disease-free equilibrium invariance:** exact `0.0e+00` (ODE & stochastic)
- **Zero-MDR boundary check:** exact `0.0e+00` when initial MDR and selection rates are zero
- **ODE vs. stochastic agreement:** cumulative TB cases `NRMSE = 0.0016`, Pearson `r = 1.0000`

---

## 5. Key 5-Year Synthetic Findings

- **Baseline `13×13` NGM `R0`:** **`1.944`** (`R0,DS = 1.751`, `R0,MDR = 1.684`)
- **Active Human TB Burden:** `3,867.0` total cases (`490.4` MDR-TB = **`12.7%`**); **`465.5`** deaths
- **Cancer / Immunosuppression Disparity:** Although only **5%** of the population, the cancer/IS stratum experiences **`4.1×` higher TB incidence** (`13,785` vs. `3,345` per `100,000`) and accounts for **`35.2%` of all TB deaths** (`163.9 / 465.5`).
- **Secondary Oncology Surveillance Proxy:** `1,669` cumulative active TB person-years correspond to an illustrative **`4.01` expected excess pulmonary malignancy surveillance events** (at `2.4 / 1,000 PY`, framed strictly as a hypothesis-generating screening indicator).

### One Health Policy Comparison (Activated Day 180)
| Strategy | Post-Policy `R0` | Total TB Cases | MDR-TB Cases | Cancer/IS TB Deaths |
| :--- | :---: | :---: | :---: | :---: |
| Status Quo | 1.94 | 3,867.0 (ref) | 490.4 (ref) | 163.9 (ref) |
| Dairy Pasteurization | 1.54 | 2,789.5 (-27.9%) | 258.5 (-47.3%) | 123.1 (-24.9%) |
| Livestock Vac + Test-Cull | 1.67 | 2,881.4 (-25.5%) | 276.2 (-43.7%) | 127.0 (-22.5%) |
| GeneXpert Dx + MDR Care | 1.72 | 3,410.8 (-11.8%) | 362.5 (-26.1%) | 79.3 (-51.6%) |
| **Oncology Latent TB TPT** | 1.92 | 3,379.6 (-12.6%) | 435.7 (-11.2%) | **74.7 (-54.4%)** |
| **Integrated One Health TB** | **0.82** | **1,971.6 (-49.0%)** | **121.1 (-75.3%)** | **23.2 (-85.8%)** |

> **Key Translational Insight:** Targeted **latent TB preventive therapy (TPT) in the 5% oncology/immunosuppressed stratum** is the most cost-effective standalone intervention (`EUR 89 / DALY proxy averted`), cutting deaths in that vulnerable cohort by **54.4%**. However, only the **Integrated One Health TB package** (combining dairy safety, livestock vaccination + residual-infection culling, rapid GeneXpert/MDR care, and oncology TPT) drives **`R0` below `1.0` (`0.82`)**, averting **75.3% of MDR-TB** and **85.8% of cancer/IS TB deaths**.

### Top Global Sensitivity Drivers (LHS-PRCC, `n = 120`)
- **Total Active TB Cases:** Dairy/environmental exposure `beta_WH_s` (`+0.90`), residual livestock reactivation `nu_react_A` (`+0.90`), human-human transmission `beta_HH_s` (`+0.83`).
- **MDR-TB Case Share:** *De novo* treatment-failure selection `theta_H` (`+0.85`), MDR environmental decay `delta_W_r` (`-0.84`), human-human transmission `beta_HH_s` (`+0.75`).

---

## 6. Figures

| Figure | Description |
| :--- | :--- |
| ![One Health TB Dynamics](outputs/fig1_tb_onehealth_dynamics.png) | **Fig 1.** 5-year coupled DS-TB/MDR-TB human dynamics, cancer/IS disparity (`4.1×`), livestock residual pool (`L_A`), and dairy/environmental matrix (`W`). |
| ![Oncology TB Interface](outputs/fig2_oncology_tb_interface.png) | **Fig 2.** Reactivation-rate sensitivity across oncology/immunosuppression risk multipliers, 5-year mortality disparity, and post-TB lung-cancer surveillance proxy. |
| ![TB Policy Comparison](outputs/fig3_tb_policy_comparison.png) | **Fig 3.** 6-strategy One Health intervention comparison with 95% stochastic uncertainty intervals for total TB, cancer/IS deaths, and MDR-TB. |
| ![LHS-PRCC Sensitivity](outputs/fig4_tb_sensitivity_prcc.png) | **Fig 4.** Global sensitivity analysis (LHS-PRCC) highlighting dairy exposure, residual livestock `L_A`, and MDR selection levers. |
| ![Verification Diagnostics](outputs/fig5_tb_verification_diagnostics.png) | **Fig 5.** 21-compartment ODE mass-balance residuals (`< 1e-10`), *M. bovis* spillover attribution, and stochastic-to-ODE convergence (`r = 1.0000`). |

---

## 7. Quick Start

```bash
cd zoonotic_tb_mdr_oncology_onehealth
Rscript tests/run_test_suite.R   # 12 automated verification tests (~15s)
Rscript run_analysis.R           # Full 5-year simulation, CSVs & 5 PNG figures (~2 min)
```

## References & Methodological Background
- Diekmann O, Heesterbeek JAP, Roberts MG (2010). *The construction of next-generation matrices for compartmental epidemic models.* J. R. Soc. Interface.
- WHO (2023). *Global Tuberculosis Report* & *Roadmap for Zoonotic Tuberculosis* (WHO/OIE/FAO/Union).
- WHO / FAO / WOAH (2023). *Competencies for One Health field epidemiology (COHFE) framework.*
- Marino S et al. (2008). *A methodology for performing global uncertainty and sensitivity analysis in systems biology.* J. Theor. Biol. (LHS-PRCC).
- Jenness SM, Goodreau SM, Morris M (2018). *EpiModel: An R Package for Mathematical Modeling of Infectious Disease over Networks.* J. Stat. Softw. (referenced conceptually for compartment-conservation testing practices).
